use super::{Barostat, BarostatMove, MolecularVolumeGeometry};
use crate::constraints::Constraints;
use crate::error::{ModenaError, Result};
use crate::force_model::{ForceModel, Virial};
use crate::io::input::BarostatSpec;
use crate::neighbor::{NeighborAnchor, NeighborList};
use crate::stress::{endpoint_pressure, ModelEvaluation, TensorAvailability};
use crate::system::System;
use crate::thermostat::{checkpoint_rng, restore_rng, state_error, validate_state_parameters};
use chacha20::ChaCha12Rng;
use rand::{distr::Open01, RngExt, SeedableRng};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

/// Canonical isotropic box moves for a disjoint system of native rigid waters.
/// Applies a molecular center transform to an independent trial system and
/// evaluates it with an independent force model before committing the move.
pub struct MolecularMonteCarloBarostat {
    geometry: MolecularVolumeGeometry,
    domain: MolecularDomain,
    spare_model: Box<dyn ForceModel>,
    target_pressure: f64,
    beta: f64,
    max_log_volume: f64,
    interval: usize,
    rng: ChaCha12Rng,
    attempted: usize,
    accepted: usize,
    elapsed_steps: usize,
    epoch_start_step: usize,
}

#[derive(Serialize)]
struct MolecularDomain {
    configured_edges: [f64; 3],
    min_box_edge: f64,
    shape_sum_cap: f64,
    cutoff: f64,
    constraints: Constraints,
    masses: Vec<f64>,
}

struct RestoredController {
    accepted: usize,
    attempted: usize,
    elapsed: usize,
    rng: ChaCha12Rng,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct MolecularRunnerState {
    epoch_start_step: usize,
    neighbor_anchor: NeighborAnchor,
}

impl MolecularMonteCarloBarostat {
    /// Construct the fixed geometry domain from the originally configured
    /// system and reduced-unit molecular MC settings. For continuation, pass
    /// that original system again, then validate the restored live system.
    /// The spare must implement the same Hamiltonian as the live model with
    /// independent caches. The live neighbor list supplies its pair policy.
    pub fn new(
        configured: &System,
        constraints: Constraints,
        spare_model: Box<dyn ForceModel>,
        spec: &BarostatSpec,
    ) -> Result<Self> {
        let BarostatSpec::MolecularMonteCarlo {
            target_pressure,
            target_temperature,
            max_log_volume,
            interval,
            seed,
        } = *spec
        else {
            return Err(ModenaError::Config("invalid molecular MC spec".into()));
        };
        let beta = target_temperature.recip();
        if [target_pressure, beta, max_log_volume]
            .into_iter()
            .any(|x| !x.is_finite() || x <= 0.)
            || interval == 0
        {
            return Err(ModenaError::Config(
                "molecular MC requires finite positive P, beta, proposal width and interval".into(),
            ));
        }
        let cutoff = spare_model
            .neighbor_cutoff()
            .filter(|_| !spare_model.uses_provider_neighbors())
            .ok_or_else(|| ModenaError::Config("molecular MC requires a native cutoff".into()))?;
        let geometry = MolecularVolumeGeometry::new(configured, constraints.clone(), cutoff)?;
        spare_model.preflight_box_trial(configured)?;
        let domain = MolecularDomain {
            configured_edges: configured.box_size.size.0,
            min_box_edge: geometry.min_box_edge(),
            shape_sum_cap: geometry.shape_sum_cap(),
            cutoff,
            constraints,
            masses: configured.masses.clone(),
        };
        Ok(Self {
            geometry,
            domain,
            spare_model,
            target_pressure,
            beta,
            max_log_volume,
            interval,
            rng: ChaCha12Rng::seed_from_u64(seed),
            attempted: 0,
            accepted: 0,
            elapsed_steps: 0,
            epoch_start_step: 0,
        })
    }

    /// Exclusive minimum allowed cell edge in reduced length units.
    pub fn min_box_edge(&self) -> f64 {
        self.geometry.min_box_edge()
    }

    fn validate_live_masses(&self, system: &System) -> Result<()> {
        if system.masses != self.domain.masses {
            return Err(ModenaError::Config(
                "molecular MC live masses differ from the configured domain".into(),
            ));
        }
        Ok(())
    }
}

impl Barostat for MolecularMonteCarloBarostat {
    fn apply(&mut self, _: &mut System, _: &Virial, _: f64) -> Result<()> {
        Err(ModenaError::Config(
            "molecular MC requires the runner hook with an owned live model slot".into(),
        ))
    }

    fn validate_runner_system(&self, system: &System) -> Result<()> {
        self.validate_live_masses(system)?;
        self.geometry.validate_live(system)?;
        self.spare_model.preflight_box_trial(system)
    }

    fn evaluate_runner_move(
        &mut self,
        system: &mut System,
        model: &mut Box<dyn ForceModel>,
        neighbors: &mut NeighborList,
        current: &ModelEvaluation,
        _dt: f64,
    ) -> Result<Option<BarostatMove>> {
        let elapsed = self
            .elapsed_steps
            .checked_add(1)
            .ok_or_else(|| state_error("molecular MC step count overflow"))?;
        if !elapsed.is_multiple_of(self.interval) {
            self.elapsed_steps = elapsed;
            return Ok(None);
        }
        self.validate_live_masses(system)?;
        if model.uses_provider_neighbors()
            || model.neighbor_cutoff() != Some(self.domain.cutoff)
            || neighbors.cutoff() < self.domain.cutoff
        {
            return Err(ModenaError::Config(
                "molecular MC requires matching native model cutoffs and their neighbor policy"
                    .into(),
            ));
        }
        validate_evaluation(system, current, "live")?;
        let attempted = self
            .attempted
            .checked_add(1)
            .ok_or_else(|| state_error("molecular MC attempt count overflow"))?;

        // Each completed attempt consumes two Open01 f64 values (four ChaCha
        // words), including domain rejects and rounded identities. On an error
        // we discard the staged draws along with the candidate.
        let word_pos = self.rng.get_word_pos();
        let log_delta = (2. * self.rng.sample::<f64, _>(Open01) - 1.) * self.max_log_volume;
        let log_draw = self.rng.sample::<f64, _>(Open01).ln();
        let mut accepted = self.accepted;
        let result = (|| {
            Ok(match self.geometry.trial(system, log_delta)? {
                None => None,
                Some(trial) if trial.box_size == system.box_size => {
                    // The represented volumes, energies and state are identical.
                    accepted = increment_accepted(accepted)?;
                    None
                }
                Some(mut trial) => {
                    self.spare_model.preflight_box_trial(&trial)?;
                    let (evaluation, trial_neighbors) = neighbors
                        .evaluate_staged(&mut trial, |system, list| {
                            self.spare_model.evaluate(system, list)
                        })?;
                    validate_evaluation(&trial, &evaluation, "trial")?;
                    let old_v = system.box_size.volume();
                    let new_v = trial.box_size.volume();
                    let log_ratio = log_acceptance(
                        old_v,
                        new_v,
                        current.energy,
                        evaluation.energy,
                        self.target_pressure,
                        self.beta,
                        self.geometry.molecule_count(),
                    )?;
                    if log_draw < log_ratio {
                        let endpoint =
                            endpoint_pressure(&trial, &evaluation, Some(&self.domain.constraints))?;
                        accepted = increment_accepted(accepted)?;
                        *system = trial;
                        *neighbors = trial_neighbors;
                        std::mem::swap(&mut self.spare_model, model);
                        Some(BarostatMove {
                            model: evaluation,
                            endpoint: Some(endpoint),
                        })
                    } else {
                        None
                    }
                }
            })
        })();
        if result.is_err() {
            self.rng.set_word_pos(word_pos);
            return result;
        }

        self.elapsed_steps = elapsed;
        self.attempted = attempted;
        self.accepted = accepted;
        result
    }

    fn checkpoint_state(&self) -> Result<Value> {
        Ok(json!({
            "kind": "molecular_monte_carlo_logv",
            "target_pressure": self.target_pressure,
            "beta": self.beta,
            "max_log_volume": self.max_log_volume,
            "interval": self.interval,
            "domain": self.domain,
            "accepted": self.accepted,
            "attempted": self.attempted,
            "elapsed_steps": self.elapsed_steps,
            "rng": checkpoint_rng(&self.rng)?,
        }))
    }

    fn restore_state(&mut self, state: &Value) -> Result<()> {
        let restored = self.read_state(state)?;
        self.commit_restored(restored);
        Ok(())
    }

    fn set_runner_epoch_start(&mut self, step: usize) {
        self.epoch_start_step = step;
    }

    fn checkpoint_runner_state(
        &self,
        step: usize,
        system: &System,
        neighbors: &NeighborList,
    ) -> Result<Value> {
        validate_phase(self.epoch_start_step, self.elapsed_steps, step)?;
        let mut state = self.checkpoint_state()?;
        let runner = MolecularRunnerState {
            epoch_start_step: self.epoch_start_step,
            neighbor_anchor: neighbors.checkpoint_anchor(system)?,
        };
        state["runner"] =
            serde_json::to_value(runner).map_err(|error| state_error(&error.to_string()))?;
        Ok(state)
    }

    fn restore_runner_state(
        &mut self,
        state: &Value,
        step: usize,
        system: &System,
        neighbors: &mut NeighborList,
    ) -> Result<()> {
        let mut state = state.clone();
        let runner = state
            .as_object_mut()
            .and_then(|state| state.remove("runner"))
            .ok_or_else(|| state_error("missing molecular MC runner history"))?;
        let runner: MolecularRunnerState =
            serde_json::from_value(runner).map_err(|error| state_error(&error.to_string()))?;
        let restored = self.read_state(&state)?;
        validate_phase(runner.epoch_start_step, restored.elapsed, step)?;
        // Native pair and optional electrostatic passes each call build.
        // Each accepted proposal can add one prebuilt trial to that history.
        let max_rebuilds = restored
            .elapsed
            .saturating_add(1)
            .saturating_mul(2)
            .saturating_add(restored.accepted);
        if runner.neighbor_anchor.rebuild_count > max_rebuilds {
            return Err(state_error("invalid molecular MC neighbor rebuild count"));
        }
        self.validate_runner_system(system)?;
        let restored_neighbors =
            neighbors.restore_anchor(system, runner.neighbor_anchor, |reference| {
                self.geometry.validate_live(reference)
            })?;
        self.commit_restored(restored);
        self.epoch_start_step = runner.epoch_start_step;
        *neighbors = restored_neighbors;
        Ok(())
    }
}

impl MolecularMonteCarloBarostat {
    fn read_state(&self, state: &Value) -> Result<RestoredController> {
        let mut expected = self.checkpoint_state()?;
        validate_state_parameters(
            state,
            &expected,
            &[
                "kind",
                "target_pressure",
                "beta",
                "max_log_volume",
                "interval",
                "domain",
            ],
        )?;
        let count = |key: &str| {
            state[key]
                .as_u64()
                .and_then(|x| usize::try_from(x).ok())
                .ok_or_else(|| state_error("invalid molecular MC counter"))
        };
        let accepted = count("accepted")?;
        let attempted = count("attempted")?;
        let elapsed = count("elapsed_steps")?;
        if accepted > attempted || attempted != elapsed / self.interval {
            return Err(state_error("inconsistent molecular MC counters"));
        }
        let rng = restore_rng(&state["rng"], self.rng.get_seed())?;
        if rng.get_stream() != 0 || rng.get_word_pos() != 4 * attempted as u128 {
            return Err(state_error("inconsistent molecular MC RNG history"));
        }
        expected["accepted"] = json!(accepted);
        expected["attempted"] = json!(attempted);
        expected["elapsed_steps"] = json!(elapsed);
        expected["rng"] = checkpoint_rng(&rng)?;
        if state != &expected {
            return Err(state_error("unrecognized molecular MC state"));
        }

        Ok(RestoredController {
            accepted,
            attempted,
            elapsed,
            rng,
        })
    }

    fn commit_restored(&mut self, restored: RestoredController) {
        self.accepted = restored.accepted;
        self.attempted = restored.attempted;
        self.elapsed_steps = restored.elapsed;
        self.rng = restored.rng;
    }
}

fn validate_phase(epoch_start_step: usize, elapsed: usize, step: usize) -> Result<()> {
    if epoch_start_step.checked_add(elapsed) != Some(step) {
        return Err(state_error(
            "molecular MC checkpoint step differs from the proposal phase",
        ));
    }
    Ok(())
}

fn increment_accepted(accepted: usize) -> Result<usize> {
    accepted
        .checked_add(1)
        .ok_or_else(|| state_error("molecular MC acceptance count overflow"))
}

fn validate_evaluation(system: &System, evaluation: &ModelEvaluation, state: &str) -> Result<()> {
    if !evaluation.energy.is_finite()
        || !evaluation.scalar_virial.is_finite()
        || matches!(evaluation.tensor, TensorAvailability::Complete(t) if !t.finite())
        || system.forces.iter().any(|x| !x.is_finite())
    {
        return Err(ModenaError::Physics(format!(
            "molecular MC {state} forces, energy or virial are nonfinite"
        )));
    }
    Ok(())
}

fn log_acceptance(
    old_v: f64,
    new_v: f64,
    old_energy: f64,
    new_energy: f64,
    pressure: f64,
    beta: f64,
    molecules: usize,
) -> Result<f64> {
    let delta_v = new_v - old_v;
    let log_v = if delta_v.abs() <= old_v * 0.5 {
        (delta_v / old_v).ln_1p()
    } else {
        // A direct quotient can overflow or underflow at distant endpoints.
        new_v.ln() - old_v.ln()
    };
    let enthalpy = pressure.mul_add(delta_v, new_energy - old_energy);
    let result = (-beta).mul_add(enthalpy, (molecules as f64 + 1.) * log_v);
    if !result.is_finite() {
        return Err(ModenaError::Physics(
            "nonfinite molecular MC acceptance ratio".into(),
        ));
    }
    Ok(result)
}

#[cfg(test)]
#[path = "molecular_controller_tests.rs"]
mod tests;
