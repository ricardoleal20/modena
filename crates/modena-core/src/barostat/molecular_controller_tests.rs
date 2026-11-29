use super::{log_acceptance, Barostat, BarostatMove, MolecularMonteCarloBarostat};
use crate::composite::CompositeForceModel;
use crate::constraints::RigidWater;
use crate::ewald::EwaldForceModel;
use crate::io::input::BarostatSpec;
use crate::spme::SpmeForceModel;
use crate::stress::{ModelEvaluation, SymTensor6, TensorAvailability};
use crate::{Constraints, ForceModel, ModenaError, NeighborList, Result};
use crate::{LennardJones, PairForceModel, SimBox, System, Vec3, Virial};
use chacha20::ChaCha12Rng;
use rand::{distr::Open01, RngExt, SeedableRng};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Arc;

#[derive(Clone, Copy)]
enum Effect {
    Energy(f64),
    Error,
    NonfiniteForce,
    NonfiniteTensor,
}

struct CachedModel {
    calls: Arc<AtomicUsize>,
    effect: Effect,
    resource_model: Option<CompositeForceModel>,
}

impl ForceModel for CachedModel {
    fn neighbor_cutoff(&self) -> Option<f64> {
        Some(3.)
    }

    fn preflight_box_trial(&self, system: &System) -> Result<()> {
        self.resource_model
            .as_ref()
            .map_or(Ok(()), |model| model.preflight_box_trial(system))
    }

    fn compute(&self, s: &mut System, w: &mut Virial, n: &mut NeighborList) -> Result<f64> {
        let evaluation = self.evaluate(s, n)?;
        w.w += evaluation.scalar_virial;
        Ok(evaluation.energy)
    }

    fn evaluate(&self, s: &mut System, n: &mut NeighborList) -> Result<ModelEvaluation> {
        self.calls.fetch_add(1, Ordering::Relaxed);
        n.build(s);
        s.forces[0] = 42.;
        let mut result = ModelEvaluation::zero();
        result.scalar_virial = 9.;
        result.tensor = TensorAvailability::Complete(SymTensor6([9., 0., 0., 0., 0., 0.]));
        match self.effect {
            Effect::Energy(e) => result.energy = e,
            Effect::Error => return Err(ModenaError::Physics("trial sentinel".into())),
            Effect::NonfiniteForce => s.forces[0] = f64::NAN,
            Effect::NonfiniteTensor => {
                result.tensor =
                    TensorAvailability::Complete(SymTensor6([f64::NAN, 0., 0., 0., 0., 0.]));
            }
        }
        Ok(result)
    }
}

fn negative_proposal_seed() -> u64 {
    (0..)
        .find(|seed| ChaCha12Rng::seed_from_u64(*seed).sample::<f64, _>(Open01) < 0.25)
        .unwrap()
}

struct Case {
    system: System,
    neighbors: NeighborList,
    model: Box<dyn ForceModel>,
    controller: MolecularMonteCarloBarostat,
    active_calls: Arc<AtomicUsize>,
    spare_calls: Arc<AtomicUsize>,
}

impl Case {
    fn new(edge: f64, width: f64, interval: usize, effect: Effect) -> Self {
        Self::with_proposal(edge, width, interval, effect, 0.4, negative_proposal_seed())
    }

    fn with_proposal(
        edge: f64,
        width: f64,
        interval: usize,
        effect: Effect,
        skin: f64,
        seed: u64,
    ) -> Self {
        let mut system = System::new(SimBox::cubic(edge));
        system.resize(3);
        system.masses[0] = 2.;
        system.set_pos(0, Vec3::new(1.75, 1.75, 2.));
        system.set_pos(1, Vec3::new(2.75, 1.75, 2.));
        system.set_pos(2, Vec3::new(1.75, 2.75, 2.));
        system.set_constraint_count(3).unwrap();
        system.forces[0] = -19.;
        let constraints = Constraints {
            bonds: vec![],
            waters: vec![RigidWater {
                first: 0,
                d_oh: 1.,
                d_hh: 2_f64.sqrt(),
            }],
        };
        let active_calls = Arc::new(AtomicUsize::new(0));
        let spare_calls = Arc::new(AtomicUsize::new(0));
        let model = Box::new(CachedModel {
            calls: active_calls.clone(),
            effect: Effect::Energy(7.),
            resource_model: None,
        });
        let spare = Box::new(CachedModel {
            calls: spare_calls.clone(),
            effect,
            resource_model: None,
        });
        let mut neighbors = NeighborList::with_skin_exclusions(3., skin, &[(0, 1)]);
        neighbors.build(&system);
        let controller = MolecularMonteCarloBarostat::new(
            &system,
            constraints,
            spare,
            &BarostatSpec::MolecularMonteCarlo {
                target_pressure: 1.,
                target_temperature: 1.,
                max_log_volume: width,
                interval,
                seed,
            },
        )
        .unwrap();
        Self {
            system,
            neighbors,
            model,
            controller,
            active_calls,
            spare_calls,
        }
    }

    fn step(&mut self) -> Result<Option<BarostatMove>> {
        self.controller.evaluate_runner_move(
            &mut self.system,
            &mut self.model,
            &mut self.neighbors,
            &ModelEvaluation {
                energy: 7.,
                ..ModelEvaluation::zero()
            },
            0.001,
        )
    }

    fn check_unchanged(&self, old: &System, before: &NeighborList, spare_calls: usize) {
        let bits = |buf: &[f64]| buf.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(self.system.box_size, old.box_size);
        assert_eq!(bits(&self.system.positions), bits(&old.positions));
        assert_eq!(bits(&self.system.velocities), bits(&old.velocities));
        assert_eq!(bits(&self.system.forces), bits(&old.forces));
        assert_eq!(self.neighbors.rebuild_count(), before.rebuild_count());
        assert_eq!(self.neighbors.pairs(), before.pairs());
        assert_eq!(self.neighbors.pair_scales(), before.pair_scales());
        assert_eq!(self.active_calls.load(Ordering::Relaxed), 0);
        assert_eq!(self.spare_calls.load(Ordering::Relaxed), spare_calls);
    }
}

fn expanding_proposal_for_edge(edge: f64) -> (u64, f64) {
    let (seed, unit_delta) = (0..)
        .map(|seed| {
            let mut rng = ChaCha12Rng::seed_from_u64(seed);
            (seed, 2. * rng.sample::<f64, _>(Open01) - 1.)
        })
        .find(|(_, delta)| *delta > 0.5)
        .unwrap();
    (seed, 3. * (edge / 8.).ln() / unit_delta)
}

#[test]
fn molecular_dilute_expansion_crosses_the_grid_budget_transactionally() {
    let (seed, width) = expanding_proposal_for_edge(64.);
    for skin in [0., 0.4] {
        let mut rejected = Case::with_proposal(8., width, 1, Effect::Energy(1e100), skin, seed);
        let old = rejected.system.clone();
        let old_list = rejected.neighbors.clone();
        assert!(rejected.step().unwrap().is_none());
        rejected.check_unchanged(&old, &old_list, 1);
        let mut accepted = Case::with_proposal(8., width, 1, Effect::Energy(-1e100), skin, seed);
        let moved = accepted.step().unwrap().unwrap();
        let edge = accepted.system.box_size.size.0[0];
        let bins = (edge / (accepted.neighbors.cutoff() + skin)).floor();
        assert!(bins.powi(3) > 4096.);
        assert_eq!(
            moved.endpoint.unwrap().volume,
            accepted.system.box_size.volume()
        );
        assert_eq!(accepted.system.forces[0], 42.);
        assert_eq!(accepted.neighbors.pairs(), &[(0, 2), (1, 2)]);
        assert_eq!(
            accepted.neighbors.rebuild_count(),
            old_list.rebuild_count() + 1
        );
        assert_eq!(accepted.spare_calls.load(Ordering::Relaxed), 1);
    }
}

#[test]
fn molecular_trial_reports_reciprocal_budget_before_force_evaluation() {
    let (seed, width) = expanding_proposal_for_edge(64.);
    let pair =
        || CompositeForceModel::new(PairForceModel::new(LennardJones::new(1., 1., 3.).unwrap()));
    for (model, expected) in [
        (
            pair().with_ewald(EwaldForceModel::new(0.5, 3., 8.).unwrap()),
            "Ewald reciprocal candidate budget",
        ),
        (
            pair().with_spme(SpmeForceModel::new(0.5, 3., 8.).unwrap()),
            "SPME mesh storage budget",
        ),
    ] {
        let mut case = Case::with_proposal(8., width, 1, Effect::Error, 0., seed);
        case.controller.spare_model = Box::new(CachedModel {
            calls: case.spare_calls.clone(),
            effect: Effect::Error,
            resource_model: Some(model),
        });
        case.controller
            .spare_model
            .preflight_box_trial(&case.system)
            .unwrap();
        let old = case.system.clone();
        let old_list = case.neighbors.clone();
        let state = case.controller.checkpoint_state().unwrap();
        let active = std::ptr::from_ref::<dyn ForceModel>(&*case.model);
        let error = case.step().err().expect("invalid reciprocal expansion");
        assert!(error.to_string().contains(expected), "{error}");
        case.check_unchanged(&old, &old_list, 0);
        assert_eq!(case.controller.checkpoint_state().unwrap(), state);
        assert!(std::ptr::addr_eq(active, &*case.model));
    }
}

#[test]
fn molecular_logv_acceptance_has_represented_molecular_jacobian() {
    let (old_v, new_v, old_e, new_e, p, beta, molecules) =
        (100_f64, 130_f64, -7., -4., 0.2, 0.3, 4);
    let forward = log_acceptance(old_v, new_v, old_e, new_e, p, beta, molecules).unwrap();
    let reverse = log_acceptance(new_v, old_v, new_e, old_e, p, beta, molecules).unwrap();
    let expected = (molecules as f64 + 1.) * (new_v / old_v).ln()
        - beta * (new_e - old_e + p * (new_v - old_v));
    assert!((forward - expected).abs() < 1e-14);
    assert!((forward + reverse).abs() < 1e-14);

    let near = old_v.next_up();
    let log = log_acceptance(old_v, near, 0., 0., 1e-6, 1., 1).unwrap();
    assert!(log > 0.);
    assert!(log < f64::EPSILON * 2.);
}

#[test]
fn molecular_restore_rejects_incompatible_domain_counter_and_rng_history() {
    let mut original = Case::new(9., 1e-18, 1, Effect::Error);
    original.step().unwrap();
    let state = original.controller.checkpoint_state().unwrap();
    let mut restored = Case::new(9., 1e-18, 1, Effect::Error);
    let initial = restored.controller.checkpoint_state().unwrap();
    let tampered = [
        ("kind", "monte_carlo_logv".into()),
        ("attempted", 2.into()),
        ("accepted", 2.into()),
        ("elapsed_steps", 2.into()),
        ("unexpected", 1.into()),
    ];
    for (key, value) in tampered {
        let mut bad = state.clone();
        bad[key] = value;
        assert!(restored.controller.restore_state(&bad).is_err());
        assert_eq!(restored.controller.checkpoint_state().unwrap(), initial);
    }
    for (key, value) in [("word_pos", "8".into()), ("stream", 1_u64.into())] {
        let mut bad = state.clone();
        bad["rng"][key] = value;
        assert!(restored.controller.restore_state(&bad).is_err());
        assert_eq!(restored.controller.checkpoint_state().unwrap(), initial);
    }
    let mut bad = state.clone();
    bad["domain"]["constraints"]["waters"][0]["d_oh"] = 1.1.into();
    assert!(restored.controller.restore_state(&bad).is_err());
    assert_eq!(restored.controller.checkpoint_state().unwrap(), initial);
    restored.controller.restore_state(&state).unwrap();
    assert_eq!(restored.controller.checkpoint_state().unwrap(), state);
}

#[test]
fn molecular_rejections_keep_live_transaction_state() {
    for (edge, spare_calls) in [(6.01, 0), (9., 1)] {
        let mut case = Case::new(edge, 0.2, 1, Effect::Energy(1e6));
        let old = case.system.clone();
        let before = case.neighbors.clone();
        let active = std::ptr::from_ref::<dyn ForceModel>(&*case.model);
        assert!(case.step().unwrap().is_none());
        case.check_unchanged(&old, &before, spare_calls);
        assert!(std::ptr::addr_eq(active, &*case.model));
        let state = case.controller.checkpoint_state().unwrap();
        assert_eq!(state["elapsed_steps"], 1);
        assert_eq!(state["attempted"], 1);
        assert_eq!(state["accepted"], 0);
        assert_eq!(state["rng"]["word_pos"], "4");
        case.neighbors.build(&old);
        assert_eq!(case.neighbors.rebuild_count(), before.rebuild_count());
    }
}

#[test]
fn molecular_invalid_trials_leave_live_transaction_and_stream_unchanged() {
    for effect in [
        Effect::Error,
        Effect::NonfiniteForce,
        Effect::NonfiniteTensor,
    ] {
        let mut case = Case::new(9., 0.2, 1, effect);
        let old = case.system.clone();
        let before = case.neighbors.clone();
        let state = case.controller.checkpoint_state().unwrap();
        let active = std::ptr::from_ref::<dyn ForceModel>(&*case.model);
        assert!(case.step().is_err());
        case.check_unchanged(&old, &before, 1);
        assert!(std::ptr::addr_eq(active, &*case.model));
        assert_eq!(case.controller.checkpoint_state().unwrap(), state);
    }
}

#[test]
fn molecular_acceptance_commits_trial_force_neighbor_model_and_tensor_once() {
    let mut case = Case::new(9., 0.2, 2, Effect::Energy(-1e6));
    let old = case.system.clone();
    let before = case.neighbors.clone();
    let active = std::ptr::from_ref::<dyn ForceModel>(&*case.model);
    assert!(case.step().unwrap().is_none());
    case.check_unchanged(&old, &before, 0);
    assert_eq!(
        case.controller.checkpoint_state().unwrap()["rng"]["word_pos"],
        "0"
    );
    let moved = case.step().unwrap().unwrap();
    assert!(!std::ptr::addr_eq(active, &*case.model));
    assert_eq!(moved.model.energy, -1e6);
    assert_eq!(moved.model.scalar_virial, 9.);
    let endpoint = moved.endpoint.unwrap();
    assert_eq!(endpoint.model, moved.model.tensor);
    assert_eq!(endpoint.volume, case.system.box_size.volume());
    assert_ne!(case.system.box_size, old.box_size);
    assert_ne!(case.system.positions, old.positions);
    assert_eq!(case.system.velocities, old.velocities);
    assert_eq!(case.system.forces[0], 42.);
    assert_eq!(case.neighbors.rebuild_count(), before.rebuild_count() + 1);
    assert_eq!(case.neighbors.pair_scales(), before.pair_scales());
    assert_eq!(case.active_calls.load(Ordering::Relaxed), 0);
    assert_eq!(case.spare_calls.load(Ordering::Relaxed), 1);
    case.neighbors.build(&case.system);
    assert_eq!(case.neighbors.rebuild_count(), before.rebuild_count() + 1);
    assert_eq!(case.controller.checkpoint_state().unwrap()["accepted"], 1);
}

#[test]
fn molecular_rounded_proposal_is_a_counted_identity_without_cache_updates() {
    let mut case = Case::new(9., 1e-18, 1, Effect::Error);
    let old = case.system.clone();
    let before = case.neighbors.clone();
    assert!(case.step().unwrap().is_none());
    case.check_unchanged(&old, &before, 0);
    let state = case.controller.checkpoint_state().unwrap();
    assert_eq!(state["attempted"], 1);
    assert_eq!(state["accepted"], 1);
    assert_eq!(state["rng"]["word_pos"], "4");
    assert!(case
        .controller
        .apply_with_model(
            &mut case.system,
            &*case.model,
            &mut case.neighbors,
            &mut 7.,
            &mut Virial::default(),
            0.001,
        )
        .unwrap_err()
        .to_string()
        .contains("owned"));
}
