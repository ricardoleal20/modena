//! Browser input is intentionally narrower than the file-based API. A form
//! cannot select a file, restart, output writer or external force provider.

use anyhow::{bail, ensure, Context, Result};
use modena_core::{InputConfig, RunSpec, Simulation, UnitSystem};
use serde::Deserialize;

#[derive(Deserialize)]
#[serde(rename_all = "lowercase")]
enum Ensemble {
    Nve,
    Nvt,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Form {
    ensemble: Ensemble,
    cells: u32,
    lattice_constant: f64,
    sigma: f64,
    epsilon: f64,
    cutoff: f64,
    dt: f64,
    steps: usize,
    initial_temperature: f64,
    seed: u64,
    trajectory_every: usize,
    log_every: usize,
    #[serde(default, deserialize_with = "number")]
    gamma: Option<f64>,
    #[serde(default, deserialize_with = "number")]
    target_temperature: Option<f64>,
}

// Omitted NVT fields are valid for NVE. Explicit null is never a number.
fn number<'de, D: serde::Deserializer<'de>>(d: D) -> Result<Option<f64>, D::Error> {
    f64::deserialize(d).map(Some)
}

fn check<T: Copy + PartialOrd + std::fmt::Display>(
    label: &str,
    value: T,
    min: T,
    max: T,
) -> Result<()> {
    ensure!(
        (min..=max).contains(&value),
        "{label} must be between {min} and {max}."
    );
    Ok(())
}

/// Return exactly the same validated settings for download and execution.
pub(super) fn build(body: &[u8]) -> Result<(String, InputConfig)> {
    ensure!(
        body.trim_ascii_start().starts_with(b"{"),
        "Expected a JSON object."
    );
    let f: Form = serde_json::from_slice(body)
        .context("Check the ensemble, field names and numeric values.")?;
    check("Cells per axis", f.cells, 2, 10)?;
    check("Lattice constant", f.lattice_constant, 0.1, 100.0)?;
    check("Sigma", f.sigma, 0.01, 10.0)?;
    check("Epsilon", f.epsilon, 0.01, 10.0)?;
    check("Cutoff", f.cutoff, 0.01, 50.0)?;
    let half_box = f.lattice_constant * f64::from(f.cells) / 2.0;
    ensure!(
        f.cutoff <= half_box,
        "Cutoff cannot exceed half the box length ({half_box}). Increase cells per axis or reduce the cutoff."
    );
    check("Time step", f.dt, 0.000001, 0.1)?;
    check("Initial temperature", f.initial_temperature, 0.0, 100.0)?;
    check("Seed", f.seed, 0, u64::from(u32::MAX))?;
    check("Steps", f.steps, 1, 1_000_000)?;
    check("Trajectory interval", f.trajectory_every, 1, 1_000_000)?;
    check("Thermodynamic interval", f.log_every, 1, 1_000_000)?;
    let atoms = 4 * (f.cells as usize).pow(3);
    super::budget(0, f.steps, atoms, f.trajectory_every, f.log_every)?;

    let builder = Simulation::builder()
        .units(UnitSystem::Reduced)
        .fcc(f.lattice_constant, [f.cells; 3], "Ar")
        .lj(f.sigma, f.epsilon, f.cutoff)
        .run(RunSpec {
            steps: f.steps,
            initial_temperature: f.initial_temperature,
            seed: f.seed,
            trajectory_every: f.trajectory_every,
            log_every: f.log_every,
            ..RunSpec::default()
        });
    let builder = match (f.ensemble, f.gamma, f.target_temperature) {
        (Ensemble::Nve, None, None) => builder.velocity_verlet(f.dt),
        (Ensemble::Nve, _, _) => bail!("Friction and target temperature only apply to NVT."),
        (Ensemble::Nvt, Some(gamma), Some(target)) => {
            check("Friction", gamma, 0.001, 100.0)?;
            check("Target temperature", target, 0.001, 100.0)?;
            builder.langevin(f.dt, gamma, target, f.seed)
        }
        (Ensemble::Nvt, _, _) => bail!("NVT requires both friction and target temperature."),
    };
    let config = builder.to_config()?;
    Ok((toml::to_string_pretty(&config)?, config))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, Value};

    fn argon() -> Value {
        json!({
            "ensemble": "nve", "cells": 4, "lattice_constant": 1.6796,
            "sigma": 1, "epsilon": 1, "cutoff": 2.5, "dt": 0.005,
            "steps": 1800, "initial_temperature": 0.8, "seed": 42,
            "trajectory_every": 4, "log_every": 2
        })
    }

    fn round_trip(form: Value) -> Value {
        let (text, config) = build(form.to_string().as_bytes()).unwrap();
        let parsed = InputConfig::from_str(&text).unwrap();
        let result = serde_json::to_value(&parsed).unwrap();
        assert_eq!(result, serde_json::to_value(config).unwrap());
        result
    }

    #[test]
    fn nve_form_matches_the_supplied_argon_example() {
        let example = InputConfig::from_path(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../examples/workbench/argon.toml"
        ))
        .unwrap();
        assert_eq!(round_trip(argon()), serde_json::to_value(example).unwrap());
    }

    #[test]
    fn nvt_download_preserves_custom_values_and_both_seeds() {
        let mut form = argon();
        form["ensemble"] = json!("nvt");
        form["gamma"] = json!(0.75);
        form["target_temperature"] = json!(1.2);
        form["seed"] = json!(u32::MAX);
        form["cells"] = json!(3);
        form["epsilon"] = json!(1.3);
        let cfg = round_trip(form);
        assert_eq!(cfg["structure"]["replicas"], json!([3, 3, 3]));
        assert_eq!(cfg["model"]["epsilon"], 1.3);
        assert_eq!(cfg["run"]["seed"], u32::MAX);
        assert_eq!(
            cfg["integrator"],
            json!({
                "type": "langevin_baoab", "gamma": 0.75, "target_temperature": 1.2,
                "dt": 0.005, "seed": u32::MAX
            })
        );
    }

    #[test]
    fn reject_unsupported_or_inconsistent_settings_before_building() {
        for (key, value) in [
            ("restore_file", json!("checkpoint")),
            ("trajectory_file", json!("output")),
            ("model", json!({"type": "other"})),
            ("ensemble", json!("npt")),
            ("ensemble", json!("nvt")),
            ("gamma", json!(1)),
            ("target_temperature", Value::Null),
            ("dt", json!(0)),
            ("cutoff", json!(3.36)),
            ("cells", json!(u32::MAX)),
            ("cells", json!(10)), // 451 frames × 4,000 atoms exceeds the budget.
            ("trajectory_every", json!(0)),
            ("log_every", json!(-1)),
            ("steps", json!(1_000_001)),
            ("seed", json!(4_294_967_296u64)),
        ] {
            let mut form = argon();
            form[key] = value;
            assert!(build(form.to_string().as_bytes()).is_err(), "{form}");
        }
    }
}
