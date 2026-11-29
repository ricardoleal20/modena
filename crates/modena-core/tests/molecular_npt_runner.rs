use modena_core::io::input::{BarostatSpec, RestartMode};
use modena_core::io::restart::{load_with_stress, save};
use modena_core::runner::{Ensemble, PressureStatus};
use modena_core::stress::{MissingTensorReason, TensorAvailability, ValidationStatus};
use modena_core::{InputConfig, RunEvent, SimBox, Simulation};
use std::path::Path;

const WATER: &str = r#"
units = "real"
[structure]
type = "water"
n_waters = 8
density = 0.3
seed = 42
[model]
type = "lennard_jones"
cutoff = 4.0
[[model.types]]
sigma = 3.166
epsilon = 0.1554
[[model.types]]
sigma = 3.166
epsilon = 0.0
[electrostatics]
method = "spme"
kappa = 0.4
real_cutoff = 4.0
kspace_cutoff = 2.0
[integrator]
type = "langevin_baoab"
dt = 0.0001
gamma = 2.0
target_temperature = 100.0
seed = 99
[barostat]
type = "molecular_monte_carlo"
target_pressure = 1.0
target_temperature = 100.0
interval = 2
max_log_volume = 0.04
seed = 17
[run]
steps = 20
initial_temperature = 100.0
log_every = 1
seed = 21
"#;

fn setup_error(config: &InputConfig, dir: &Path) -> String {
    Simulation::from_config_without_outputs(config, dir)
        .err()
        .expect("invalid setup")
        .to_string()
}

#[test]
fn molecular_input_units_defaults_and_canonical_domain() {
    let real = InputConfig::from_str(WATER).unwrap();
    let factors = real.unit_factors.unwrap();
    let already_reduced = real.normalized().unwrap();
    for config in [real, already_reduced] {
        let BarostatSpec::MolecularMonteCarlo {
            target_pressure,
            target_temperature,
            ..
        } = config.barostat.unwrap()
        else {
            panic!("expected molecular MC");
        };
        assert_eq!(target_pressure, factors.to_reduced_pressure(1.));
        assert_eq!(target_temperature, factors.to_reduced_temperature(100.));
    }
    assert!(
        InputConfig::from_str(&WATER.replace("\"real\"", "\"reduced\""))
            .unwrap_err()
            .to_string()
            .contains("water requires units = real")
    );
    let mut defaults = InputConfig::from_str(
        &WATER.replace("interval = 2\nmax_log_volume = 0.04\nseed = 17\n", ""),
    )
    .unwrap();
    let Some(BarostatSpec::MolecularMonteCarlo {
        max_log_volume,
        interval,
        seed,
        ..
    }) = &mut defaults.barostat
    else {
        panic!("expected molecular MC");
    };
    assert_eq!((*interval, *max_log_volume, *seed), (10, 0.05, 42));
    *seed = u64::MAX;
    defaults.normalized().unwrap();

    for (invalid, message) in [
        (
            WATER.replace("gamma = 2.0", "gamma = 0.0"),
            "requires Langevin BAOAB",
        ),
        (
            WATER.replace("target_temperature = 100.0\nseed = 99", "target_temperature = 100.00000000001\nseed = 99"),
            "requires Langevin BAOAB",
        ),
        (
            WATER.replace(
                "type = \"langevin_baoab\"\ndt = 0.0001\ngamma = 2.0\ntarget_temperature = 100.0\nseed = 99",
                "type = \"nose_hoover_chain\"\ndt = 0.0001\ntarget_temperature = 100.0\ntau = 0.1",
            ),
            "requires Langevin BAOAB",
        ),
        (
            format!("{WATER}\n[topology]\n"),
            "without explicit topology or loose bonds",
        ),
        (
            format!("{WATER}\n[[constraints.bonds]]\natoms=[0, 3]\nlength=3.0\n"),
            "without explicit topology or loose bonds",
        ),
        (
            WATER.replace("target_pressure = 1.0", "target_pressure = 0.0"),
            "MC target_pressure",
        ),
        (
            WATER.replace("interval = 2", "interval = 0"),
            "MC interval",
        ),
        (
            WATER.replace("\"molecular_monte_carlo\"", "\"monte_carlo\""),
            "constrained box rescaling is unsupported",
        ),
    ] {
        let error = InputConfig::from_str(&invalid).unwrap_err().to_string();
        assert!(error.contains(message), "{error}");
    }
}

#[test]
fn molecular_native_cutoff_and_original_shape_apply_to_loaded_geometry() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let too_dense =
        InputConfig::from_str(&WATER.replace("density = 0.3", "density = 1.0")).unwrap();
    let error = setup_error(&too_dense, dir);
    assert!(
        error.contains("outside the molecular volume domain"),
        "{error}"
    );

    let original = InputConfig::from_str(WATER).unwrap();
    let sim = Simulation::from_config_without_outputs(&original, dir).unwrap();
    let path = dir.join("configured.chk");
    sim.write_checkpoint(&path).unwrap();

    // Density was not part of the v2 physical signature. The molecular
    // controller's domain identity catches changes even with a valid saved box.
    let mut changed =
        InputConfig::from_str(&WATER.replace("density = 0.3", "density = 0.31")).unwrap();
    changed.run.restore_file = Some("configured.chk".into());
    let error = setup_error(&changed, dir);
    assert!(
        error.contains("component kind/parameters differ"),
        "{error}"
    );

    let mut cp = load_with_stress(path).unwrap().mechanical;
    let [a, b, c] = cp.box_size.size.0;
    cp.box_size = SimBox::from_array([1.04 * a, b, c]);
    save(dir.join("reshaped.chk"), &cp).unwrap();
    let mut restored = original;
    restored.run.restore_file = Some("reshaped.chk".into());
    restored.run.restart_mode = RestartMode::StateOnly;
    let error = setup_error(&restored, dir);
    assert!(
        error.contains("outside the molecular volume domain"),
        "{error}"
    );
}

#[test]
fn molecular_spme_checkpoint_continuation_and_pressure_are_exact() {
    let tmp = tempfile::tempdir().unwrap();
    let dir = tmp.path();
    let mut config = InputConfig::from_str(WATER).unwrap();
    let mut direct = Simulation::from_config_without_outputs(&config, dir).unwrap();
    assert_eq!(direct.metadata().ensemble, Ensemble::CanonicalNpt);
    assert_eq!(
        direct.metadata().pressure_status,
        PressureStatus::DiagnosticWithoutConstraintImpulseStress
    );
    let mut samples = Vec::new();
    let mut transformed = 0;
    direct
        .run_streaming(None, |event| {
            if let RunEvent::Pressure {
                step,
                endpoint,
                interval,
                ..
            } = event
            {
                assert_eq!(endpoint.validation, ValidationStatus::Diagnostic);
                if let Some(interval) = interval {
                    if matches!(&interval.total, TensorAvailability::Missing(reasons)
                        if reasons.iter().any(|r| r.reason == MissingTensorReason::PostStepTransform))
                    {
                        assert_eq!(step % 2, 0);
                        assert_eq!(interval.scalar, None);
                        assert_ne!(endpoint.volume, interval.volume);
                        transformed += 1;
                    }
                }
                samples.push((*step, endpoint.clone(), interval.clone()));
            }
        })
        .unwrap();
    assert!(transformed > 0);
    assert_eq!(samples.len(), 21);
    direct.write_checkpoint(&dir.join("direct.chk")).unwrap();

    config.run.steps = 11;
    let mut first = Simulation::from_config_without_outputs(&config, dir).unwrap();
    first.run().unwrap();
    let seam = dir.join("seam.chk");
    first.write_checkpoint(&seam).unwrap();
    let cp = load_with_stress(&seam)
        .unwrap()
        .mechanical
        .continuation
        .unwrap();
    assert_eq!(cp.barostat["kind"], "molecular_monte_carlo_logv");
    assert_eq!(cp.barostat["attempted"], 5);
    assert_eq!(cp.barostat["elapsed_steps"], 11);
    assert_eq!(cp.barostat["rng"]["word_pos"], "20");

    config.run.steps = 9;
    config.run.restore_file = Some("seam.chk".into());
    let mut resumed = Simulation::from_config_without_outputs(&config, dir).unwrap();
    resumed.write_checkpoint(&dir.join("loaded.chk")).unwrap();
    assert_eq!(
        std::fs::read(seam).unwrap(),
        std::fs::read(dir.join("loaded.chk")).unwrap()
    );
    let mut observed = 0;
    resumed
        .run_streaming(None, |event| {
            if let RunEvent::Pressure {
                step,
                endpoint,
                interval,
                ..
            } = event
            {
                assert_eq!(samples[*step].0, *step);
                assert_eq!(&samples[*step].1, endpoint);
                assert_eq!(&samples[*step].2, interval);
                observed += 1;
            }
        })
        .unwrap();
    assert_eq!(observed, 10);
    resumed.write_checkpoint(&dir.join("resumed.chk")).unwrap();
    assert_eq!(
        std::fs::read(dir.join("direct.chk")).unwrap(),
        std::fs::read(dir.join("resumed.chk")).unwrap()
    );
}
