//! File runner for the opt-in resident GPU NVE path.

use super::{
    endpoint_pressure, open_log, open_pressure_output, open_trajectory, ConservationApplicability,
    EnergyMonitor, InputConfig, IntegratorSpec, MissingTensor, MissingTensorReason,
    ModelEvaluation, ModelSpec, ModenaError, Path, Result, RunSummary, Simulation, StructureSpec,
    TensorAvailability, ThermostatSpec,
};
use crate::gpu_comm::{GpuResidentNve, ResidentSnapshot, ResidentTransfers};
use std::fs::File;
use std::io::{BufRead, BufReader};

const ENERGY_BATCH: usize = 256;

/// Run the supported resident GPU domain from the usual TOML input.
pub fn run_resident_from_file(path: impl AsRef<Path>) -> Result<(RunSummary, ResidentTransfers)> {
    let path = path.as_ref();
    let config = InputConfig::from_path(path)?;
    let base_dir = path
        .parent()
        .ok_or_else(|| ModenaError::Input("input file has no parent dir".into()))?;
    run_resident(&config, base_dir)
}

/// Run resident velocity Verlet with the usual log and trajectory output cadence.
pub fn run_resident(
    config: &InputConfig,
    base_dir: &Path,
) -> Result<(RunSummary, ResidentTransfers)> {
    let config = config.normalized()?;
    let (sigma, epsilon, cutoff) = resident_parameters(&config)?;
    check_atom_count(&config.structure, base_dir)?;
    let mut host = Simulation::from_config_without_outputs(&config, base_dir)?;
    let mut gpu = GpuResidentNve::new(&host.system, sigma, epsilon, cutoff, host.dt)?
        .ok_or_else(|| ModenaError::Config("resident GPU adapter is unavailable".into()))?;
    let initial = gpu.observe_energy()?;
    take_snapshot(&mut host, gpu.observe()?)?;
    let mut energies = host.energies();
    let mut monitor = EnergyMonitor::new(
        initial.kinetic + initial.potential,
        host.system.n(),
        initial.kinetic,
        ConservationApplicability::Nve,
    )?;
    if let Some(thresholds) = host.energy_error_thresholds {
        monitor = monitor.with_thresholds(thresholds)?;
    }
    // Finish validation and the first device observation before opening output.
    host.pressure_writer = open_pressure_output(&config.run, base_dir)?;
    host.trajectory_writer = open_trajectory(&config.run, base_dir)?;
    host.log_writer = open_log(&config.run, base_dir)?;
    host.write_sample(0, 0.0, &energies)?;
    if host.pressure_writer.is_some() {
        host.emit_pressure(0, 0.0, &mut |_| {})?;
    }

    let thermo = host.log_writer.is_some() || host.pressure_writer.is_some();
    let frames = host.trajectory_writer.is_some();
    while gpu.step() < host.steps {
        let target = next_observation(&host, gpu.step(), thermo, frames);
        while gpu.step() < target {
            let start = gpu.step();
            let count = (target - start).min(ENERGY_BATCH);
            let history = gpu.advance_with_energy(count)?;
            if history.len() != count || gpu.step() != start + count {
                return Err(ModenaError::Physics(
                    "misaligned resident GPU energy history".into(),
                ));
            }
            for (offset, step) in history.into_iter().enumerate() {
                let time = (start + offset + 1) as f64 * host.dt;
                monitor.observe(time, step.kinetic + step.potential)?;
            }
        }
        take_snapshot(&mut host, gpu.observe()?)?;
        energies = host.energies();
        let time = host.display_time(target as f64 * host.dt);
        if thermo && target.is_multiple_of(host.log_every) {
            host.log_sample(target, time, &energies)?;
            if host.pressure_writer.is_some() {
                host.emit_pressure(target, time, &mut |_| {})?;
            }
        }
        if frames && target.is_multiple_of(host.trajectory_every) {
            host.frame(target, time, &energies)?;
        }
    }
    if let Some(log) = host.log_writer.as_mut() {
        log.flush()?;
    }
    if let Some(pressure) = host.pressure_writer.as_mut() {
        use std::io::Write;
        pressure.flush()?;
    }
    let summary = RunSummary {
        steps: gpu.step(),
        final_energies: host.display_energies(&energies),
        conservation: monitor.report(),
        metadata: host.metadata(),
    };
    Ok((summary, gpu.transfers()))
}

fn check_atom_count(structure: &StructureSpec, base_dir: &Path) -> Result<()> {
    let count =
        match structure {
            StructureSpec::Fcc { replicas, .. } | StructureSpec::RandomAlloy { replicas, .. } => {
                replicas
                    .iter()
                    .try_fold(4usize, |n, &axis| n.checked_mul(axis as usize))
            }
            StructureSpec::Xyz { file, .. } => {
                let mut header = String::new();
                BufReader::new(File::open(base_dir.join(file))?).read_line(&mut header)?;
                Some(header.trim().parse().map_err(|e| {
                    ModenaError::Input(format!("XYZ atom count not an integer: {e}"))
                })?)
            }
            StructureSpec::RockSalt { .. } | StructureSpec::Water { .. } => {
                return Err(ModenaError::Config(
                    "resident GPU requires a single-species unconstrained structure".into(),
                ));
            }
        };
    if !count.is_some_and(|n| (1..=GpuResidentNve::MAX_ATOMS).contains(&n)) {
        return Err(ModenaError::Config(format!(
            "resident GPU requires 1 to {} atoms",
            GpuResidentNve::MAX_ATOMS
        )));
    }
    Ok(())
}

fn resident_parameters(config: &InputConfig) -> Result<(f64, f64, f64)> {
    if !matches!(config.integrator, IntegratorSpec::VelocityVerlet { .. })
        || !matches!(config.thermostat, None | Some(ThermostatSpec::None))
        || config.constraints.is_some()
        || config.topology.is_some()
        || config.barostat.is_some()
        || config.electrostatics.is_some()
        || config.run.restore_file.is_some()
        || config.run.restart_file.is_some()
    {
        return Err(ModenaError::Config(
            "resident GPU requires a fresh, unconstrained velocity-Verlet NVE run at fixed volume"
                .into(),
        ));
    }
    let ModelSpec::LennardJones {
        sigma,
        epsilon,
        cutoff,
        types,
        overrides,
        ..
    } = &config.model
    else {
        return Err(ModenaError::Config(
            "resident GPU requires shifted-force Lennard-Jones".into(),
        ));
    };
    match types.as_slice() {
        [] if overrides.is_empty() => sigma
            .zip(*epsilon)
            .map(|(sigma, epsilon)| (sigma, epsilon, *cutoff))
            .ok_or_else(|| ModenaError::Config("Lennard-Jones needs sigma and epsilon".into())),
        [kind] if overrides.is_empty() => Ok((kind.sigma, kind.epsilon, *cutoff)),
        _ => Err(ModenaError::Config(
            "resident GPU requires one Lennard-Jones species and no pair overrides".into(),
        )),
    }
}

fn next_observation(host: &Simulation, step: usize, thermo: bool, frames: bool) -> usize {
    let mut target = host.steps;
    if thermo {
        target = target.min(step.saturating_add(host.log_every - step % host.log_every));
    }
    if frames {
        target =
            target.min(step.saturating_add(host.trajectory_every - step % host.trajectory_every));
    }
    target
}

fn take_snapshot(host: &mut Simulation, snapshot: ResidentSnapshot) -> Result<()> {
    for (destination, source) in [
        (&mut host.system.positions, snapshot.positions),
        (&mut host.system.velocities, snapshot.velocities),
        (&mut host.system.forces, snapshot.forces),
    ] {
        for (to, from) in destination.iter_mut().zip(source) {
            *to = f64::from(from);
        }
    }
    host.current_step = snapshot.step;
    host.current_model = ModelEvaluation {
        energy: snapshot.potential,
        scalar_virial: snapshot.virial,
        tensor: TensorAvailability::Missing(vec![MissingTensor {
            component: "resident_gpu_pairs".into(),
            reason: MissingTensorReason::UnsupportedBackend,
        }]),
    };
    host.endpoint = endpoint_pressure(&host.system, &host.current_model, None)?;
    Ok(())
}
