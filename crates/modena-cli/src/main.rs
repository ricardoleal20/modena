//! `modena` — command-line interface for the MODENA MD engine.

mod art_mts;
mod workbench;

use std::io::Read;
use std::path::PathBuf;
use std::time::Instant;

use anyhow::{Context, Result};
use clap::{Parser, Subcommand};

use modena_core::runner::run_from_file;
use modena_core::{Ensemble, InputConfig, PressureStatus};

#[derive(Parser)]
#[command(
    name = "modena",
    version,
    about = "MODENA — Molecular Dynamics Engine for Numerical Atomistics"
)]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Launch MODENA Workbench, the official graphical interface, or save an offline report.
    Workbench {
        /// Load an existing TOML instead of opening the simulation builder.
        #[arg(short, long)]
        input: Option<PathBuf>,
        /// Print the builder URL without launching a browser.
        #[arg(long, conflicts_with = "output")]
        no_open: bool,
        /// Serve an interactive session on 127.0.0.1 (the default without -o).
        #[arg(long, conflicts_with = "output")]
        live: bool,
        /// Port for a live session. The default selects an available port automatically.
        #[arg(long, conflicts_with = "output")]
        port: Option<u16>,
        /// Run to completion and write a new offline HTML file without a server.
        #[arg(short, long, requires = "input")]
        output: Option<PathBuf>,
    },
    /// Integrate two coupled quartic oscillators with experimental ART-MTS or a fixed baseline.
    ArtMts {
        /// Strict ART-MTS TOML (see examples/art_mts).
        #[arg(short, long)]
        input: PathBuf,
        /// Write accepted steps as CSV to a new file, relative to the working directory.
        #[arg(long)]
        trace: Option<PathBuf>,
        #[command(flatten)]
        controls: art_mts::Controls,
    },
    /// Evaluate one strict Angstrom/eV native LJ JSON snapshot from stdin.
    Snapshot,
    /// Discover the installed optional ASE EMT provider as one JSON descriptor.
    ProviderInfo {
        #[arg(long, default_value = "python3")]
        python: String,
        /// Maximum discovery time, including Python startup.
        #[arg(long, default_value_t = 30000)]
        timeout_ms: u64,
    },
    /// Validate an input file without running (parses + builds the system).
    Check {
        #[arg(short, long)]
        input: PathBuf,
    },
    /// Run a simulation from an input file.
    Run {
        #[arg(short, long)]
        input: PathBuf,
        /// Use the resident GPU velocity-Verlet path for a supported NVE input.
        #[arg(long)]
        resident_gpu: bool,
        /// Emit energy diagnostics (reduced energy/time) and run metadata JSON lines.
        #[arg(long)]
        diagnostics_json: bool,
    },
}

fn main() -> Result<()> {
    let cli = Cli::parse();

    match cli.command {
        Command::Workbench {
            input,
            output,
            port,
            no_open,
            ..
        } => match output {
            Some(path) => workbench::run(&input.context("report requires --input")?, &path)?,
            None => workbench::serve(input.as_deref(), port.unwrap_or(0), no_open)?,
        },
        Command::ArtMts {
            input,
            trace,
            controls,
        } => art_mts::execute(&input, trace.as_deref(), controls)?,
        Command::Snapshot => {
            use modena_core::snapshot::{evaluate_lj_snapshot, LjSnapshot, MAX_SNAPSHOT_BYTES};
            let mut bytes = Vec::new();
            std::io::stdin()
                .lock()
                .take((MAX_SNAPSHOT_BYTES + 1) as u64)
                .read_to_end(&mut bytes)?;
            anyhow::ensure!(
                bytes.len() <= MAX_SNAPSHOT_BYTES,
                "snapshot input exceeds 8 MiB"
            );
            let input: LjSnapshot =
                serde_json::from_slice(&bytes).context("invalid snapshot JSON")?;
            let result = evaluate_lj_snapshot(&input).context("snapshot evaluation failed")?;
            println!("{}", serde_json::to_string(&result)?);
        }
        Command::ProviderInfo { python, timeout_ms } => {
            let identity = modena_core::describe_ase_emt(&python, timeout_ms)
                .context("failed to discover ASE EMT provider")?;
            println!("{}", serde_json::to_string(&identity)?);
        }
        Command::Check { input } => {
            let config = InputConfig::from_path(&input)
                .with_context(|| format!("failed to read input file {}", input.display()))?;
            let base_dir = input.parent().unwrap_or_else(|| std::path::Path::new("."));
            let sim = modena_core::Simulation::from_config_without_outputs(&config, base_dir)
                .context("failed to build simulation from config")?;
            println!(
                "OK: {} atoms, box = {:?}, ready to run {} steps.",
                sim.system().n(),
                sim.system().box_size.size.into_inner(),
                config.run.steps,
            );
        }
        Command::Run {
            input,
            resident_gpu,
            diagnostics_json,
        } => {
            println!("MODENA: loading {}", input.display());
            let start = Instant::now();
            let summary = run_with_backend(&input, resident_gpu).context("simulation failed")?;
            let elapsed = start.elapsed();
            let e = &summary.final_energies;
            println!(
                "MODENA: finished {} steps in {:.3?}",
                summary.steps, elapsed
            );
            println!(
                "  final  KE = {:.6}   PE = {:.6}   E_total = {:.6}",
                e.kinetic, e.potential, e.total
            );
            println!(
                "  final  T = {:.6}   P = {:.6}   W = {:.6}",
                e.temperature, e.pressure, e.virial
            );
            println!(
                "  thermo units = {:?} (real: kcal/mol, K, atm; reduced: engine units)",
                summary.metadata.output_units
            );
            if summary.metadata.pressure_status
                == PressureStatus::DiagnosticWithoutConstraintImpulseStress
            {
                println!("  pressure diagnostic: omits constraint impulse stress; constrained pressure is not validated");
            }
            if let Some(provider) = &summary.metadata.provider {
                println!(
                    "  provider = {} (ASE {}, NumPy {}; {})",
                    provider.provider, provider.ase_version, provider.numpy_version, provider.model
                );
                println!("  pressure derived from provider configurational stress");
            }
            let c = &summary.conservation;
            if summary.metadata.ensemble == Ensemble::Nve {
                println!(
                    "  conservation  drift = {:.3e}  (legacy relative change; not the verdict basis)",
                    c.relative_drift
                );
            } else {
                println!(
                    "  energy exchanged  relative change = {:.3e}  (legacy; NVE verdict not applicable)",
                    c.relative_drift
                );
            }
            if let Some(d) = &c.diagnostics {
                let normalized = d
                    .normalized_max_abs_deviation
                    .map(|x| format!("{x:.3e}"))
                    .unwrap_or_else(|| "unavailable (no finite normalized metric)".into());
                println!(
                    "  energy-error advisory  max|delta E| / initial KE = {normalized}  ({:?})",
                    c.verdict
                );
                let slope = d
                    .slope
                    .map(|x| format!("{x:.3e}"))
                    .unwrap_or_else(|| "unavailable".into());
                println!("  energy statistics (reduced energy/time): delta/N={:.3e}  range={:.3e}  RMS={:.3e}  slope={slope}  samples={}",
                    d.delta_per_atom, d.energy_range, d.rms_fluctuation, d.samples);
            }
            if diagnostics_json {
                println!(
                    "  energy diagnostics = {}",
                    serde_json::to_string(c).context("failed to serialize energy diagnostics")?
                );
                println!(
                    "  run metadata = {}",
                    serde_json::to_string(&summary.metadata)
                        .context("failed to serialize run metadata")?
                );
            }
            let per_step_us = elapsed.as_secs_f64() / summary.steps.max(1) as f64 * 1e6;
            println!(
                "  perf   {:.2} µs/step  ({:.0} steps/s)",
                per_step_us,
                1.0 / per_step_us * 1e6
            );
        }
    }
    Ok(())
}

fn run_with_backend(
    input: &std::path::Path,
    resident_gpu: bool,
) -> Result<modena_core::RunSummary> {
    if !resident_gpu {
        return Ok(run_from_file(input)?);
    }
    #[cfg(feature = "gpu")]
    {
        let (summary, transfers) = modena_core::runner::run_resident_from_file(input)?;
        println!(
            "  backend = resident_gpu, uploaded_bytes = {}, readback_bytes = {}, compute_submissions = {}",
            transfers.uploaded_bytes, transfers.readback_bytes, transfers.compute_submissions
        );
        Ok(summary)
    }
    #[cfg(not(feature = "gpu"))]
    anyhow::bail!("resident GPU requires a modena-cli build with --features gpu");
}
