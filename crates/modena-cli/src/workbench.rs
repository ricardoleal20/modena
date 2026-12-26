//! MODENA Workbench. Both live and offline paths consume the same CPU events.

mod config;
mod http;
mod session;
pub use http::serve;

use std::fs::File;
use std::io::Write;
use std::path::Path;

use anyhow::{ensure, Context, Result};
use modena_core::{
    ConservationReport, Energies, Ensemble, InputConfig, PressureStatus, RunEvent, Simulation,
    UnitSystem,
};
use serde::Serialize;

#[derive(Serialize)]
struct Frame {
    step: usize,
    time: f64,
    p: Vec<f32>,
}

#[derive(Serialize)]
struct Sample {
    step: usize,
    time: f64,
    #[serde(flatten)]
    energies: Energies,
}

#[derive(Serialize)]
struct Details {
    version: &'static str,
    ensemble: Ensemble,
    pressure_status: PressureStatus,
    kinetic_dof: usize,
    constraint_count: usize,
    seed: String,
    dt: f64,
    start_step: usize,
    end_step: usize,
    trajectory_every: usize,
    log_every: usize,
    conservation: ConservationReport,
}

#[derive(Serialize)]
struct Report {
    name: String,
    units: UnitSystem,
    #[serde(rename = "L")]
    cube: Option<f64>,
    symbols: Vec<String>,
    frames: Vec<Frame>,
    rows: Vec<Sample>,
    native: Details,
}

// Output strides refer to global steps, including when starting from a checkpoint.
// The segment's first sample is unconditional.
fn budget(start: usize, end: usize, atoms: usize, trajectory: usize, log: usize) -> Result<()> {
    ensure!(trajectory > 0 && log > 0, "output strides must be positive");
    ensure!(
        (end as u64) < (1_u64 << 53),
        "step exceeds JavaScript's exact integer range"
    );
    ensure!(
        (1..=5000).contains(&atoms),
        "Workbench supports 1 to 5,000 particles"
    );
    let frames = end / trajectory - start / trajectory;
    let rows = end / log - start / log;
    ensure!(
        frames < 100_000 && frames < 1_000_000 / atoms,
        "Workbench limits are 100,000 frames and one million particle positions. Increase trajectory_every or shorten the run"
    );
    ensure!(
        rows < 150_000,
        "Workbench supports 150,000 thermodynamic samples. Increase log_every or shorten the run"
    );
    Ok(())
}

fn prepare(input: &Path) -> Result<(Simulation, Report)> {
    let config = InputConfig::from_path(input)
        .with_context(|| format!("failed to read input file {}", input.display()))?;
    let base_dir = input.parent().unwrap_or_else(|| Path::new("."));
    let name = input
        .file_stem()
        .unwrap_or_default()
        .to_string_lossy()
        .into_owned();
    prepare_config(&config, base_dir, name)
}

fn prepare_config(
    config: &InputConfig,
    base_dir: &Path,
    name: String,
) -> Result<(Simulation, Report)> {
    let sim = Simulation::from_config_without_outputs(config, base_dir)?;
    let spec = &config.run;
    let start = sim.current_step();
    let end = start
        .checked_add(spec.steps)
        .context("step count overflow")?;
    let system = sim.system();
    let n = system.n();
    budget(start, end, n, spec.trajectory_every, spec.log_every)?;

    let meta = sim.metadata();
    let scale = config.unit_factors.map_or(1.0, |f| f.sigma);
    let cell = system.box_size;
    let [x, y, z] = cell.size.into_inner();
    // Frame events do not contain a cell matrix. Never infer a fixed box for NPT.
    let cube = (matches!(meta.ensemble, Ensemble::Nve | Ensemble::Nvt)
        && !cell.is_triclinic()
        && x == y
        && y == z)
        .then_some(x * scale);
    let symbols = system.elements.clone();
    // The runner emits an initial Thermo but the first Frame comes later.
    let (time, p) = sim.trajectory_snapshot()?;
    let initial = Frame {
        step: start,
        time,
        p,
    };
    ensure!(
        cube.is_none_or(|l| l.is_finite() && l > 0.0) && symbols.len() == n && initial.valid(n),
        "invalid initial Workbench geometry"
    );
    let report = Report {
        name,
        units: meta.output_units,
        cube,
        symbols,
        frames: vec![initial],
        rows: Vec::new(),
        native: Details {
            version: env!("CARGO_PKG_VERSION"),
            ensemble: meta.ensemble,
            pressure_status: meta.pressure_status,
            kinetic_dof: meta.kinetic_dof,
            constraint_count: meta.constraint_count,
            // A u64 seed may not round trip through a JavaScript Number.
            seed: spec.seed.to_string(),
            dt: 0.0,
            start_step: start,
            end_step: end,
            trajectory_every: spec.trajectory_every,
            log_every: spec.log_every,
            conservation: ConservationReport::pending(0.0),
        },
    };
    Ok((sim, report))
}

impl Frame {
    fn valid(&self, atoms: usize) -> bool {
        self.time.is_finite() && self.p.len() == 3 * atoms && self.p.iter().all(|v| v.is_finite())
    }
}

impl Report {
    // A non-finite float would become JSON null and could be interpreted as zero.
    fn record(&mut self, event: &RunEvent) -> Result<()> {
        match event {
            RunEvent::Started { dt, .. } => {
                ensure!(dt.is_finite(), "invalid time step");
                self.native.dt = *dt;
            }
            RunEvent::Frame {
                step,
                time,
                positions,
            } => {
                let f = Frame {
                    step: *step,
                    time: *time,
                    p: positions.clone(),
                };
                ensure!(f.valid(self.symbols.len()), "invalid frame at step {step}");
                self.frames.push(f);
            }
            RunEvent::Thermo {
                step,
                time,
                energies: e,
                conservation,
            } => {
                ensure!(
                    [
                        *time,
                        e.kinetic,
                        e.potential,
                        e.total,
                        e.temperature,
                        e.pressure,
                        e.virial
                    ]
                    .iter()
                    .all(|v| v.is_finite()),
                    "invalid sample at step {step}"
                );
                self.rows.push(Sample {
                    step: *step,
                    time: *time,
                    energies: *e,
                });
                self.native.conservation = *conservation;
            }
            RunEvent::Finished { summary } => {
                self.native.end_step = self.native.start_step + summary.steps;
                self.native.conservation = summary.conservation;
            }
            RunEvent::Pressure { .. } | RunEvent::Failed { .. } => {}
        }
        Ok(())
    }

    fn html(&self, live: bool) -> Result<String> {
        ensure!(
            !self.rows.is_empty(),
            "missing initial thermodynamic sample"
        );
        let html = page(live);
        let (before, after) = html
            .split_once("@data")
            .context("missing Workbench data slot")?;
        // Keep input strings in inert JSON. A filename or label containing
        // </script> cannot end the block or become a template directive.
        let json = serde_json::to_string(self)?.replace('<', "\\u003c");
        Ok([before, &json, after].concat())
    }
}

macro_rules! asset {
    ($name:literal) => {
        include_str!(concat!("../workbench/src/", $name))
    };
}

fn setup_page() -> String {
    asset!("setup.html")
        .replace("@logo", asset!("icon.txt").trim())
        .replace("@style", asset!("setup.css"))
        .replace("@icons", asset!("icons.js"))
        .replace("@script", asset!("setup.js"))
}

fn page(live: bool) -> String {
    asset!("index.html")
        .replace("@connect", if live { "connect-src 'self';" } else { "" })
        .replace("@interactive", if live { "true" } else { "false" })
        .replace("@live", if live { asset!("live.js") } else { "" })
        .replace("@logo", asset!("icon.txt").trim())
        .replace("@style", asset!("style.css"))
        .replace("@io", asset!("io.js"))
        .replace("@math", asset!("math.js"))
        .replace("@icons", asset!("icons.js"))
        .replace("@app", asset!("app.js"))
        .replace("@view", asset!("view.js"))
        .replace("@plot", asset!("plot.js"))
        .replace("@actions", asset!("actions.js"))
}

pub fn run(input: &Path, output: &Path) -> Result<()> {
    ensure!(
        output
            .extension()
            .is_some_and(|ext| ext.eq_ignore_ascii_case("html")),
        "use a new .html file for the Workbench report"
    );
    ensure!(
        !output.try_exists()?,
        "output already exists: {}",
        output.display()
    );
    let (mut sim, mut report) = prepare(input)?;
    let mut recording = Ok(());
    sim.run_streaming(None, |event| {
        if recording.is_ok() {
            recording = report.record(event);
        }
    })?;
    recording?;
    let html = report.html(false)?;
    let mut file = File::create_new(output)
        .with_context(|| format!("could not create {}", output.display()))?;
    if let Err(err) = file.write_all(html.as_bytes()) {
        drop(file);
        let _ = std::fs::remove_file(output);
        return Err(err).context("could not write Workbench report");
    }
    println!(
        "MODENA Workbench · particles {} · frames {} · thermodynamic samples {}\nOpen {} in a browser.",
        report.symbols.len(),
        report.frames.len(),
        report.rows.len(),
        output.display()
    );
    Ok(())
}
