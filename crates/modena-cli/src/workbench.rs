//! Build a bounded, self-contained trajectory viewer from the CPU event stream.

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

fn collect(input: &Path) -> Result<Report> {
    let config = InputConfig::from_path(input)
        .with_context(|| format!("failed to read input file {}", input.display()))?;
    let base_dir = input.parent().unwrap_or_else(|| Path::new("."));
    let mut sim = Simulation::from_config_without_outputs(&config, base_dir)?;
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
    // The first state has a Thermo event but no Frame event. Mirror the engine's
    // f32 display conversion once, before integration moves any particle.
    let initial = (0..n)
        .flat_map(|i| system.pos(i).0.map(|v| v as f32 * scale as f32))
        .collect();
    let mut frames = vec![Frame {
        step: start,
        time: 0.0,
        p: initial,
    }];
    let mut rows = Vec::new();
    let mut dt = 0.0;
    let summary = sim.run_streaming(None, |event| match event {
        RunEvent::Started { dt: interval, .. } => dt = *interval,
        RunEvent::Frame {
            step,
            time,
            positions,
        } => frames.push(Frame {
            step: *step,
            time: *time,
            p: positions.clone(),
        }),
        RunEvent::Thermo {
            step,
            time,
            energies,
            ..
        } => rows.push(Sample {
            step: *step,
            time: *time,
            energies: *energies,
        }),
        _ => {}
    })?;
    frames[0].time = rows
        .first()
        .context("missing initial thermodynamic sample")?
        .time;
    // serde_json would turn a non-finite float into null, which could silently
    // become zero in JavaScript arithmetic.
    ensure!(
        dt.is_finite()
            && cube.is_none_or(|l| l.is_finite() && l > 0.0)
            && symbols.len() == n
            && frames.iter().all(|f| f.time.is_finite()
                && f.p.len() == 3 * n
                && f.p.iter().all(|v| v.is_finite()))
            && rows.iter().all(|r| {
                let e = r.energies;
                [
                    r.time,
                    e.kinetic,
                    e.potential,
                    e.total,
                    e.temperature,
                    e.pressure,
                    e.virial,
                ]
                .iter()
                .all(|v| v.is_finite())
            }),
        "invalid or non-finite Workbench data"
    );
    Ok(Report {
        name: input
            .file_stem()
            .unwrap_or_default()
            .to_string_lossy()
            .into_owned(),
        units: meta.output_units,
        cube,
        symbols,
        frames,
        rows,
        native: Details {
            version: env!("CARGO_PKG_VERSION"),
            ensemble: meta.ensemble,
            pressure_status: meta.pressure_status,
            kinetic_dof: meta.kinetic_dof,
            constraint_count: meta.constraint_count,
            // A u64 seed may not round trip through a JavaScript Number.
            seed: spec.seed.to_string(),
            dt,
            start_step: start,
            end_step: end,
            trajectory_every: spec.trajectory_every,
            log_every: spec.log_every,
            conservation: summary.conservation,
        },
    })
}

fn page() -> String {
    macro_rules! asset {
        ($name:literal) => {
            include_str!(concat!("../workbench/src/", $name))
        };
    }
    asset!("index.html")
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
    let report = collect(input)?;
    let html = page();
    let (before, after) = html
        .split_once("@data")
        .context("missing Workbench data slot")?;
    // Keep data in an inert script block. A filename or atom label containing
    // </script> cannot close the block, and data never passes through templating.
    let json = serde_json::to_string(&report)?.replace('<', "\\u003c");
    let mut file = File::create_new(output)
        .with_context(|| format!("could not create {}", output.display()))?;
    let result = [before, &json, after]
        .iter()
        .try_for_each(|s| file.write_all(s.as_bytes()));
    if let Err(err) = result {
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
