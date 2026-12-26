//! Isolated experiment entry point. The standard simulation runner assumes a
//! fixed outer dt and accepts models outside the quartic certificate's scope.
use anyhow::{ensure, Context, Result};
use modena_core::art_mts::{
    run_with_options, Budget, Options, Pair, Policy, Quartic, Run, Screen, State, Status, TICK,
};
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::BTreeSet;
use std::fs::File;
use std::io::{BufWriter, Read, Write};
use std::path::Path;

#[derive(clap::Args)]
pub(super) struct Controls {
    /// Include diagnostic phase timers (ns) in the JSON summary.
    #[arg(long)]
    profile: bool,
    /// Enable both filters and prioritize a previously accepted pair with fresh checks.
    #[arg(long)]
    reuse: bool,
    /// Enable global duration and pretrial energy filters without changing the search order.
    #[arg(long)]
    validated_filters: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    system: Oscillators,
    budget: Limits,
    search: Search,
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Oscillators {
    omega: [f64; 2],
    lambda: [f64; 2],
    gamma: f64,
    q: [f64; 2],
    p: [f64; 2],
}

#[derive(Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
struct Limits {
    horizon_ticks: u64,
    trajectory: f64,
    energy: f64,
    max_steps: usize,
    max_proposals: usize,
}

#[derive(Copy, Clone, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
enum Filter {
    Estimate,
    Interval,
    Exhaustive,
}

#[derive(Deserialize, Serialize)]
#[serde(tag = "policy", rename_all = "snake_case", deny_unknown_fields)]
enum Search {
    Adaptive {
        outer_ticks: Vec<u64>,
        inner: Vec<u32>,
        screen: Filter,
        #[serde(default)]
        reuse: bool,
        #[serde(default)]
        costs: Vec<(u32, u64)>,
    },
    Fixed {
        ticks: u64,
        inner: u32,
        certified: bool,
    },
}

struct Schedule {
    method: &'static str,
    policy: Policy,
    menu: Vec<Pair>,
    options: Options,
}

impl Search {
    fn schedule(&self) -> Result<Schedule> {
        match self {
            Self::Adaptive {
                outer_ticks,
                inner,
                screen,
                reuse,
                costs,
            } => {
                ensure!(
                    !outer_ticks.is_empty() && !inner.is_empty(),
                    "empty candidate menu"
                );
                ensure!(
                    outer_ticks.len().saturating_mul(inner.len()) <= 4096,
                    "at most 4096 menu pairs are supported by the CLI"
                );
                ensure!(
                    outer_ticks.iter().collect::<BTreeSet<_>>().len() == outer_ticks.len()
                        && inner.iter().collect::<BTreeSet<_>>().len() == inner.len(),
                    "duplicate outer_ticks or inner value"
                );
                let (method, screen) = match screen {
                    Filter::Estimate => ("art_mts_estimate", Screen::Estimate),
                    Filter::Interval => ("art_mts_interval", Screen::Interval),
                    Filter::Exhaustive => ("art_mts_exhaustive", Screen::Exhaustive),
                };
                let options = Options {
                    screen,
                    costs: costs.clone(),
                    reuse: *reuse,
                    ..Options::default()
                };
                let menu = outer_ticks
                    .iter()
                    .flat_map(|&ticks| inner.iter().map(move |&inner| Pair { ticks, inner }))
                    .collect();
                Ok(Schedule {
                    method,
                    policy: Policy::Adaptive,
                    menu,
                    options,
                })
            }
            Self::Fixed {
                ticks,
                inner,
                certified,
            } => {
                let pair = Pair {
                    ticks: *ticks,
                    inner: *inner,
                };
                let method = match (pair.inner, *certified) {
                    (1, true) => "vv_cert",
                    (1, false) => "vv_raw",
                    (_, true) => "mts_cert",
                    (_, false) => "mts_raw",
                };
                Ok(Schedule {
                    method,
                    policy: Policy::Fixed {
                        pair,
                        certified: *certified,
                    },
                    menu: vec![pair],
                    options: Options::default(),
                })
            }
        }
    }
}

fn write_trace(
    path: &Path,
    run: &Run,
    model: Quartic,
    method: &str,
    initial_h: f64,
    checked: bool,
) -> Result<()> {
    let file = File::create_new(path)
        .with_context(|| format!("cannot create new trace file {}", path.display()))?;
    let mut w = BufWriter::new(file);
    writeln!(
        w,
        "frequency,method,tick,h_ticks,n,q1,q2,p1,p2,D,E,energy,abs_delta_h"
    )?;
    for a in &run.accepted {
        let [x, y] = a.state.q;
        let [u, v] = a.state.p;
        let h = model.energy(a.state);
        write!(
            w,
            "{},{method},{},{},{},{x:.17e},{y:.17e},{u:.17e},{v:.17e},",
            model.omega()[1],
            a.tick,
            a.pair.ticks,
            a.pair.inner
        )?;
        if checked {
            write!(w, "{:.17e},{:.17e}", a.d, a.e)?;
        } else {
            write!(w, ",")?;
        }
        writeln!(w, ",{h:.17e},{:.17e}", (h - initial_h).abs())?;
    }
    w.flush()?;
    Ok(())
}

pub(super) fn execute(path: &Path, trace: Option<&Path>, controls: Controls) -> Result<()> {
    const MAX_BYTES: u64 = 65536;
    let mut text = String::new();
    File::open(path)
        .with_context(|| format!("cannot open {}", path.display()))?
        .take(MAX_BYTES + 1)
        .read_to_string(&mut text)?;
    ensure!(
        text.len() as u64 <= MAX_BYTES,
        "ART-MTS input exceeds 64 KiB"
    );
    let Input {
        system,
        budget,
        search,
    } = toml::from_str(&text).context("invalid ART-MTS TOML")?;
    let model = Quartic::new(system.omega, system.lambda, system.gamma)?;
    let initial = State {
        q: system.q,
        p: system.p,
    };
    let initial_h = model.energy(initial);
    ensure!(
        budget.max_steps <= 1_000_000,
        "max_steps exceeds the CLI trace limit of 1000000"
    );
    let b = Budget {
        horizon_ticks: budget.horizon_ticks,
        trajectory: budget.trajectory,
        energy: budget.energy,
        max_steps: budget.max_steps,
        max_proposals: budget.max_proposals,
    };
    let mut s = search.schedule()?;
    s.options.profile = controls.profile;
    s.options.reuse |= controls.reuse;
    let filters = s.options.reuse || controls.validated_filters;
    s.options.global_screen = filters;
    s.options.pretrial_energy = filters;
    let checked = !matches!(
        s.policy,
        Policy::Fixed {
            certified: false,
            ..
        }
    );
    let r = run_with_options(model, initial, b, &s.menu, s.policy, &s.options)?;
    let mut max_drift = 0.0_f64;
    let mut inner_steps = 0_u64;
    for a in &r.accepted {
        let drift = (model.energy(a.state) - initial_h).abs();
        ensure!(drift.is_finite(), "nonfinite energy drift");
        if checked {
            ensure!(
                a.d.is_finite() && a.e.is_finite(),
                "nonfinite accepted bound"
            );
        }
        max_drift = max_drift.max(drift);
        inner_steps += u64::from(a.pair.inner);
    }
    if let Some(path) = trace {
        write_trace(path, &r, model, s.method, initial_h, checked)?;
    }
    let status = match r.status {
        Status::Completed => "completed",
        Status::Limit => "limit",
        Status::Exhausted => "exhausted",
    };
    let summary = json!({
        "protocol": "modena-art-mts-v1",
        "model": "coupled_quartic",
        "units": "dimensionless",
        "status": status,
        "method": s.method,
        "system": system, "budget": budget, "search": search,
        "reuse": s.options.reuse, "global_screen": s.options.global_screen,
        "pretrial_energy": s.options.pretrial_energy,
        "bound_check": if checked { "experimental_interval" } else { "none" },
        "tick_size": TICK,
        "reached_ticks": r.time_tick,
        "reached_time": r.time_tick as f64 * TICK,
        "initial": {"q": initial.q, "p": initial.p, "energy": initial_h},
        "last": {"q": r.state.q, "p": r.state.p, "energy": model.energy(r.state)},
        "max_abs_energy_drift": max_drift,
        "propagation_factor": checked.then_some(r.mu_factor),
        "accepted": r.accepted.len(), "inner_steps": inner_steps,
        "examined": r.examined, "proposals": r.proposals, "screens": r.screens,
        "certificates": r.certificates, "skipped": r.skipped,
        "invalid_bounds": r.invalid_bounds,
        "reuse_attempts": r.reuse_attempts, "reuse_hits": r.reuse_hits,
        "global_durations": r.global_durations,
        "pretrial_checks": r.pretrial_checks, "pretrial_reject": r.pretrial_reject,
        "phases_ns": controls.profile.then(|| json!({
            "screen": r.phases.screen_ns, "certificate": r.phases.certificate_ns,
            "trial": r.phases.trial_ns, "transaction": r.phases.transaction_ns,
        })),
        "rejected": r.rejected, "fast_calls": r.fast_calls, "slow_calls": r.slow_calls,
    });
    writeln!(std::io::stdout().lock(), "{summary}")?;
    ensure!(
        r.status == Status::Completed,
        "ART-MTS {status} at tick {} of {}",
        r.time_tick,
        b.horizon_ticks
    );
    Ok(())
}
