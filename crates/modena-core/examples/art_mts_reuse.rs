//! Controlled comparison on archived ART-MTS v1.1.0 fixtures. CPU only.
//! All six arms go through the same MODENA solver and interval endpoint tests.
use modena_core::art_mts::{
    run_with_options, Budget, Options, Pair, Policy, Quartic, Run, State, Status,
};
use serde::Deserialize;
use std::fs::File;
use std::hint::black_box;
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::time::Instant;

const DATA: &str = include_str!("art_mts/reference110.json");

#[derive(Deserialize)]
struct Fixtures {
    cases: Vec<Case>,
}

#[derive(Deserialize)]
struct Choice {
    ticks: u64,
    inner: u32,
}

#[derive(Deserialize)]
struct Case {
    id: String,
    omega: [f64; 2],
    lambda: [f64; 2],
    gamma: f64,
    q: [f64; 2],
    p: [f64; 2],
    trajectory: String,
    energy: String,
    horizon_ticks: u64,
    max_accepted_steps: usize,
    max_attempts: usize,
    outer_ticks: Vec<u64>,
    inner: Vec<u32>,
    costs: Vec<(u32, u64)>,
    fixed_interval: Choice,
}

fn budget_value(s: &str) -> f64 {
    let (a, b) = s.split_once('/').unwrap();
    let denominator: u32 = b.parse().unwrap();
    let z = f64::from(a.parse::<u32>().unwrap()) / f64::from(denominator);
    if denominator.is_power_of_two() {
        z
    } else {
        z.next_down()
    }
}

struct Problem {
    m: Quartic,
    x: State,
    b: Budget,
    menu: Vec<Pair>,
}
impl Problem {
    fn new(c: &Case) -> Self {
        Self {
            m: Quartic::new(c.omega, c.lambda, c.gamma).unwrap(),
            x: State { q: c.q, p: c.p },
            b: Budget {
                horizon_ticks: c.horizon_ticks,
                trajectory: budget_value(&c.trajectory),
                energy: budget_value(&c.energy),
                max_steps: c.max_accepted_steps,
                max_proposals: c.max_attempts,
            },
            menu: c
                .outer_ticks
                .iter()
                .flat_map(|&ticks| c.inner.iter().map(move |&inner| Pair { ticks, inner }))
                .collect(),
        }
    }
}
struct Arm {
    name: &'static str,
    policy: Policy,
    options: Options,
}
impl Arm {
    fn adaptive(name: &'static str, c: &Case, filters: bool, reuse: bool) -> Self {
        Self {
            name,
            policy: Policy::Adaptive,
            options: Options {
                costs: c.costs.clone(),
                reuse,
                global_screen: filters,
                pretrial_energy: filters,
                ..Options::default()
            },
        }
    }
    fn fixed(name: &'static str, pair: Pair) -> Self {
        Self {
            name,
            policy: Policy::Fixed {
                pair,
                certified: true,
            },
            options: Options::default(),
        }
    }
    fn run(&self, p: &Problem) -> Run {
        run_with_options(p.m, p.x, p.b, &p.menu, self.policy, &self.options).unwrap()
    }
    fn time(&self, p: &Problem, batch: usize) -> (f64, Run) {
        let start = Instant::now();
        for _ in 1..batch {
            black_box(self.run(p));
        }
        let r = black_box(self.run(p));
        (start.elapsed().as_secs_f64() * 1e6 / batch as f64, r)
    }
    fn warmup(&self, p: &Problem) -> usize {
        let (us, _) = self.time(p, 1);
        (500. / us).ceil().clamp(1., 128.) as usize
    }
}
fn median(v: &[f64]) -> f64 {
    let mut arr = v.to_vec();
    arr.sort_by(f64::total_cmp);
    (arr[(arr.len() - 1) / 2] + arr[arr.len() / 2]) / 2.
}

fn check_path(a: &Run, b: &Run) {
    assert_eq!(a.status, b.status);
    assert_eq!(a.time_tick, b.time_tick);
    assert_eq!(a.accepted.len(), b.accepted.len());
    for (x, y) in a.accepted.iter().zip(&b.accepted) {
        assert_eq!(
            (x.tick, x.pair, x.state, x.d, x.e),
            (y.tick, y.pair, y.state, y.d, y.e)
        );
    }
}

fn tune(c: &Case, p: &Problem, out: &mut impl Write) -> Pair {
    let mut best: Option<(Pair, f64)> = None;
    for &pair in &p.menu {
        // n = 1 is full Velocity Verlet, not a split MTS baseline.
        if pair.inner == 1 || !p.m.stable(pair.h(), pair.inner) {
            continue;
        }
        let arm = Arm::fixed("grid", pair);
        let r = arm.run(p);
        let mut times = Vec::new();
        if r.status == Status::Completed {
            let batch = arm.warmup(p);
            for _ in 0..9 {
                let (us, second) = arm.time(p, batch);
                check_path(&r, &second);
                times.push(us);
            }
            let med = median(&times);
            if best.is_none_or(|(_, t)| med < t) {
                best = Some((pair, med));
            }
        }
        let med = if times.is_empty() {
            f64::NAN
        } else {
            median(&times)
        };
        writeln!(
            out,
            "{},{},{},{:?},{},{med:.9},{}",
            c.id,
            pair.ticks,
            pair.inner,
            r.status,
            r.time_tick,
            times
                .iter()
                .map(f64::to_string)
                .collect::<Vec<_>>()
                .join(" ")
        )
        .unwrap();
    }
    best.unwrap_or_else(|| panic!("no eligible fixed MTS on {}", c.id))
        .0
}

fn main() {
    let mut args = std::env::args().skip(1);
    let dest = PathBuf::from(args.next().expect("new output directory"));
    let reps: usize = args.next().map_or(60, |n| n.parse().unwrap());
    assert!((3..=120).contains(&reps));
    let names: Vec<_> = args.collect();
    std::fs::create_dir_all(&dest).unwrap();
    let file = |name: &str| {
        BufWriter::new(File::create_new(dest.join(name)).expect("use a new directory"))
    };
    let mut grid = file("grid.csv");
    let mut runs = file("runs.csv");
    let mut summary = file("summary.csv");
    let mut trace = file("trace.csv");
    writeln!(
        grid,
        "case,ticks,inner,status,reached_ticks,median_us,samples_us"
    )
    .unwrap();
    writeln!(runs, "case,method,rep,order,batch,us").unwrap();
    writeln!(summary,"case,method,status,reached_ticks,accepted,inner_steps,fixed_ticks,fixed_inner,examined,proposals,skipped,rejected,certificates,invalid_bounds,global_durations,pretrial_checks,pretrial_reject,reuse_attempts,reuse_hits,fast_calls,slow_calls,max_energy_drift,median_us").unwrap();
    writeln!(
        trace,
        "case,frequency,method,tick,h_ticks,n,q1,q2,p1,p2,D,E"
    )
    .unwrap();
    let fixtures: Fixtures = serde_json::from_str(DATA).unwrap();
    assert_eq!(fixtures.cases.len(), 25);
    assert!(names
        .iter()
        .all(|id| fixtures.cases.iter().any(|c| c.id == *id)));
    for (no, c) in fixtures.cases.iter().enumerate() {
        if !names.is_empty() && !names.contains(&c.id) {
            continue;
        }
        let p = Problem::new(c);
        let tuned = tune(c, &p, &mut grid);
        let orig = &c.fixed_interval;
        let arms = [
            Arm::adaptive("interval", c, false, false),
            Arm::adaptive("filtered", c, true, false),
            Arm::adaptive("reuse_only", c, false, true),
            Arm::adaptive("reuse", c, true, true),
            Arm::fixed("mts_tuned", tuned),
            Arm::fixed(
                "fixed_archive",
                Pair {
                    ticks: orig.ticks,
                    inner: orig.inner,
                },
            ),
        ];
        let batch = arms.each_ref().map(|arm| arm.warmup(&p));
        let checks = arms.each_ref().map(|arm| arm.run(&p));
        check_path(&checks[0], &checks[1]);
        check_path(&checks[2], &checks[3]);
        let mut times = arms.each_ref().map(|_| Vec::new());
        // Six-arm Williams design. Each six-row block balances position and
        // first-order carry-over. Grid tuning and checks are outside timers.
        for rep in 0..reps {
            for (order, offset) in [0, 1, 5, 2, 4, 3].into_iter().enumerate() {
                let i = (offset + rep + no) % arms.len();
                let (us, r) = arms[i].time(&p, batch[i]);
                check_path(&checks[i], &r);
                times[i].push(us);
                writeln!(
                    runs,
                    "{},{},{rep},{order},{},{us:.9}",
                    c.id, arms[i].name, batch[i]
                )
                .unwrap();
            }
        }
        for ((arm, r), values) in arms.iter().zip(&checks).zip(&times) {
            let (ht, n) = match arm.policy {
                Policy::Fixed { pair, .. } => (pair.ticks, pair.inner),
                _ => (0, 0),
            };
            let inner: u64 = r.accepted.iter().map(|a| u64::from(a.pair.inner)).sum();
            assert_eq!(r.examined, r.proposals + r.skipped);
            assert_eq!(r.proposals, r.accepted.len() + r.rejected);
            assert_eq!(r.invalid_bounds, 0);
            let mut drift = f64::NAN;
            for a in &r.accepted {
                drift = drift.max((p.m.energy(a.state) - p.m.energy(p.x)).abs());
                writeln!(
                    trace,
                    "{},{},{},{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
                    c.id,
                    c.omega[1],
                    arm.name,
                    a.tick,
                    a.pair.ticks,
                    a.pair.inner,
                    a.state.q[0],
                    a.state.q[1],
                    a.state.p[0],
                    a.state.p[1],
                    a.d,
                    a.e
                )
                .unwrap();
            }
            writeln!(summary,"{},{},{:?},{},{},{inner},{ht},{n},{},{},{},{},{},{},{},{},{},{},{},{},{},{drift:.17e},{:.9}",
                 c.id,arm.name,r.status,r.time_tick,r.accepted.len(),r.examined,r.proposals,
                 r.skipped,r.rejected,r.certificates,r.invalid_bounds,r.global_durations,
                 r.pretrial_checks,r.pretrial_reject,r.reuse_attempts,r.reuse_hits,
                 r.fast_calls,r.slow_calls,median(values)).unwrap();
        }
        println!(
            "{} reuse {:?} {:.2} us, fixed {:.2} us, ratio {:.4}",
            c.id,
            checks[3].status,
            median(&times[3]),
            median(&times[4]),
            median(&times[3]) / median(&times[4])
        );
    }
    for w in [&mut grid, &mut runs, &mut summary, &mut trace] {
        w.flush().unwrap();
    }
}
