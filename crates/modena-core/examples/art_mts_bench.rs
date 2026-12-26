//! Reproducible single-threaded experiment; independent RK4 audit, not a proof.
use modena_core::art_mts::{
    run_with_options, Budget, Options, Pair, Policy, Quartic, Run, Screen, State, Status, TICK,
};
use std::fs::File;
use std::io::{BufWriter, Write};
use std::{hint::black_box, time::Instant};

fn derivative(m: Quartic, x: State) -> State {
    State {
        q: x.p,
        p: m.acceleration(x.q),
    }
}
fn add(x: State, k: State, h: f64) -> State {
    State {
        q: std::array::from_fn(|i| x.q[i] + h * k.q[i]),
        p: std::array::from_fn(|i| x.p[i] + h * k.p[i]),
    }
}
fn rk4(m: Quartic, x: State, h: f64) -> State {
    let a = derivative(m, x);
    let b = derivative(m, add(x, a, h / 2.));
    let c = derivative(m, add(x, b, h / 2.));
    let d = derivative(m, add(x, c, h));
    State {
        q: std::array::from_fn(|i| x.q[i] + h / 6. * (a.q[i] + 2. * b.q[i] + 2. * c.q[i] + d.q[i])),
        p: std::array::from_fn(|i| x.p[i] + h / 6. * (a.p[i] + 2. * b.p[i] + 2. * c.p[i] + d.p[i])),
    }
}
fn reference(m: Quartic, mut x: State, b: Budget, sub: u32) -> Vec<State> {
    let mut r = vec![x];
    for _ in 0..b.horizon_ticks {
        for _ in 0..sub {
            x = rk4(m, x, TICK / sub as f64);
        }
        r.push(x);
    }
    r
}
#[derive(Debug)]
struct Metrics {
    terminal: f64,
    max_z: f64,
    max_e: f64,
    z_ratio: f64,
    e_ratio: f64,
}
fn audit(m: Quartic, x: State, b: Budget, r: &Run, refs: &[State]) -> Metrics {
    if r.accepted.is_empty() {
        // No measured sample. A zero here would reward exhaustion.
        return Metrics {
            terminal: f64::NAN,
            max_z: f64::NAN,
            max_e: f64::NAN,
            z_ratio: f64::NAN,
            e_ratio: f64::NAN,
        };
    }
    let (mut mz, mut me, mut zr, mut er) = (0_f64, 0_f64, 0_f64, 0_f64);
    for a in &r.accepted {
        let z = m.distance(a.state, refs[a.tick as usize]);
        let e = (m.energy(a.state) - m.energy(x)).abs();
        let f = a.tick as f64 / b.horizon_ticks as f64;
        mz = mz.max(z);
        me = me.max(e);
        zr = zr.max(z / (b.trajectory * f));
        er = er.max(e / (b.energy * f));
    }
    Metrics {
        terminal: if r.status == Status::Completed {
            m.distance(r.state, refs[b.horizon_ticks as usize])
        } else {
            f64::NAN
        },
        max_z: mz,
        max_e: me,
        z_ratio: zr,
        e_ratio: er,
    }
}
fn median(x: &mut [f64]) -> f64 {
    x.sort_by(f64::total_cmp);
    let n = x.len();
    if n.is_multiple_of(2) {
        (x[n / 2 - 1] + x[n / 2]) / 2.
    } else {
        x[n / 2]
    }
}
#[derive(Clone)]
struct Method<'a> {
    name: &'static str,
    menu: &'a [Pair],
    policy: Policy,
    options: Options,
}
impl<'a> Method<'a> {
    fn adaptive(
        name: &'static str,
        menu: &'a [Pair],
        screen: Screen,
        costs: &[(u32, u64)],
    ) -> Self {
        Self {
            name,
            menu,
            policy: Policy::Adaptive,
            options: Options {
                screen,
                costs: costs.to_vec(),
                ..Options::default()
            },
        }
    }
    fn fixed(name: &'static str, pair: Pair, certified: bool) -> Self {
        Self {
            name,
            menu: &[],
            policy: Policy::Fixed { pair, certified },
            options: Options::default(),
        }
    }
    fn execute(&self, m: Quartic, x: State, b: Budget) -> Run {
        run_with_options(m, x, b, self.menu, self.policy, &self.options)
            .expect("ART-MTS run failed")
    }
    fn pair(&self) -> (u64, u32) {
        match self.policy {
            Policy::Adaptive => (0, 0),
            Policy::Fixed { pair, .. } => (pair.ticks, pair.inner),
        }
    }
    fn timed(&self, m: Quartic, x: State, b: Budget, batch: usize) -> (Run, f64) {
        let start = Instant::now();
        for _ in 1..batch {
            black_box(self.execute(m, x, b));
        }
        let r = black_box(self.execute(m, x, b));
        (r, start.elapsed().as_secs_f64() * 1e3 / batch as f64)
    }
    fn batch(&self, m: Quartic, x: State, b: Budget) -> usize {
        let (_, ms) = self.timed(m, x, b, 1);
        (0.5 / ms).ceil().clamp(1., 512.) as usize
    }
}
const INNER: [u32; 5] = [1, 2, 4, 8, 16];
const X: State = State {
    q: [0.5, 0.25],
    p: [0., 0.],
};
const B: Budget = Budget {
    horizon_ticks: 2048,
    trajectory: 1. / 256.,
    energy: 0.25,
    max_steps: 4096,
    max_proposals: 200000,
};

fn calibration(w: &mut impl Write) -> Vec<(u32, u64)> {
    // Hold out both development problems from the evaluation sweep. Each
    // observation amortizes setup over 64 certified steps of identical size.
    let mut data: [Vec<f64>; 5] = std::array::from_fn(|_| Vec::new());
    writeln!(w, "frequency,rep,n,ns_per_trial").unwrap();
    for (f, lambda) in [(6., [0.125, 0.25]), (10., [0.25, 0.125])] {
        let m = Quartic::new([1., f], lambda, 0.25).unwrap();
        for rep in 0..12 {
            for k in 0..INNER.len() {
                let idx = (k + rep) % INNER.len();
                let n = INNER[idx];
                let dev = Method::fixed(
                    "calibration",
                    Pair {
                        ticks: 32,
                        inner: n,
                    },
                    true,
                );
                let (r, ms) = dev.timed(m, X, B, 4);
                assert_eq!(
                    (r.status, r.proposals, r.accepted.len()),
                    (Status::Completed, 64, 64)
                );
                if rep > 0 {
                    let cost = ms * 1e6 / 64.;
                    data[idx].push(cost);
                    writeln!(w, "{f},{rep},{n},{cost:.6}").unwrap();
                }
            }
        }
    }
    INNER
        .into_iter()
        .zip(data)
        .map(|(n, mut v)| (n, median(&mut v).round().max(1.) as u64))
        .collect()
}

const HEADER:&str="frequency,method,rep,h_ticks,n,status,reached_ticks,accepted,inner_steps,examined,proposals,screens,certificates,skipped,rejected,invalid_bounds,fast_calls,slow_calls,batch,ms,terminal_error,max_sample_error,max_energy_drift,max_trajectory_ratio,max_energy_ratio,propagation_factor";
struct Observation {
    run: Run,
    metrics: Metrics,
    ms: f64,
    batch: usize,
}
impl Observation {
    fn record(&self, w: &mut impl Write, f: f64, method: &Method<'_>, rep: usize) {
        let (h, n) = method.pair();
        let r = &self.run;
        let a = &self.metrics;
        let inner: u64 = r.accepted.iter().map(|v| u64::from(v.pair.inner)).sum();
        write!(
            w,
            "{f},{},{rep},{h},{n},{:?},{},{},{inner},",
            method.name,
            r.status,
            r.time_tick,
            r.accepted.len()
        )
        .unwrap();
        write!(
            w,
            "{},{},{},{},{},{},{},{},{},{},{:.9},",
            r.examined,
            r.proposals,
            r.screens,
            r.certificates,
            r.skipped,
            r.rejected,
            r.invalid_bounds,
            r.fast_calls,
            r.slow_calls,
            self.batch,
            self.ms
        )
        .unwrap();
        write!(
            w,
            "{:.12e},{:.12e},{:.12e},{:.12e},{:.12e},{:.17e}",
            a.terminal, a.max_z, a.max_e, a.z_ratio, a.e_ratio, r.mu_factor
        )
        .unwrap();
    }
    fn measure(m: Quartic, method: &Method<'_>, batch: usize, refs: &[State]) -> Self {
        let (r, ms) = method.timed(m, X, B, batch);
        let a = audit(m, X, B, &r, refs);
        assert!(r.accepted.is_empty() || (a.max_z.is_finite() && a.max_e.is_finite()));
        assert_eq!(r.examined, r.proposals + r.skipped);
        assert_eq!(r.proposals, r.accepted.len() + r.rejected);
        assert_eq!(r.invalid_bounds, 0);
        Self {
            run: r,
            metrics: a,
            ms,
            batch,
        }
    }
}
fn same_path(a: &Run, b: &Run) -> bool {
    a.status == b.status
        && a.time_tick == b.time_tick
        && a.accepted.len() == b.accepted.len()
        && a.accepted.iter().zip(&b.accepted).all(|(a, b)| {
            a.tick == b.tick
                && a.pair == b.pair
                && a.state == b.state
                && a.d.to_bits() == b.d.to_bits()
                && a.e.to_bits() == b.e.to_bits()
        })
}
fn main() {
    let mut args = std::env::args().skip(1);
    let reps: usize = args
        .next()
        .map_or(9, |s| s.parse().expect("integer repetitions"));
    assert!((3..=101).contains(&reps));
    let dir = args.next().unwrap_or_else(|| "art-mts-results".to_owned());
    std::fs::create_dir_all(&dir).unwrap();
    let file = |name: &str| {
        BufWriter::new(
            File::create_new(format!("{dir}/{name}")).expect("use a fresh output directory"),
        )
    };
    let mut calibration_log = file("calibration.csv");
    let costs = if let Some(path) = args.next() {
        let table: Vec<(u32, u64)> = serde_json::from_reader(File::open(path).unwrap()).unwrap();
        assert_eq!(table.len(), 5);
        writeln!(calibration_log, "frequency,rep,n,ns_per_trial").unwrap();
        table
    } else {
        calibration(&mut calibration_log)
    };
    calibration_log.flush().unwrap();
    assert!(
        args.next().is_none(),
        "usage: art_mts_bench [reps] [new-output-dir] [frozen-costs.json]"
    );
    let mut frozen = file("costs.json");
    serde_json::to_writer(&mut frozen, &costs).unwrap();
    writeln!(frozen).unwrap();
    frozen.flush().unwrap();
    println!("Frozen costs {costs:?}");
    let mut grid = file("grid.csv");
    let mut rows = file("runs.csv");
    let mut trace = file("trace.csv");
    let mut summary = file("summary.csv");
    let mut refsout = file("reference.csv");
    let mut profile = file("profiles.csv");
    writeln!(grid, "{HEADER}").unwrap();
    writeln!(rows, "{HEADER}").unwrap();
    writeln!(
        summary,
        "{},min_ms,max_ms",
        HEADER
            .replace(",rep,", ",repetitions,")
            .replace(",ms,", ",median_ms,")
    )
    .unwrap();
    writeln!(
        trace,
        "frequency,method,tick,h_ticks,n,q1,q2,p1,p2,D,E,fast_calls_total,slow_calls_total"
    )
    .unwrap();
    writeln!(
        profile,
        "frequency,method,rep,screen_ns,certificate_ns,trial_ns,transaction_ns,total_ns"
    )
    .unwrap();
    writeln!(refsout,"frequency,rk4_max_difference_16_vs_32,grid_scan_ms,interval_equals_exhaustive,estimate_equals_exhaustive").unwrap();
    let menu: Vec<_> = (4..=14)
        .flat_map(|k| {
            INNER.map(|inner| Pair {
                ticks: 1 << (14 - k),
                inner,
            })
        })
        .collect();
    let paper: Vec<_> = menu.iter().copied().filter(|p| p.ticks >= 16).collect();
    for f in [4., 16., 64.] {
        let m = Quartic::new([1., f], [0., 0.], 0.5).unwrap();
        let r1 = reference(m, X, B, 16);
        let rf = reference(m, X, B, 32);
        let diff = r1
            .iter()
            .zip(&rf)
            .map(|(&a, &b)| m.distance(a, b))
            .fold(0., f64::max);
        assert!(diff < 1e-9);
        let mut best: [Option<(Pair, f64)>; 4] = [None; 4];
        let start = Instant::now();
        for certified in [false, true] {
            for &p in &menu {
                if !m.stable(p.h(), p.inner) {
                    continue;
                }
                let method = Method::fixed(
                    if certified { "cert_grid" } else { "raw_grid" },
                    p,
                    certified,
                );
                let batch = method.batch(m, X, B);
                let mut ts = Vec::new();
                let mut eligible = true;
                for rep in 0..3 {
                    let o = Observation::measure(m, &method, batch, &rf);
                    eligible &= o.run.status == Status::Completed
                        && o.metrics.z_ratio <= 1.
                        && o.metrics.e_ratio <= 1.;
                    o.record(&mut grid, f, &method, rep);
                    writeln!(grid).unwrap();
                    ts.push(o.ms);
                }
                let med = median(&mut ts);
                let index = (certified as usize) * 2 + (p.inner != 1) as usize;
                if eligible && best[index].is_none_or(|(_, t)| med < t) {
                    best[index] = Some((p, med));
                }
            }
        }
        let scan = start.elapsed().as_secs_f64() * 1e3;
        let mut methods = vec![
            Method::adaptive("art_mts_interval", &paper, Screen::Interval, &costs),
            Method::adaptive("art_mts_estimate", &paper, Screen::Estimate, &costs),
            Method::adaptive("art_mts_exhaustive", &paper, Screen::Exhaustive, &costs),
            Method::adaptive("art_mts_proxy", &paper, Screen::Interval, &[]),
            Method::adaptive("art_mts_extended", &menu, Screen::Interval, &costs),
        ];
        for (i, name) in [
            "vv_raw_tuned",
            "mts_raw_tuned",
            "vv_cert_tuned",
            "mts_cert_tuned",
        ]
        .into_iter()
        .enumerate()
        {
            let (pair, _) = best[i].expect("no eligible baseline in grid");
            methods.push(Method::fixed(name, pair, i >= 2));
        }
        let p = Pair {
            ticks: 128,
            inner: 8,
        };
        methods.push(Method::fixed("mts_raw_transferred", p, false));
        methods.push(Method::fixed("mts_cert_transferred", p, true));
        let batches: Vec<_> = methods.iter().map(|method| method.batch(m, X, B)).collect();
        let mut observations: Vec<Vec<Observation>> =
            (0..methods.len()).map(|_| Vec::new()).collect();
        for rep in 0..reps {
            for j in 0..methods.len() {
                let i = (j + rep) % methods.len();
                let method = &methods[i];
                let o = Observation::measure(m, method, batches[i], &rf);
                o.record(&mut rows, f, method, rep);
                writeln!(rows).unwrap();
                let r = &o.run;
                if !method.name.ends_with("transferred") {
                    assert_eq!(r.status, Status::Completed);
                    assert!(o.metrics.z_ratio <= 1. && o.metrics.e_ratio <= 1.);
                }
                if rep == 0 {
                    for a in &r.accepted {
                        writeln!(
                            trace,
                            "{f},{},{},{},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{},{}",
                            method.name,
                            a.tick,
                            a.pair.ticks,
                            a.pair.inner,
                            a.state.q[0],
                            a.state.q[1],
                            a.state.p[0],
                            a.state.p[1],
                            a.d,
                            a.e,
                            r.fast_calls,
                            r.slow_calls
                        )
                        .unwrap();
                    }
                }
                observations[i].push(o);
            }
        }
        let exact = same_path(&observations[0][0].run, &observations[2][0].run);
        let estimated = same_path(&observations[1][0].run, &observations[2][0].run);
        assert!(exact, "order-preserving filter changed an endpoint");
        writeln!(refsout, "{f},{diff:.12e},{scan:.9},{exact},{estimated}").unwrap();
        for (i, method) in methods.iter().enumerate() {
            let obs = &mut observations[i];
            let mut times: Vec<_> = obs.iter().map(|o| o.ms).collect();
            let med = median(&mut times);
            assert!(obs.iter().all(|o| same_path(&o.run, &obs[0].run)));
            let o = &mut obs[0];
            o.ms = med;
            o.record(&mut summary, f, method, reps);
            writeln!(summary, ",{:.9},{:.9}", times[0], times[times.len() - 1]).unwrap();
            println!(
                "F={f:>2} {:>22} {:?} {:>5} steps {:>10.4} ms err={:.3e} energy={:.3e}",
                method.name,
                o.run.status,
                o.run.accepted.len(),
                med,
                o.metrics.terminal,
                o.metrics.max_e
            );
            // Separate instrumented integrations. Never mix them with primary times.
            let mut diagnostic = method.clone();
            diagnostic.options.profile = true;
            for rep in 0..3 {
                let (r, ms) = diagnostic.timed(m, X, B, 1);
                assert!(same_path(&r, &o.run));
                let t = r.phases;
                writeln!(
                    profile,
                    "{f},{},{rep},{},{},{},{},{:.0}",
                    method.name,
                    t.screen_ns,
                    t.certificate_ns,
                    t.trial_ns,
                    t.transaction_ns,
                    ms * 1e6
                )
                .unwrap();
            }
        }
        for w in [
            &mut rows,
            &mut grid,
            &mut trace,
            &mut summary,
            &mut profile,
            &mut refsout,
        ] {
            w.flush().unwrap();
        }
    }
}
