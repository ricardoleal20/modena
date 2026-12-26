//! Experimental ART-MTS for the paper's two coupled quartic oscillators.
//! Not a general-purpose MD integrator; no thermostat, barostat, constraints,
//! MPI, external provider, or arbitrary force-model certification.
mod certificate;
mod filters;
mod interval;
mod screen;
mod search;
pub use search::{run, run_with_options, Options, Phases, Screen};

use crate::{
    Energies, ForceModel, Integrator, ModenaError, NeighborList, Result, SimBox, System,
    VelocityVerlet, Virial,
};
use interval::c;

const CENTER: f64 = 32.;
const BOX_EDGE: f64 = 64.;
pub const TICK: f64 = 1. / 16384.; // exact dyadic grid, including end time
const MAX_TICKS: u64 = 1 << 40;
const MAX_INNER: u32 = 1024;

fn config(message: &str) -> ModenaError {
    ModenaError::Config(message.into())
}
fn physics(message: &str) -> ModenaError {
    ModenaError::Physics(message.into())
}

/// Transaction over the engine-owned mutable state. Force models must be
/// deterministic and replay-safe (no physical state in &self, external I/O,
/// random draws, or mutable sessions). A closure may intentionally count work
/// outside the transaction, but must not advance any externally visible clock.
/// A restoration error is fatal: discard the integrator, never retry it.
/// Panics/unwinding and model-owned physical state are outside this contract.
pub fn transactional_trial<T>(
    integrator: &mut dyn Integrator,
    system: &mut System,
    neighbors: &mut NeighborList,
    trial: impl FnOnce(&mut dyn Integrator, &mut System, &mut NeighborList) -> Result<Option<T>>,
) -> Result<Option<T>> {
    let saved_integrator = integrator.checkpoint_state()?;
    let saved_system = system.clone();
    let saved_neighbors = neighbors.clone();
    let outcome = trial(integrator, system, neighbors);
    if matches!(&outcome, Ok(Some(_))) {
        return outcome;
    }
    *system = saved_system;
    *neighbors = saved_neighbors;
    if let Err(restore) = integrator.restore_state(&saved_integrator) {
        return Err(physics(&format!(
            "ART-MTS rollback failed ({restore}); discard integrator; original outcome: {}",
            match &outcome {
                Err(e) => e.to_string(),
                _ => "rejected trial".into(),
            }
        )));
    }
    outcome
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    pub q: [f64; 2],
    pub p: [f64; 2],
}
impl State {
    pub fn system(self) -> Result<System> {
        let mut s = System::new(SimBox::cubic(BOX_EDGE));
        s.resize(1);
        s.positions
            .copy_from_slice(&[CENTER + self.q[0], CENTER + self.q[1], CENTER]);
        s.velocities.copy_from_slice(&[self.p[0], self.p[1], 0.]);
        Self::read(&s)?;
        Ok(s)
    }
    pub fn read(s: &System) -> Result<Self> {
        // Sterbenz: subtraction of CENTER is exact in this domain, and
        // wrapping cannot alter these stored coordinates.
        if s.n() != 1
            || s.masses != [1.]
            || s.positions.len() != 3
            || s.velocities.len() != 3
            || s.forces.len() != 3
            || s.box_size != SimBox::cubic(BOX_EDGE)
            || s.constraint_count() != 0
            || s.conserved_com_dof() != 0
            || s.positions[2] != CENTER
            || s.velocities[2] != 0.
            || s.positions[..2].iter().any(|x| !(16. ..=48.).contains(x))
            || s.velocities.iter().any(|x| !x.is_finite())
        {
            return Err(physics("quartic prototype requires one unit-mass particle, two centered coordinates in [16,48], no constraints/COM removal"));
        }
        Ok(Self {
            q: [s.positions[0] - CENTER, s.positions[1] - CENTER],
            p: [s.velocities[0], s.velocities[1]],
        })
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Quartic {
    omega: [f64; 2],
    lambda: [f64; 2],
    gamma: f64,
}
impl Quartic {
    pub fn new(omega: [f64; 2], lambda: [f64; 2], gamma: f64) -> Result<Self> {
        if omega.iter().any(|x| !x.is_finite() || *x <= 0.)
            || lambda
                .iter()
                .chain(std::iter::once(&gamma))
                .any(|x| !x.is_finite() || *x < 0.)
        {
            return Err(config("invalid quartic coefficients"));
        }
        Ok(Self {
            omega,
            lambda,
            gamma,
        })
    }
    pub fn omega(self) -> [f64; 2] {
        self.omega
    }
    pub fn acceleration(self, q: [f64; 2]) -> [f64; 2] {
        std::array::from_fn(|i| {
            -self.omega[i] * self.omega[i] * q[i]
                - self.lambda[i] * q[i] * q[i] * q[i]
                - self.gamma * q[i] * q[1 - i] * q[1 - i]
        })
    }
    pub fn energy(self, x: State) -> f64 {
        let mut e = 0.5 * self.gamma * x.q[0] * x.q[0] * x.q[1] * x.q[1];
        for i in 0..2 {
            e += 0.5 * (x.p[i] * x.p[i] + (self.omega[i] * x.q[i]).powi(2))
                + 0.25 * self.lambda[i] * x.q[i].powi(4);
        }
        e
    }
    pub fn distance(self, a: State, b: State) -> f64 {
        (0..2)
            .map(|i| (self.omega[i] * (a.q[i] - b.q[i])).powi(2) + (a.p[i] - b.p[i]).powi(2))
            .sum::<f64>()
            .sqrt()
    }
    pub fn stable(self, h: f64, n: u32) -> bool {
        n.is_power_of_two()
            && n <= MAX_INNER
            && h > 0.
            && h.is_finite()
            && self.omega.iter().all(|&w| {
                let x = c(w) * c(h) / c(n as f64);
                x.valid() && x.hi < 2.
            })
    }
}
#[derive(Clone, Copy)]
enum Part {
    Fast,
    Slow,
    Full,
}
struct Model(Quartic, Part);
impl ForceModel for Model {
    fn uses_provider_neighbors(&self) -> bool {
        true
    }
    fn compute(&self, s: &mut System, w: &mut Virial, _: &mut NeighborList) -> Result<f64> {
        let x = State::read(s)?;
        let (m, q) = (self.0, x.q);
        let mut pe = 0.;
        for i in 0..2 {
            let mut f = 0.;
            if !matches!(self.1, Part::Slow) {
                f -= m.omega[i] * m.omega[i] * q[i];
                pe += 0.5 * (m.omega[i] * q[i]).powi(2);
            }
            if !matches!(self.1, Part::Fast) {
                f -= m.lambda[i] * q[i].powi(3) + m.gamma * q[i] * q[1 - i].powi(2);
                pe += 0.25 * m.lambda[i] * q[i].powi(4);
            }
            s.forces[i] += f;
            w.w += q[i] * f;
        }
        if !matches!(self.1, Part::Fast) {
            pe += 0.5 * m.gamma * q[0].powi(2) * q[1].powi(2);
        }
        if !pe.is_finite() || !w.w.is_finite() || s.forces.iter().any(|v| !v.is_finite()) {
            return Err(physics("nonfinite quartic force or energy"));
        }
        Ok(pe)
    }
}
fn evaluate(model: &Model, s: &mut System, n: &mut NeighborList) -> Result<(f64, Virial)> {
    s.forces.fill(0.);
    let mut w = Virial::default();
    let e = model.compute(s, &mut w, n)?;
    Ok((e, w))
}
// Mirror MODENA's unconstrained, unit-mass half-kick and drift before
// it wraps the coordinates. Otherwise a large step could silently alias.
fn checked_vv(
    vv: &mut dyn Integrator,
    s: &mut System,
    model: &Model,
    nl: &mut NeighborList,
    dt: f64,
) -> Result<Energies> {
    for i in 0..2 {
        let v = s.velocities[i] + s.forces[i] * (0.5 * dt);
        let pos = s.positions[i] + v * dt;
        if !(16. ..=48.).contains(&pos) {
            return Err(physics(
                "quartic drift outside centered domain before wrapping",
            ));
        }
    }
    let e = vv.step(s, model, nl, dt)?;
    if !e.total.is_finite() || !e.virial.is_finite() {
        return Err(physics("nonfinite Verlet observables"));
    }
    Ok(e)
}
/// One impulse/r-RESPA map. Cache at both external endpoints is full F.
/// For n=1 use MODENA's native VV (algebraically the same exact map).
fn impulse(
    vv: &mut dyn Integrator,
    m: Quartic,
    s: &mut System,
    nl: &mut NeighborList,
    h: f64,
    n: u32,
) -> Result<Energies> {
    if !m.stable(h, n) {
        return Err(config("unstable or invalid (h,n)"));
    }
    if n == 1 {
        return checked_vv(vv, s, &Model(m, Part::Full), nl, h);
    }
    let slow = Model(m, Part::Slow);
    let fast = Model(m, Part::Fast);
    evaluate(&slow, s, nl)?;
    for i in 0..2 {
        s.velocities[i] += 0.5 * h * s.forces[i];
    }
    evaluate(&fast, s, nl)?;
    let mut e = Energies::default();
    for _ in 0..n {
        e = checked_vv(vv, s, &fast, nl, h / n as f64)?;
    }
    let fast_f = [s.forces[0], s.forces[1], s.forces[2]];
    let (slow_e, slow_w) = evaluate(&slow, s, nl)?;
    for i in 0..2 {
        s.velocities[i] += 0.5 * h * s.forces[i];
    }
    for (dst, f) in s.forces.iter_mut().zip(fast_f) {
        *dst += f;
    }
    let w = Virial {
        w: e.virial + slow_w.w,
    };
    State::read(s)?;
    let result = Energies::from(s, e.potential + slow_e, &w);
    if !result.total.is_finite() || !w.w.is_finite() || !s.forces.iter().all(|f| f.is_finite()) {
        return Err(physics("nonfinite impulse observables"));
    }
    Ok(result)
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Pair {
    pub ticks: u64,
    pub inner: u32,
}
impl Pair {
    pub fn h(self) -> f64 {
        self.ticks as f64 * TICK
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Budget {
    pub horizon_ticks: u64,
    pub trajectory: f64,
    pub energy: f64,
    pub max_steps: usize,
    pub max_proposals: usize,
}
impl Budget {
    fn validate(self) -> Result<()> {
        if self.horizon_ticks == 0
            || self.horizon_ticks > MAX_TICKS
            || !self.trajectory.is_finite()
            || self.trajectory <= 0.
            || !self.energy.is_finite()
            || self.energy <= 0.
            || self.max_steps == 0
            || self.max_proposals == 0
        {
            return Err(config("invalid ART-MTS budget/limits"));
        }
        Ok(())
    }
}
#[derive(Clone, Copy, Debug)]
pub enum Policy {
    Adaptive,
    Fixed { pair: Pair, certified: bool },
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Status {
    Completed,
    Exhausted,
    Limit,
}
#[derive(Clone, Copy, Debug)]
pub struct Accepted {
    pub tick: u64,
    pub pair: Pair,
    pub state: State,
    /// NaN for deliberately uncertified baselines.
    pub d: f64,
    pub e: f64,
}
#[derive(Debug)]
pub struct Run {
    pub status: Status,
    pub accepted: Vec<Accepted>,
    /// Actual trajectories evaluated, including rejected trials.
    pub proposals: usize,
    /// Distinct visited candidates, including those screened before stepping.
    pub examined: usize,
    pub certificates: usize,
    pub invalid_bounds: usize,
    /// Trials of a previously accepted menu choice (including pre-map exclusions).
    pub reuse_attempts: usize,
    /// Previous choices accepted again after a fresh full check.
    pub reuse_hits: usize,
    /// Distinct menu durations proved infeasible over the entire run.
    pub global_durations: usize,
    pub pretrial_checks: usize,
    pub pretrial_reject: usize,
    pub phases: Phases,
    pub screens: usize,
    pub skipped: usize,
    pub rejected: usize,
    pub fast_calls: u64,
    pub slow_calls: u64,
    pub time_tick: u64,
    pub state: State,
    pub mu_factor: f64,
}
#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{json, Value};

    struct Mutating {
        count: u64,
        restore_fails: bool,
    }
    impl Integrator for Mutating {
        fn checkpoint_state(&self) -> Result<Value> {
            Ok(json!(self.count))
        }
        fn restore_state(&mut self, v: &Value) -> Result<()> {
            if self.restore_fails {
                return Err(physics("injected restore failure"));
            }
            self.count = v.as_u64().unwrap();
            Ok(())
        }
        fn step(
            &mut self,
            s: &mut System,
            _: &dyn ForceModel,
            n: &mut NeighborList,
            _: f64,
        ) -> Result<Energies> {
            self.count += 1;
            s.positions[0] += 1.;
            s.velocities[0] += 2.;
            s.forces[0] = 99.;
            s.species[0] = 7;
            s.charges[0] = 2.;
            s.elements[0] = "Z".into();
            s.box_size = SimBox::cubic(80.);
            n.force_rebuild(s);
            Err(physics("injected partial step failure"))
        }
    }
    fn setup() -> (Quartic, System, NeighborList) {
        let m = Quartic::new([1., 4.], [0., 0.], 0.5).unwrap();
        let mut s = State {
            q: [0.5, 0.25],
            p: [0., 0.],
        }
        .system()
        .unwrap();
        let mut nl = NeighborList::with_skin(1., 0.2);
        nl.force_rebuild(&s);
        evaluate(&Model(m, Part::Full), &mut s, &mut nl).unwrap();
        (m, s, nl)
    }
    fn equal(a: &System, b: &System) {
        assert_eq!(a.positions, b.positions);
        assert_eq!(a.velocities, b.velocities);
        assert_eq!(a.forces, b.forces);
        assert_eq!(a.masses, b.masses);
        assert_eq!(a.species, b.species);
        assert_eq!(a.charges, b.charges);
        assert_eq!(a.atomic_numbers, b.atomic_numbers);
        assert_eq!(a.elements, b.elements);
        assert_eq!(a.box_size, b.box_size);
        assert_eq!(a.constraint_count(), b.constraint_count());
        assert_eq!(a.conserved_com_dof(), b.conserved_com_dof());
    }
    #[test]
    fn partial_error_restores_system_neighbors_and_integrator() {
        let (m, mut s, mut nl) = setup();
        let original = s.clone();
        let old = nl.rebuild_count();
        let mut v = Mutating {
            count: 7,
            restore_fails: false,
        };
        let r = transactional_trial(&mut v, &mut s, &mut nl, |v, s, n| {
            v.step(s, &Model(m, Part::Full), n, 0.125).map(Some)
        });
        assert!(r.unwrap_err().to_string().contains("partial step"));
        equal(&s, &original);
        assert_eq!(nl.rebuild_count(), old);
        assert_eq!(v.count, 7);
        // The restored skin references also make a build of the unchanged state a no-op.
        nl.build(&s);
        assert_eq!(nl.rebuild_count(), old);
    }
    struct FaultForce {
        fail: bool,
    }
    impl ForceModel for FaultForce {
        fn compute(&self, s: &mut System, w: &mut Virial, n: &mut NeighborList) -> Result<f64> {
            n.force_rebuild(s);
            s.forces[0] += 0.5;
            w.w += 0.25;
            if self.fail {
                Err(physics("force failure after mutation"))
            } else {
                Ok(0.0)
            }
        }
    }

    #[test]
    fn native_vv_and_langevin_force_failure_roll_back_rng_and_cache() {
        use crate::LangevinBAOAB;
        for stochastic in [false, true] {
            let (_, mut s, mut nl) = setup();
            let initial = s.clone();
            let mut clean = s.clone();
            let mut cn = nl.clone();
            let old = nl.rebuild_count();
            let make = || -> Box<dyn Integrator> {
                if stochastic {
                    Box::new(LangevinBAOAB::new(0.5, 1.0, 123))
                } else {
                    Box::new(VelocityVerlet::new())
                }
            };
            let mut v = make();
            let mut cv = make();
            let checkpoint = v.checkpoint_state().unwrap();
            let r = transactional_trial(&mut *v, &mut s, &mut nl, |v, s, n| {
                v.step(s, &FaultForce { fail: true }, n, 1. / 16.).map(Some)
            });
            assert!(r
                .unwrap_err()
                .to_string()
                .contains("force failure after mutation"));
            equal(&s, &initial);
            assert_eq!(nl.rebuild_count(), old);
            assert_eq!(v.checkpoint_state().unwrap(), checkpoint);
            transactional_trial(&mut *v, &mut s, &mut nl, |v, s, n| {
                v.step(s, &FaultForce { fail: false }, n, 1. / 32.)
                    .map(Some)
            })
            .unwrap()
            .unwrap();
            cv.step(&mut clean, &FaultForce { fail: false }, &mut cn, 1. / 32.)
                .unwrap();
            equal(&s, &clean);
            assert_eq!(nl.rebuild_count(), cn.rebuild_count());
            assert_eq!(
                v.checkpoint_state().unwrap(),
                cv.checkpoint_state().unwrap()
            );
        }
    }

    #[test]
    fn rejected_success_then_retry_matches_clean_step_exactly() {
        let (m, mut s, mut nl) = setup();
        let mut ref_s = s.clone();
        let mut ref_n = nl.clone();
        let mut vv = VelocityVerlet::new();
        let r: Option<Energies> = transactional_trial(&mut vv, &mut s, &mut nl, |v, s, n| {
            impulse(v, m, s, n, 1. / 16., 4)?;
            n.force_rebuild(s);
            Ok(None)
        })
        .unwrap();
        assert!(r.is_none());
        equal(&s, &ref_s);
        assert_eq!(nl.rebuild_count(), ref_n.rebuild_count());
        transactional_trial(&mut vv, &mut s, &mut nl, |v, s, n| {
            impulse(v, m, s, n, 1. / 128., 4).map(Some)
        })
        .unwrap()
        .unwrap();
        impulse(
            &mut VelocityVerlet::new(),
            m,
            &mut ref_s,
            &mut ref_n,
            1. / 128.,
            4,
        )
        .unwrap();
        equal(&s, &ref_s);
        let mut full = s.clone();
        evaluate(&Model(m, Part::Full), &mut full, &mut nl).unwrap();
        for (a, b) in s.forces.iter().zip(full.forces) {
            assert!((a - b).abs() < 1e-13);
        }
    }
    #[test]
    fn restore_failure_is_fatal_even_if_system_restored() {
        let (m, mut s, mut nl) = setup();
        let initial = s.clone();
        let mut v = Mutating {
            count: 0,
            restore_fails: true,
        };
        let error = transactional_trial(&mut v, &mut s, &mut nl, |v, s, n| {
            v.step(s, &Model(m, Part::Full), n, 0.1).map(Some)
        })
        .unwrap_err();
        assert!(error.to_string().contains("discard integrator"));
        equal(&s, &initial);
    }
    #[test]
    fn n_one_is_native_velocity_verlet() {
        let (m, mut s, mut nl) = setup();
        let mut r = s.clone();
        let mut rn = nl.clone();
        impulse(&mut VelocityVerlet::new(), m, &mut s, &mut nl, 1. / 16., 1).unwrap();
        VelocityVerlet::new()
            .step(&mut r, &Model(m, Part::Full), &mut rn, 1. / 16.)
            .unwrap();
        equal(&s, &r);
    }
    #[test]
    fn harmonic_certificate_contains_analytic_endpoint() {
        let m = Quartic::new([1., 16.], [0., 0.], 0.).unwrap();
        let x = State {
            q: [0.5, 0.25],
            p: [0.125, -0.25],
        };
        let mut s = x.system().unwrap();
        let mut nl = NeighborList::new(1.);
        evaluate(&Model(m, Part::Full), &mut s, &mut nl).unwrap();
        for n in [1, 2, 8, 16] {
            let h = 1. / 32.;
            let mut y = s.clone();
            impulse(&mut VelocityVerlet::new(), m, &mut y, &mut nl, h, n).unwrap();
            let actual = State::read(&y).unwrap();
            let mut exact = x;
            for i in 0..2 {
                let w = m.omega[i];
                let (si, co) = (w * h).sin_cos();
                exact.q[i] = co * x.q[i] + si * x.p[i] / w;
                exact.p[i] = -w * si * x.q[i] + co * x.p[i];
            }
            let (d, e) = certificate::local(m, x, h, n).finish(m, actual);
            assert!(d.valid() && e.valid());
            assert!(m.distance(actual, exact) <= d.hi + 1e-14);
            assert!((m.energy(actual) - m.energy(x)).abs() <= e.hi + 1e-14);
        }
    }
    fn budget() -> Budget {
        Budget {
            horizon_ticks: 2048,
            trajectory: 1. / 256.,
            energy: 0.25,
            max_steps: 4096,
            max_proposals: 100000,
        }
    }
    fn menu() -> Vec<Pair> {
        (4..=14)
            .flat_map(|k| {
                [1, 2, 4, 8, 16].map(|inner| Pair {
                    ticks: 1 << (14 - k),
                    inner,
                })
            })
            .collect()
    }
    #[test]
    fn adaptive_completes_and_honors_local_budgets_and_exact_clock() {
        for f in [4., 16., 64.] {
            let m = Quartic::new([1., f], [0., 0.], 0.5).unwrap();
            let x = State {
                q: [0.5, 0.25],
                p: [0., 0.],
            };
            let b = budget();
            let r = run(m, x, b, &menu(), Policy::Adaptive).unwrap();
            assert_eq!(r.status, Status::Completed, "F={f}, tick={}", r.time_tick);
            let mut now = 0;
            for a in &r.accepted {
                now += a.pair.ticks;
                assert_eq!(a.tick, now);
                assert!(
                    a.d <= b.trajectory * a.pair.h()
                        / (b.horizon_ticks as f64 * TICK * r.mu_factor)
                );
                assert!(a.e <= b.energy * a.pair.h() / (b.horizon_ticks as f64 * TICK));
                assert!(
                    (m.energy(a.state) - m.energy(x)).abs()
                        <= b.energy * a.tick as f64 / b.horizon_ticks as f64 + 1e-12
                );
            }
            assert_eq!(now, b.horizon_ticks);
            assert_eq!(r.proposals, r.accepted.len() + r.rejected);
            assert_eq!(r.examined, r.proposals + r.skipped);
        }
    }
    #[test]
    fn binding_energy_budget_retries_quartic_without_contamination() {
        let m = Quartic::new([1., 4.], [0.25, 0.125], 0.5).unwrap();
        let x = State {
            q: [0.5, 0.25],
            p: [0., 0.],
        };
        let mut b = budget();
        b.energy = 1e-4;
        let r = run(m, x, b, &menu(), Policy::Adaptive).unwrap();
        assert_eq!(r.status, Status::Completed);
        assert!(
            r.rejected > 0,
            "energy test should reject at least one computed candidate"
        );
        let mut clean = x.system().unwrap();
        let mut nl = NeighborList::new(1.);
        let mut vv = VelocityVerlet::new();
        evaluate(&Model(m, Part::Full), &mut clean, &mut nl).unwrap();
        for a in &r.accepted {
            impulse(&mut vv, m, &mut clean, &mut nl, a.pair.h(), a.pair.inner).unwrap();
            assert_eq!(State::read(&clean).unwrap(), a.state);
            assert!(a.e <= b.energy * a.pair.h() / (b.horizon_ticks as f64 * TICK));
        }
        assert!((m.energy(r.state) - m.energy(x)).abs() <= b.energy);
    }

    #[test]
    fn exhaustion_keeps_previous_state_and_clock() {
        let m = Quartic::new([1., 64.], [0., 0.], 0.5).unwrap();
        let x = State {
            q: [0.5, 0.25],
            p: [0., 0.],
        };
        let pair = Pair {
            ticks: 1024,
            inner: 1,
        };
        let r = run(m, x, budget(), &[pair], Policy::Adaptive).unwrap();
        assert_eq!(r.status, Status::Exhausted);
        assert_eq!(r.state, x);
        assert_eq!(r.time_tick, 0);
        assert!(r.accepted.is_empty());
    }
    #[test]
    fn exact_terminal_remainder_and_limit() {
        let m = Quartic::new([1., 4.], [0., 0.], 0.5).unwrap();
        let x = State {
            q: [0.5, 0.25],
            p: [0., 0.],
        };
        let mut b = budget();
        b.horizon_ticks = 17;
        let p = Pair { ticks: 8, inner: 2 };
        let r = run(
            m,
            x,
            b,
            &[p],
            Policy::Fixed {
                pair: p,
                certified: false,
            },
        )
        .unwrap();
        assert_eq!(r.status, Status::Completed);
        assert_eq!(r.accepted.last().unwrap().pair.ticks, 1);
        b.max_steps = 1;
        let r = run(
            m,
            x,
            b,
            &[p],
            Policy::Fixed {
                pair: p,
                certified: false,
            },
        )
        .unwrap();
        assert_eq!(r.status, Status::Limit);
        assert_eq!(r.time_tick, 8);
    }

    fn start() -> State {
        State {
            q: [0.5, 0.25],
            p: [0.; 2],
        }
    }
    #[test]
    fn screening_and_full_search_agree_on_each_accepted_endpoint() {
        let choices: Vec<_> = menu().into_iter().filter(|p| p.ticks >= 16).collect();
        for f in [4., 16., 64.] {
            let m = Quartic::new([1., f], [0.; 2], 0.5).unwrap();
            let run_screen = |screen| {
                run_with_options(
                    m,
                    start(),
                    budget(),
                    &choices,
                    Policy::Adaptive,
                    &Options {
                        screen,
                        costs: vec![(1, 100), (2, 110), (4, 120), (8, 130), (16, 140)],
                        ..Options::default()
                    },
                )
                .unwrap()
            };
            let all = run_screen(Screen::Exhaustive);
            let filtered = run_screen(Screen::Interval);
            let fast = run_screen(Screen::Estimate);
            assert_eq!(all.status, Status::Completed);
            for r in [filtered, fast] {
                assert_eq!(r.status, Status::Completed);
                assert_eq!(r.invalid_bounds, 0);
                assert_eq!(r.accepted.len(), all.accepted.len());
                for (a, b) in r.accepted.iter().zip(&all.accepted) {
                    assert_eq!(
                        (a.tick, a.pair, a.state, a.d, a.e),
                        (b.tick, b.pair, b.state, b.d, b.e)
                    );
                }
                if f == 64. {
                    assert_eq!(r.accepted.len(), 128);
                    assert_eq!(r.accepted.iter().map(|a| a.pair.inner).sum::<u32>(), 1376);
                    assert!(r.certificates < all.certificates / 4);
                }
            }
        }
    }
    fn reuse_options() -> Options {
        Options {
            reuse: true,
            global_screen: true,
            pretrial_energy: true,
            ..Options::default()
        }
    }

    #[test]
    fn warm_hint_recomputes_bounds_and_recovers_lower_cost_without_drift() {
        let m = Quartic::new([1., 64.], [0.; 2], 0.5).unwrap();
        let choices: Vec<_> = menu().into_iter().filter(|p| p.ticks >= 16).collect();
        let r = run_with_options(
            m,
            start(),
            budget(),
            &choices,
            Policy::Adaptive,
            &reuse_options(),
        )
        .unwrap();
        assert_eq!(r.status, Status::Completed);
        assert_eq!(r.time_tick, budget().horizon_ticks);
        assert!(r.reuse_hits > 0 && r.reuse_attempts > r.reuse_hits);
        assert!(r
            .accepted
            .windows(2)
            .any(|a| a[0].pair.inner > a[1].pair.inner));
        let mut source = start();
        for s in &r.accepted {
            let local = certificate::local(m, source, s.pair.h(), s.pair.inner);
            let (d, e) = local.finish(m, s.state);
            assert_eq!((s.d, s.e), (d.hi, e.hi));
            let share = s.pair.ticks as f64 / budget().horizon_ticks as f64;
            assert!(s.d <= budget().trajectory * share / r.mu_factor);
            assert!(s.e <= budget().energy * share);
            source = s.state;
        }
        // A second run with less work available must return the accepted
        // prefix. No hint, failed trial or stale cache crosses run boundaries.
        let mut b = budget();
        b.max_proposals = 17;
        let limited =
            run_with_options(m, start(), b, &choices, Policy::Adaptive, &reuse_options()).unwrap();
        assert_eq!(limited.status, Status::Limit);
        assert_eq!(limited.proposals, 17);
        assert_eq!(limited.state, r.accepted[16].state);
        assert_eq!(limited.time_tick, r.accepted[16].tick);
    }

    #[test]
    fn warm_hint_never_overshoots_or_duplicates_a_rejected_pair() {
        let m = Quartic::new([1., 1.], [0.; 2], 0.).unwrap();
        let mut b = budget();
        b.horizon_ticks = 17;
        let pair = Pair { ticks: 8, inner: 2 };
        let r =
            run_with_options(m, start(), b, &[pair], Policy::Adaptive, &reuse_options()).unwrap();
        assert_eq!(r.status, Status::Completed);
        assert_eq!(
            r.accepted.iter().map(|a| a.tick).collect::<Vec<_>>(),
            [8, 16, 17]
        );
        assert_eq!((r.reuse_hits, r.reuse_attempts), (1, 1));
        assert_eq!(r.examined, 3);
        // Deliberate exhaustion. A failing hint must not also be tried when
        // falling back to the ordinary menu or terminal remainder.
        let m = Quartic::new([1., 64.], [0.; 2], 0.5).unwrap();
        let r = run_with_options(
            m,
            start(),
            budget(),
            &[Pair {
                ticks: 16,
                inner: 8,
            }],
            Policy::Adaptive,
            &reuse_options(),
        )
        .unwrap();
        assert_eq!(r.status, Status::Exhausted);
        assert_eq!(r.accepted.len(), 17);
        assert_eq!(r.examined, r.accepted.len() + 1);
        assert_eq!(r.reuse_attempts, r.reuse_hits + 1);
        assert_eq!(r.time_tick, 17 * 16);
        assert_eq!(r.state, r.accepted.last().unwrap().state);
    }

    #[test]
    fn fixed_and_exhaustive_reject_adaptive_shortcuts() {
        let m = Quartic::new([1., 4.], [0.; 2], 0.5).unwrap();
        let pair = Pair { ticks: 8, inner: 2 };
        let mut o = reuse_options();
        for certified in [false, true] {
            assert!(run_with_options(
                m,
                start(),
                budget(),
                &[],
                Policy::Fixed { pair, certified },
                &o
            )
            .is_err());
        }
        o.screen = Screen::Exhaustive;
        assert!(run_with_options(m, start(), budget(), &[pair], Policy::Adaptive, &o).is_err());
    }

    #[test]
    fn force_embedding_error_is_charged_to_first_step() {
        let x = State {
            q: [1e-16, 0.],
            p: [0.; 2],
        };
        assert_ne!(State::read(&x.system().unwrap()).unwrap(), x);
        let m = Quartic::new([1., 4.], [0.; 2], 0.).unwrap();
        let mut b = budget();
        b.trajectory = 1e-18;
        let pair = Pair {
            ticks: 1024,
            inner: 1,
        };
        let r = run(m, x, b, &[pair], Policy::Adaptive).unwrap();
        assert_eq!(r.status, Status::Exhausted);
        assert_eq!(r.state, x);
        assert_eq!(r.time_tick, 0);
        assert!(r.rejected > 0);
    }
    #[test]
    fn drift_cannot_wrap_back_to_center() {
        let m = Quartic::new([1., 4.], [0.; 2], 0.).unwrap();
        let x = State {
            q: [0.; 2],
            p: [1024., 0.],
        };
        let pair = Pair {
            ticks: 1024,
            inner: 1,
        };
        let err = run(
            m,
            x,
            budget(),
            &[pair],
            Policy::Fixed {
                pair,
                certified: false,
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("before wrapping"));
    }
    #[test]
    fn costs_are_complete_and_compared_without_overflow() {
        let m = Quartic::new([1., 4.], [0.; 2], 0.5).unwrap();
        let menu = [
            Pair {
                ticks: 1024,
                inner: 1,
            },
            Pair {
                ticks: 1024,
                inner: 2,
            },
        ];
        for costs in [vec![(1, 5)], vec![(1, 5), (2, 0)], vec![(2, 5), (2, 6)]] {
            assert!(run_with_options(
                m,
                start(),
                budget(),
                &menu,
                Policy::Adaptive,
                &Options {
                    costs,
                    ..Options::default()
                }
            )
            .is_err());
        }
        let opts = Options {
            costs: vec![(2, u64::MAX - 1), (1, u64::MAX)],
            ..Options::default()
        };
        let r = run_with_options(m, start(), budget(), &menu, Policy::Adaptive, &opts).unwrap();
        assert_eq!(r.accepted[0].pair.inner, 2);
    }
    #[test]
    fn estimated_rejections_are_revisited_before_exhaustion() {
        let m = Quartic::new([1., 64.], [0.; 2], 0.5).unwrap();
        let menu = [Pair {
            ticks: 128,
            inner: 8,
        }];
        let r = run_with_options(
            m,
            start(),
            budget(),
            &menu,
            Policy::Adaptive,
            &Options {
                screen: Screen::Estimate,
                ..Options::default()
            },
        )
        .unwrap();
        assert_eq!(r.status, Status::Exhausted);
        assert_eq!(r.screens, 1);
        // The original pair must reach the interval engine even though its
        // predicted defect was too large. A terminal candidate may follow.
        assert!(r.certificates >= 1);
        assert_eq!(r.examined, r.skipped + r.proposals);
    }
    #[test]
    fn screened_candidates_do_not_spend_the_trial_limit() {
        let m = Quartic::new([1., 16.], [0.; 2], 0.5).unwrap();
        let mut b = budget();
        b.max_proposals = 1;
        let r = run(m, start(), b, &menu(), Policy::Adaptive).unwrap();
        assert_eq!(r.status, Status::Limit);
        assert_eq!(r.proposals, 1);
        assert!(r.examined > r.proposals);
        assert_eq!(r.state, r.accepted[0].state);
        assert_eq!(r.time_tick, r.accepted[0].tick);
    }
    #[test]
    fn interval_and_exhaustive_agree_for_mixed_quartics() {
        let choices: Vec<_> = menu().into_iter().filter(|p| p.ticks <= 128).collect();
        let b = Budget {
            horizon_ticks: 273,
            trajectory: 2e-5,
            energy: 2e-5,
            ..budget()
        };
        for i in 1..=9 {
            let m = Quartic::new([1., i as f64 + 2.], [0.125, i as f64 / 32.], 0.5).unwrap();
            let x = State {
                q: [0.3, -0.18],
                p: [-0.25, i as f64 / 16.],
            };
            let ordered = |screen| {
                run_with_options(
                    m,
                    x,
                    b,
                    &choices,
                    Policy::Adaptive,
                    &Options {
                        screen,
                        ..Options::default()
                    },
                )
                .unwrap()
            };
            let r = ordered(Screen::Interval);
            let full = ordered(Screen::Exhaustive);
            assert_eq!(r.status, Status::Completed);
            assert_eq!(r.accepted.len(), full.accepted.len());
            for (a, b) in r.accepted.iter().zip(&full.accepted) {
                assert_eq!((a.pair, a.state), (b.pair, b.state));
            }
        }
    }
}
