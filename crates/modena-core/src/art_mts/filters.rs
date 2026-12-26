//! Optional rejection tests adapted from ART-MTS experiments/validated_screen.py.
//! Both depend on the certified quartic prefix. An inconclusive comparison
//! keeps the candidate for the regular checks. Neither can accept a step.
use super::certificate::{energies, hessian, qe};
use super::interval::{c, I};
use super::{Budget, Quartic, State, TICK};

/// Lower bound on Dsplit / h^3, independent of the inner count and prefix.
///
/// Accepted energy allowances sum to at most B_E, so H >= H0 - B_E.
/// Thus Q* >= Q_E(H0 - B_E) = Q componentwise. All coefficients are
/// nonnegative, kappa = omega^2, and cp >= M(Q) diag(kappa) Q / 4.
/// Keep only this term and replace the exponential by one in Dsplit.
fn split_floor(m: Quartic, x: State, energy_budget: f64) -> f64 {
    let (h0, _) = energies(m, x.q.map(c), x.p.map(c));
    let minimum = h0 - c(energy_budget);
    if !minimum.valid() || minimum.lo <= 0. {
        return 0.;
    }
    let q = std::array::from_fn(|i| qe(m, i, c(minimum.lo)));
    let a: [I; 2] = std::array::from_fn(|i| c(m.omega[i]).sq() * q[i]);
    let ba = hessian(m, q).map(|row| row[0] * a[0] + row[1] * a[1]);
    let floor = (ba[0].sq() + ba[1].sq()).sqrt() / c(12.);
    if floor.valid() {
        floor.lo.max(0.)
    } else {
        0.
    }
}

/// Acceptance requires C h^3 <= D <= epsilon_z h / (T A_T).
/// Cache an upper bound on epsilon_z / (T A_T C) once per run.
pub(super) struct Global {
    max_h_squared: Option<f64>,
}
impl Global {
    pub(super) fn new(m: Quartic, x: State, b: Budget, factor: f64) -> Self {
        let floor = split_floor(m, x, b.energy);
        let t = b.horizon_ticks as f64 * TICK;
        let limit = c(b.trajectory) / (c(t) * c(factor) * c(floor));
        Self {
            max_h_squared: (b.validate().is_ok() && factor >= 1. && floor > 0. && limit.valid())
                .then_some(limit.hi),
        }
    }

    /// Apply the same strict test to menu durations and terminal remainders.
    pub(super) fn rejects(&self, h: f64) -> bool {
        let squared = c(h).sq();
        h > 0. && squared.valid() && self.max_h_squared.is_some_and(|max| squared.lo > max)
    }
}

/// The energy filter runs after d.hi <= epsilon_z h / (T A_T). Since
/// H(x) <= H0 + B_E, the strict inequality tested below cannot hold if
/// 2 (H0 + B_E) epsilon_z^2 <= (A_T B_E)^2. Only skip work on a proven
/// comparison. An unresolved comparison leaves the regular filter enabled.
pub(super) fn pretrial_active(m: Quartic, x: State, b: Budget, factor: f64) -> bool {
    let (h0, _) = energies(m, x.q.map(c), x.p.map(c));
    let lhs = c(2.) * (h0 + c(b.energy)) * c(b.trajectory).sq();
    let rhs = (c(factor) * c(b.energy)).sq();
    !lhs.valid() || !rhs.valid() || lhs.hi > rhs.lo
}

/// Necessary condition for an accepted endpoint y given energy allowance a.
/// Its certified energy error must bound |H(y) - H(x)|, hence H(y) >= H(x) - a.
/// For the nonnegative homogeneous quartic V4, q·grad V4 = 4 V4, so
/// ||grad H(y)||_*^2 = 2 H(y) + 6 V4(y) + ||W^-1 grad V4(y)||^2.
/// The endpoint-anchored E includes this dual norm times D and a nonnegative
/// quadratic term. Therefore acceptance requires 2 (H(x) - a) D^2 <= a^2.
///
/// Use the upper endpoint of Local::d for MODENA's direct fast defect. The Python
/// engine takes a minimum over two fast bounds. That shortcut is absent
/// here. Local::finish sets D = (d + R).hi with R.hi >= 0, so d.hi itself
/// is a lower bound on the implemented D, even when d is a wide enclosure.
pub(super) fn energy_rejects(m: Quartic, x: State, d: I, allow: I) -> bool {
    if !d.valid() || d.hi <= 0. || !allow.valid() || allow.lo < 0. {
        return false;
    }
    let (source, _) = energies(m, x.q.map(c), x.p.map(c));
    let a = c(allow.hi);
    let remaining = source - a;
    if !remaining.valid() || remaining.lo <= 0. {
        return false;
    }
    let lhs = c(2.) * remaining * c(d.hi).sq();
    let rhs = a.sq();
    lhs.valid() && rhs.valid() && lhs.lo > rhs.hi
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::art_mts::{run_with_options, Options, Pair, Policy, Run, Status};

    fn same_trace(run: &Run, baseline: &Run) {
        assert_eq!(baseline.status, Status::Completed);
        assert_eq!(run.status, Status::Completed);
        assert_eq!(run.accepted.len(), baseline.accepted.len());
        for (a, b) in run.accepted.iter().zip(&baseline.accepted) {
            assert_eq!(
                (a.tick, a.pair, a.state, a.d, a.e),
                (b.tick, b.pair, b.state, b.d, b.e)
            );
        }
    }

    #[test]
    fn global_floor_f64_and_inconclusive_cases() {
        let m = Quartic::new([1., 64.], [0.; 2], 0.5).unwrap();
        let x = State {
            q: [0.5, 0.25],
            p: [0.; 2],
        };
        let b = Budget {
            horizon_ticks: 2048,
            trajectory: 1. / 256.,
            energy: 0.25,
            max_steps: 256,
            max_proposals: 2048,
        };
        // The method's F64 fixture has H0 - B_E = 32737 / 256.
        assert!(split_floor(m, x, b.energy) > 9000.);
        let global = Global::new(m, x, b, 1.);
        assert!(global.rejects(1. / 512.));
        assert!(!global.rejects(1. / 1024.));
        assert!(!pretrial_active(m, x, b, 1.));
        assert!(pretrial_active(m, x, b, f64::INFINITY));
        assert_eq!(split_floor(m, x, m.energy(x)), 0.);
        assert_eq!(split_floor(m, x, m.energy(x) + 1.), 0.);
        let huge = State {
            p: [f64::MAX, 0.],
            ..x
        };
        assert_eq!(split_floor(m, huge, b.energy), 0.);
        assert!(!Global::new(m, huge, b, 1.).rejects(1.));
        assert!(!Global::new(m, x, b, f64::INFINITY).rejects(1.));
        assert!(!global.rejects(f64::MAX));

        let menu: Vec<_> = [1024, 512, 256, 128, 64, 32, 16]
            .into_iter()
            .flat_map(|ticks| [1, 2, 4, 8, 16].map(|inner| Pair { ticks, inner }))
            .collect();
        let solve = |global_screen| {
            let options = Options {
                global_screen,
                pretrial_energy: true,
                ..Options::default()
            };
            run_with_options(m, x, b, &menu, Policy::Adaptive, &options).unwrap()
        };
        let baseline = solve(false);
        let filtered = solve(true);
        same_trace(&filtered, &baseline);
        assert_eq!(filtered.global_durations, 6);
        assert_eq!(filtered.pretrial_checks, 0);
        assert!(filtered.examined < baseline.examined);
    }

    #[test]
    fn strict_duration_cutoff_including_terminal_remainders() {
        let h = 1. / 8.;
        let global = Global {
            max_h_squared: Some(h * h),
        };
        assert!(!global.rejects(h));
        assert!(!global.rejects(h / 2.));
        assert!(global.rejects(2. * h));
    }

    #[test]
    fn energy_requires_strict_separation_and_finite_enclosures() {
        let m = Quartic::new([1.; 2], [0.; 2], 0.).unwrap();
        let x = State {
            q: [1.; 2],
            p: [1., 0.],
        };
        // H = 3/2, d = a = 1 gives equality. Roundoff-sized gaps also
        // defer to the full certificate when the enclosures overlap.
        assert!(!energy_rejects(m, x, c(1.), c(1.)));
        assert!(!energy_rejects(m, x, c(1_f64.next_up()), c(1.)));
        assert!(energy_rejects(m, x, I::new(0., 1.0001), c(1.)));
        assert!(!energy_rejects(m, x, c(100.), c(2.)));
        assert!(!energy_rejects(m, x, c(-10.), c(1.)));
        assert!(!energy_rejects(m, x, c(f64::MAX), c(1.)));
        assert!(!energy_rejects(m, x, c(f64::NAN), c(1.)));
        assert!(!energy_rejects(m, x, c(100.), c(f64::NAN)));
        assert!(!energy_rejects(m, x, c(1.), I::new(0.5, 1.)));
    }

    #[test]
    fn f9_p4_preserves_every_accepted_certificate() {
        // Reuse the method's F9-P4 problem and historical ranking. Compare
        // MODENA to itself: the engine and its fast bound differ from Python.
        let m = Quartic::new([1., 9.], [0.75, 0.25], 0.5).unwrap();
        let x = State {
            q: [-0.125, 0.125],
            p: [0.5, 0.1875],
        };
        let b = Budget {
            horizon_ticks: 1024,
            trajectory: 1. / 50000.,
            energy: 1. / 50000.,
            max_steps: 256,
            max_proposals: 2048,
        };
        let costs = [
            (1, 4701116),
            (2, 5039676),
            (4, 5435053),
            (8, 6081385),
            (16, 7398676),
        ];
        let menu: Vec<_> = [512, 256, 128, 64, 32, 16]
            .into_iter()
            .flat_map(|ticks| costs.map(|(inner, _)| Pair { ticks, inner }))
            .collect();
        let solve = |global_screen, pretrial_energy| {
            let options = Options {
                global_screen,
                pretrial_energy,
                costs: costs.to_vec(),
                ..Options::default()
            };
            run_with_options(m, x, b, &menu, Policy::Adaptive, &options).unwrap()
        };
        let baseline = solve(false, false);
        assert_eq!(baseline.rejected, 8);
        assert!(pretrial_active(m, x, b, baseline.mu_factor));
        for (global, energy) in [(true, false), (false, true), (true, true)] {
            let run = solve(global, energy);
            same_trace(&run, &baseline);
            assert_eq!(run.pretrial_reject, if energy { 8 } else { 0 });
            assert_eq!(run.rejected + run.pretrial_reject, baseline.rejected);
        }
    }
}
