//! Uncertified multirate exercise with four periodic harmonic dimers in LJ units.
//! cargo run --release --locked -p modena-core --example art_mts_diatomic
//!
//! This estimates local defects by step doubling. No quartic theorem applies.
//! Comparisons use an independent full-force RK4 time integrator at two resolutions.
//! The force counts include rejected trials and doubling, excluding reference and
//! cache checks. Phase RMS and energy maxima use each method’s accepted endpoints.
//! The reuse variant tries the previous accepted pair first, computing fresh trials.
//! The objective is correctness and work accounting. No timings are collected.
use modena_core::{
    art_mts::transactional_trial, Bond, BondedForceModel, BondedTopology, CompositeForceModel,
    ForceModel, Integrator, LennardJones, ModenaError, NeighborList, PairForceModel, Result,
    SimBox, System, Vec3, VelocityVerlet, Virial,
};

const DT: f64 = 1. / 1024.;
const END: usize = 128;
const OMEGA: f64 = 32.; // sqrt(2 k / m) for the isolated bond
const Z_BUDGET: f64 = 0.002;
const E_BUDGET: f64 = 0.002;
const EXCLUDED: [(u32, u32); 4] = [(0, 1), (2, 3), (4, 5), (6, 7)];

fn setup() -> Result<(CompositeForceModel, System, NeighborList, f64)> {
    let mut s = System::new(SimBox::cubic(8.));
    s.resize(8);
    let mut topology = BondedTopology::new();
    for (id, &(a, b)) in EXCLUDED.iter().enumerate() {
        let (i, j) = (a as usize, b as usize);
        topology.bonds.push(Bond {
            i,
            j,
            k: 512.,
            r0: 0.875,
        });
        let x = if id % 2 == 0 { 0.5 } else { 7. };
        let y = if id < 2 { 0.5 } else { 7. };
        let half = 0.4375 + [0.015625, -0.0078125, 0.01171875, -0.015625][id];
        for (atom, sign) in [(i, -1.), (j, 1.)] {
            s.set_pos(atom, Vec3::new(x, y, 0.125 + sign * half));
            s.set_vel(atom, Vec3::new(sign * 0.125, sign * 0.05, sign * 0.03125));
        }
    }
    s.wrap_positions(); // all four bonds straddle a periodic face
    let model = CompositeForceModel::new(PairForceModel::new(LennardJones::reduced(3.)?))
        .with_bonded(BondedForceModel::new(topology));
    let mut nl = NeighborList::with_skin_exclusions(3., 0.04, &EXCLUDED);
    let energy = eval(&model, &mut s, &mut nl)? + s.kinetic_energy();
    assert!(nl.n_pairs() > 0);
    for &(i, j) in &EXCLUDED {
        assert_eq!(nl.pair_scale(i as usize, j as usize), (0., 0.));
    }
    Ok((model, s, nl, energy))
}

fn eval(m: &dyn ForceModel, s: &mut System, nl: &mut NeighborList) -> Result<f64> {
    s.zero_forces();
    m.compute(s, &mut Virial::default(), nl)
}

// RMS phase norm per atom using minimum images for the position difference.
fn distance(a: &System, b: &System) -> f64 {
    let sq = (0..a.n())
        .map(|i| {
            let dx = a.box_size.min_image(a.pos(i) - b.pos(i));
            OMEGA * OMEGA * dx.norm2() + (a.vel(i) - b.vel(i)).norm2()
        })
        .sum::<f64>();
    (sq / a.n() as f64).sqrt()
}

fn kick(s: &mut System, half: f64) {
    for i in 0..s.n() {
        s.add_vel(i, s.force(i) * (half / s.mass(i)));
    }
}

#[derive(Default)]
struct Work {
    bonded: usize,
    lj: usize,
}

impl Work {
    // The same pure physical providers are reused across trials. Their only
    // interior mutability is scratch space. All physical state lives in s/nl.
    fn split(
        &mut self,
        model: &CompositeForceModel,
        vv: &mut dyn Integrator,
        s: &mut System,
        nl: &mut NeighborList,
        h: f64,
        n: usize,
    ) -> Result<f64> {
        let fast = model.bonded.as_ref().expect("fixture has bonds");
        let slow = &model.pair;
        eval(slow, s, nl)?;
        kick(s, h / 2.);
        eval(fast, s, nl)?;
        let mut bonded_pe = 0.;
        for _ in 0..n {
            bonded_pe = vv.step(s, fast, nl, h / n as f64)?.potential;
        }
        let fast_forces = s.forces.clone();
        let slow_pe = eval(slow, s, nl)?;
        kick(s, h / 2.);
        for (dst, f) in s.forces.iter_mut().zip(fast_forces) {
            *dst += f;
        }
        self.bonded += n + 1;
        self.lj += 2;
        Ok(bonded_pe + slow_pe + s.kinetic_energy())
    }
}

// Classical RK4 using all interactions at every stage, unit masses, wrapped
// force evaluation and unwrapped weighted increments.
fn reference(substeps: usize) -> Result<Vec<System>> {
    let (m, mut s, mut nl, _) = setup()?;
    let h = DT / substeps as f64;
    let mut path = vec![s.clone()];
    for _ in 0..END {
        for _ in 0..substeps {
            let mut y = s.clone();
            let mut stage = s.clone();
            for (weight, next) in [(1., 0.5), (2., 0.5), (2., 1.), (1., 0.)] {
                eval(&m, &mut stage, &mut nl)?;
                for i in 0..s.n() {
                    let v = stage.vel(i);
                    let a = stage.force(i) * (1. / s.mass(i));
                    y.add_pos(i, v * (weight * h / 6.));
                    y.add_vel(i, a * (weight * h / 6.));
                    stage.set_pos(i, s.pos(i) + v * (next * h));
                    stage.set_vel(i, s.vel(i) + a * (next * h));
                }
                stage.wrap_positions();
            }
            y.wrap_positions();
            s = y;
        }
        path.push(s.clone());
    }
    Ok(path)
}

#[derive(Clone, Copy, PartialEq)]
enum Method {
    Verlet,
    Fixed,
    Adaptive,
    Reuse,
}

// Return final tick, rejected trials and work counts for the regression.
fn exercise(method: Method, reference: &[System]) -> Result<(usize, usize, Work)> {
    let (m, mut s, mut nl, initial) = setup()?;
    let mut vv = VelocityVerlet::new();
    let mut work = Work { bonded: 1, lj: 1 };
    let mut energy = initial;
    let (mut time, mut rejected, mut steps) = (0, 0, 0);
    let (mut max_err, mut max_drift) = (0_f64, 0_f64);
    let mut menu: Vec<_> = [32usize, 16, 8, 4, 2, 1]
        .into_iter()
        .flat_map(|ticks| [1usize, 2, 4, 8, 16].map(|n| (ticks, n)))
        .collect();
    // Static work proxy per unit time. Fixed ties prefer the larger h.
    menu.sort_by_key(|&(ticks, n)| ((n + 3) * 32 / ticks, std::cmp::Reverse(ticks)));
    let (mut min_n, mut max_n) = (usize::MAX, 0);
    let mut preferred = None;
    while time < END {
        let (ticks, n, e) = match method {
            Method::Verlet => {
                work.bonded += 1;
                work.lj += 1;
                (1, 1, vv.step(&mut s, &m, &mut nl, DT)?.total)
            }
            Method::Fixed => (8, 8, work.split(&m, &mut vv, &mut s, &mut nl, 8. * DT, 8)?),
            Method::Adaptive | Method::Reuse => {
                let mut chosen = None;
                // Move one menu entry to the front. The fallback never
                // re-evaluates a failed preferred pair at the same state.
                let remaining = menu.iter().copied().filter(|p| Some(*p) != preferred);
                for (ticks, n) in preferred.into_iter().chain(remaining) {
                    if ticks > END - time || OMEGA * DT * ticks as f64 >= 2. * n as f64 {
                        continue;
                    }
                    let h = ticks as f64 * DT;
                    let candidate =
                        transactional_trial(&mut vv, &mut s, &mut nl, |v, s, nl| {
                            let (mut fine, mut list) = (s.clone(), nl.clone());
                            let e = work.split(&m, v, s, nl, h, n)?;
                            // VV is stateless. Two half-steps keep n and halve delta.
                            let mut half = VelocityVerlet::new();
                            for _ in 0..2 {
                                work.split(&m, &mut half, &mut fine, &mut list, h / 2., n)?;
                            }
                            let estimate = 4. / 3. * distance(s, &fine);
                            let share = ticks as f64 / END as f64;
                            Ok((estimate <= Z_BUDGET * share
                                && (e - energy).abs() <= E_BUDGET * share)
                                .then_some(e))
                        })?;
                    if let Some(e) = candidate {
                        chosen = Some((ticks, n, e));
                        break;
                    }
                    rejected += 1;
                }
                chosen
                    .ok_or_else(|| ModenaError::Physics(format!("menu exhausted at tick {time}")))?
            }
        };
        // Strictly positive integer ticks and 30 candidates bound all loops.
        if method == Method::Reuse {
            preferred = Some((ticks, n));
        }
        time += ticks;
        steps += 1;
        min_n = min_n.min(n);
        max_n = max_n.max(n);
        energy = e;
        let mut check = s.clone();
        let mut list = nl.clone();
        list.force_rebuild(&check);
        let exact_cache = eval(&m, &mut check, &mut list)? + check.kinetic_energy();
        assert!((exact_cache - energy).abs() < 1e-11);
        assert!(check
            .forces
            .iter()
            .zip(&s.forces)
            .all(|(a, b)| (a - b).abs() < 1e-11));
        assert!(s.total_momentum().norm() < 1e-10);
        let error = distance(&s, &reference[time]);
        assert!(error.is_finite());
        max_err = max_err.max(error);
        max_drift = max_drift.max((energy - initial).abs());
    }
    assert_eq!(time, END);
    if matches!(method, Method::Adaptive | Method::Reuse) {
        assert!(rejected > 0);
        // Observations for this fixture only. Step doubling has no rigorous bound.
        assert!(max_drift <= E_BUDGET);
        assert!(max_err <= Z_BUDGET);
        assert!(min_n < max_n);
    }
    let name = match method {
        Method::Verlet => "vv",
        Method::Fixed => "respa",
        Method::Adaptive => "doubling",
        Method::Reuse => "doubling_reuse",
    };
    println!("{name},false,{time},{steps},{rejected},{min_n},{max_n},{},{},{max_err:.9e},{max_drift:.9e}",work.bonded,work.lj);
    Ok((time, rejected, work))
}

fn main() -> Result<()> {
    let coarse = reference(4)?;
    let fine = reference(8)?;
    let refinement = coarse
        .iter()
        .zip(&fine)
        .map(|(a, b)| {
            let error = distance(a, b);
            assert!(error.is_finite());
            error
        })
        .fold(0., f64::max);
    assert!(refinement < 1e-8);
    eprintln!("Empirical only, no certificates. Max RK4 refinement difference = {refinement:.9e}");
    println!("method,certified,ticks,accepted,rejected,min_n,max_n,bonded_calls,lj_calls,max_phase_rms,max_abs_energy_drift");
    for method in [
        Method::Verlet,
        Method::Fixed,
        Method::Adaptive,
        Method::Reuse,
    ] {
        exercise(method, &fine)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn split_one_matches_native_vv_and_rejected_trial_has_no_effect() -> Result<()> {
        let (m, mut s, mut nl, _) = setup()?;
        let (mut clean, mut list) = (s.clone(), nl.clone());
        let mut vv = VelocityVerlet::new();
        let mut work = Work::default();
        let rejected: Option<f64> = transactional_trial(&mut vv, &mut s, &mut nl, |v, s, nl| {
            work.split(&m, v, s, nl, DT * 32., 8)?;
            nl.force_rebuild(s);
            Ok(None)
        })?;
        assert!(rejected.is_none());
        assert_eq!(s.positions, clean.positions);
        assert_eq!(s.velocities, clean.velocities);
        assert_eq!(s.forces, clean.forces);
        assert_eq!(nl.rebuild_count(), list.rebuild_count());
        let energy = work.split(&m, &mut vv, &mut s, &mut nl, DT, 1)?;
        let raw = VelocityVerlet::new().step(&mut clean, &m, &mut list, DT)?;
        assert!(distance(&s, &clean) < 1e-12);
        assert!((raw.total - energy).abs() < 1e-12);
        assert!(s
            .forces
            .iter()
            .zip(&clean.forces)
            .all(|(a, b)| (a - b).abs() < 1e-11));
        Ok(())
    }

    #[test]
    fn previous_pair_reduces_rejections_and_both_force_counts() -> Result<()> {
        let fine = reference(8)?;
        let (t0, rejected0, baseline) = exercise(Method::Adaptive, &fine)?;
        let (t1, rejected1, reuse) = exercise(Method::Reuse, &fine)?;
        assert_eq!((t0, t1), (END, END));
        assert!(rejected1 < rejected0);
        assert!(reuse.bonded < baseline.bonded);
        assert!(reuse.lj < baseline.lj);
        Ok(())
    }

    #[test]
    fn all_methods_reach_the_same_horizon() -> Result<()> {
        main()
    }
}
