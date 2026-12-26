//! Ordered candidate menu and transactional ART-MTS search.
use super::screen::{estimate, Defect, Floor};
use super::*;
use std::time::Instant;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Screen {
    /// Preserve the cost order. Skip only when a lower bound proves
    /// rejection or when the implemented local certificate already fails.
    #[default]
    Interval,
    /// Estimate-based reordering. Deferred proposals are never discarded.
    Estimate,
    /// Compute the full trial and certificate for every stable pair in order.
    Exhaustive,
}

#[derive(Clone, Debug, Default)]
pub struct Options {
    pub screen: Screen,
    /// Positive integer costs in consistent units, one entry per distinct n.
    /// Empty selects a deterministic fast + slow evaluation count proxy.
    pub costs: Vec<(u32, u64)>,
    /// Optional wall times in nanoseconds. Keep off for primary comparisons.
    pub profile: bool,
    /// Try a previously accepted pair before the ranked menu. This can change
    /// selection, never the local certificate or the physical time budget.
    pub reuse: bool,
    /// ART-MTS v1.1.0 optional global duration exclusion.
    pub global_screen: bool,
    /// ART-MTS v1.1.0 optional pre-map energy exclusion.
    pub pretrial_energy: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Phases {
    pub screen_ns: u128,
    pub certificate_ns: u128,
    pub trial_ns: u128,
    pub transaction_ns: u128,
}

fn timer(enabled: bool) -> Option<Instant> {
    enabled.then(Instant::now)
}
fn elapsed(start: Option<Instant>) -> u128 {
    start.map_or(0, |t| t.elapsed().as_nanos())
}

struct Entry {
    pair: Pair,
    defect: Option<Defect>,
    rotation: Option<certificate::Rotation>,
}
impl Entry {
    fn new(pair: Pair) -> Self {
        Self {
            pair,
            defect: None,
            rotation: None,
        }
    }
}

fn valid_pair(p: Pair) -> bool {
    (1..=MAX_TICKS).contains(&p.ticks) && p.inner.is_power_of_two() && p.inner <= MAX_INNER
}

fn prepare(menu: &[Pair], m: Quartic, options: &Options) -> Result<(Vec<Entry>, Vec<u32>)> {
    if menu.is_empty() || menu.len() > 4096 || !menu.iter().copied().all(valid_pair) {
        return Err(config(
            "invalid candidate menu (1..4096 valid pairs required)",
        ));
    }
    let mut ns: Vec<_> = menu.iter().map(|p| p.inner).collect();
    ns.sort_unstable();
    ns.dedup();
    let mut costs = options.costs.clone();
    costs.sort_unstable();
    if !costs.is_empty()
        && (costs.len() != ns.len()
            || costs
                .iter()
                .zip(&ns)
                .any(|(&(n, cost), &expected)| n != expected || cost == 0))
    {
        return Err(config(
            "provide exactly one positive cost per menu inner count",
        ));
    }
    let cost = |n: u32| -> u128 {
        if costs.is_empty() {
            if n == 1 {
                2
            } else {
                n as u128 + 3
            }
        } else {
            costs[ns.binary_search(&n).expect("validated menu")].1 as u128
        }
    };
    let mut pairs: Vec<_> = menu
        .iter()
        .copied()
        .filter(|p| m.stable(p.h(), p.inner))
        .collect();
    pairs.sort_by(|a, b| {
        (cost(a.inner) * b.ticks as u128)
            .cmp(&(cost(b.inner) * a.ticks as u128))
            .then(b.ticks.cmp(&a.ticks))
            .then(a.inner.cmp(&b.inner))
    });
    pairs.dedup();
    Ok((pairs.into_iter().map(Entry::new).collect(), ns))
}

struct Search {
    m: Quartic,
    b: Budget,
    t: f64,
    vv: VelocityVerlet,
    system: System,
    neighbors: NeighborList,
    out: Run,
    profile: bool,
    certified: bool,
    pretrial: bool,
}
impl Search {
    fn allowance(&self, h: f64) -> interval::I {
        c(self.b.trajectory) * c(h) / (c(self.t) * c(self.out.mu_factor))
    }
    fn visit(
        &mut self,
        entry: &mut Entry,
        screen: Screen,
        floor: &mut Option<Floor>,
        deferred: Option<&mut Vec<(f64, usize)>>,
        idx: usize,
    ) -> Result<bool> {
        let pair = entry.pair;
        let h = pair.h();
        if self.out.proposals >= self.b.max_proposals {
            self.out.status = Status::Limit;
            return Ok(false);
        }
        self.out.examined += 1;
        let mut d = f64::NAN;
        let mut e = f64::NAN;
        let result = if self.certified {
            let z = self.allowance(h);
            let energy = c(self.b.energy) * c(h) / c(self.t);
            if !z.valid() || !energy.valid() {
                return Err(physics("nonfinite ART-MTS allowance"));
            }
            if screen == Screen::Interval {
                let start = timer(self.profile);
                let floor = floor.get_or_insert_with(|| Floor::new(self.m, self.out.state));
                let reject = floor.rejects(self.m, self.out.state, pair, z, &mut entry.defect);
                self.out.phases.screen_ns += elapsed(start);
                self.out.screens += 1;
                if reject {
                    self.out.skipped += 1;
                    return Ok(false);
                }
            } else if let Some(pending) = deferred {
                let start = timer(self.profile);
                let ratio = estimate(self.m, self.out.state, pair) / z.lo;
                self.out.phases.screen_ns += elapsed(start);
                self.out.screens += 1;
                if ratio.is_finite() && ratio >= 0. && ratio * (1. + 1e-6) > 1. {
                    pending.push((ratio, idx));
                    self.out.skipped += 1;
                    return Ok(false);
                }
            }
            let start = timer(self.profile);
            let loc = certificate::cached_local(
                self.m,
                self.out.state,
                h,
                pair.inner,
                &mut entry.rotation,
            );
            self.out.certificates += 1;
            self.out.phases.certificate_ns += elapsed(start);
            if !loc.d.valid() {
                self.out.invalid_bounds += 1;
                self.out.skipped += 1;
                return Ok(false);
            }
            if screen != Screen::Exhaustive && loc.d.hi > z.lo {
                self.out.skipped += 1;
                return Ok(false);
            }
            if self.pretrial {
                let clock = timer(self.profile);
                self.out.pretrial_checks += 1;
                let rejected = filters::energy_rejects(self.m, self.out.state, c(loc.d.hi), energy);
                self.out.phases.screen_ns += elapsed(clock);
                if rejected {
                    self.out.skipped += 1;
                    self.out.pretrial_reject += 1;
                    return Ok(false);
                }
            }
            let start = timer(self.profile);
            let mut trial = 0;
            let mut finish = 0;
            let y = transactional_trial(
                &mut self.vv,
                &mut self.system,
                &mut self.neighbors,
                |v, s, nl| {
                    let clock = timer(self.profile);
                    impulse(v, self.m, s, nl, h, pair.inner)?;
                    let y = State::read(s)?;
                    trial = elapsed(clock);
                    let clock = timer(self.profile);
                    let (db, eb) = loc.finish(self.m, y);
                    finish = elapsed(clock);
                    if !db.valid() || !eb.valid() {
                        self.out.invalid_bounds += 1;
                        return Ok(None);
                    }
                    if db.hi <= z.lo && eb.hi <= energy.lo {
                        d = db.hi;
                        e = eb.hi;
                        Ok(Some(y))
                    } else {
                        Ok(None)
                    }
                },
            )?;
            self.out.phases.transaction_ns += elapsed(start).saturating_sub(trial + finish);
            self.out.phases.trial_ns += trial;
            self.out.phases.certificate_ns += finish;
            y
        } else {
            // No state escapes run_with_options on Err. Raw fixed baselines
            // never retry and do not pay for speculative checkpoints.
            let clock = timer(self.profile);
            impulse(
                &mut self.vv,
                self.m,
                &mut self.system,
                &mut self.neighbors,
                h,
                pair.inner,
            )?;
            self.out.phases.trial_ns += elapsed(clock);
            Some(State::read(&self.system)?)
        };
        self.out.proposals += 1;
        if pair.inner == 1 {
            self.out.fast_calls += 1;
            self.out.slow_calls += 1;
        } else {
            self.out.fast_calls += pair.inner as u64 + 1;
            self.out.slow_calls += 2;
        }
        if let Some(y) = result {
            self.out.time_tick += pair.ticks;
            self.out.state = y;
            self.out.accepted.push(Accepted {
                tick: self.out.time_tick,
                pair,
                state: y,
                d,
                e,
            });
            Ok(true)
        } else {
            self.out.rejected += 1;
            Ok(false)
        }
    }
}

/// Use the order-preserving screen with the deterministic cost proxy.
pub fn run(m: Quartic, x: State, b: Budget, menu: &[Pair], policy: Policy) -> Result<Run> {
    run_with_options(m, x, b, menu, policy, &Options::default())
}

/// Integrate the supplied initial condition. The certificate for the first
/// step is anchored to x, including any rounding of x in MODENA's embedding.
/// A physical or checkpoint failure returns Err after restoring the trial.
/// Limit and Exhausted report the last accepted tick and state.
pub fn run_with_options(
    m: Quartic,
    x: State,
    b: Budget,
    menu: &[Pair],
    policy: Policy,
    options: &Options,
) -> Result<Run> {
    b.validate()?;
    if (options.reuse || options.global_screen || options.pretrial_energy)
        && (!matches!(policy, Policy::Adaptive) || options.screen == Screen::Exhaustive)
    {
        return Err(config(
            "reuse and filters require non-exhaustive adaptive search",
        ));
    }
    let (mut entries, ns) = match policy {
        Policy::Adaptive => prepare(menu, m, options)?,
        Policy::Fixed { pair, .. } => {
            if !valid_pair(pair) {
                return Err(config("invalid fixed pair"));
            }
            (vec![Entry::new(pair)], Vec::new())
        }
    };
    let certified = !matches!(
        policy,
        Policy::Fixed {
            certified: false,
            ..
        }
    );
    let mut system = x.system()?;
    let mut neighbors = NeighborList::new(1.);
    evaluate(&Model(m, Part::Full), &mut system, &mut neighbors)?;
    if !m.energy(x).is_finite() {
        return Err(physics("nonfinite initial energy"));
    }
    let t = b.horizon_ticks as f64 * TICK;
    let factor = if certified {
        certificate::propagation(m, x, t, b.energy).hi
    } else {
        1.
    };
    if !factor.is_finite() || factor < 1. {
        return Err(physics("nonfinite propagation bound"));
    }
    let clock = timer(options.profile);
    let global = options
        .global_screen
        .then(|| filters::Global::new(m, x, b, factor));
    let mut global_durations = 0;
    if let Some(filter) = &global {
        let mut durations: Vec<_> = menu.iter().map(|p| p.ticks).collect();
        durations.sort_unstable();
        durations.dedup();
        durations.retain(|&ticks| filter.rejects(ticks as f64 * TICK));
        global_durations = durations.len();
        entries.retain(|e| durations.binary_search(&e.pair.ticks).is_err());
    }
    let pretrial = options.pretrial_energy && filters::pretrial_active(m, x, b, factor);
    let mut out = Run {
        status: Status::Exhausted,
        accepted: Vec::new(),
        proposals: 0,
        examined: 0,
        screens: 0,
        skipped: 0,
        rejected: 0,
        certificates: 0,
        invalid_bounds: 0,
        reuse_attempts: 0,
        reuse_hits: 0,
        global_durations,
        pretrial_checks: 0,
        pretrial_reject: 0,
        fast_calls: 1,
        slow_calls: 1,
        time_tick: 0,
        state: x,
        mu_factor: factor,
        phases: Phases::default(),
    };
    if options.global_screen || options.pretrial_energy {
        out.phases.screen_ns += elapsed(clock);
    }
    let mut search = Search {
        m,
        b,
        t,
        vv: VelocityVerlet::new(),
        system,
        neighbors,
        out,
        profile: options.profile,
        certified,
        pretrial,
    };
    let mut pending = Vec::new();
    // The cache is local to this one solve. Entries never move after filtering.
    // Periodically re-open the ranked search so a brief stiff interval cannot
    // lock the remainder of the run at the most expensive resolution.
    let mut previous: Option<usize> = None;
    let mut cheapest: Option<usize> = None;
    const REFRESH: usize = 16;
    'outer: while search.out.time_tick < b.horizon_ticks {
        if search.out.accepted.len() >= b.max_steps || search.out.proposals >= b.max_proposals {
            search.out.status = Status::Limit;
            break;
        }
        let left = b.horizon_ticks - search.out.time_tick;
        let mut floor = None;
        pending.clear();
        if let Policy::Fixed { pair, .. } = policy {
            let entry = &mut entries[0];
            if pair.ticks > left {
                *entry = Entry::new(Pair {
                    ticks: left,
                    ..pair
                });
            }
            if m.stable(entry.pair.h(), pair.inner)
                && search.visit(entry, Screen::Estimate, &mut floor, None, 0)?
            {
                continue;
            }
            break;
        }
        let tried = previous.take().filter(|_| options.reuse).and_then(|last| {
            let best = last.min(cheapest.unwrap_or(last));
            cheapest = Some(best);
            if search.out.accepted.len().is_multiple_of(REFRESH) {
                return None;
            }
            // Recover a cheaper resolution after a short stiff interval. The
            // existing floating estimate only chooses which *one* hint to try.
            // An inaccurate prediction cannot accept or exclude any step.
            let candidate = entries[best].pair;
            if best != last && candidate.ticks <= left {
                let clock = timer(options.profile);
                let d = estimate(m, search.out.state, candidate);
                let allowance = search.allowance(candidate.h());
                search.out.phases.screen_ns += elapsed(clock);
                search.out.screens += 1;
                if d.is_finite() && d * (1. + 1e-6) <= allowance.lo {
                    return Some(best);
                }
            }
            (entries[last].pair.ticks <= left).then_some(last)
        });
        if let Some(idx) = tried {
            search.out.reuse_attempts += 1;
            // As on the checked fixed path, omit ranking filters but keep
            // the full local bound, rollback, and the stored endpoint tests.
            if search.visit(&mut entries[idx], Screen::Estimate, &mut floor, None, idx)? {
                search.out.reuse_hits += 1;
                previous = Some(idx);
                continue;
            }
            if search.out.status == Status::Limit {
                break;
            }
        }
        for (idx, entry) in entries.iter_mut().enumerate() {
            if tried == Some(idx) || entry.pair.ticks > left {
                continue;
            }
            let deferred = (options.screen == Screen::Estimate).then_some(&mut pending);
            if search.visit(entry, options.screen, &mut floor, deferred, idx)? {
                previous = Some(idx);
                continue 'outer;
            }
            if search.out.status == Status::Limit {
                break 'outer;
            }
        }
        pending.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for &(_, idx) in &pending {
            if search.out.proposals >= b.max_proposals {
                search.out.status = Status::Limit;
                break 'outer;
            }
            // Deferral revisits the same candidate, not a new menu entry.
            search.out.skipped -= 1;
            search.out.examined -= 1;
            if search.visit(&mut entries[idx], Screen::Estimate, &mut floor, None, idx)? {
                previous = Some(idx);
                continue 'outer;
            }
        }
        // Algorithm 1: append stable terminal remainders, including those
        // not listed in a sparse menu. Never retry a duplicate.
        if global
            .as_ref()
            .is_some_and(|g| g.rejects(left as f64 * TICK))
        {
            break;
        }
        for &inner in &ns {
            let pair = Pair { ticks: left, inner };
            if !m.stable(pair.h(), inner) || entries.iter().any(|e| e.pair == pair) {
                continue;
            }
            if search.visit(&mut Entry::new(pair), options.screen, &mut floor, None, 0)? {
                continue 'outer;
            }
            if search.out.status == Status::Limit {
                break 'outer;
            }
        }
        break;
    }
    if search.out.time_tick == b.horizon_ticks {
        search.out.status = Status::Completed;
    }
    Ok(search.out)
}
