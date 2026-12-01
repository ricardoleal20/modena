//! Optional, rank-local wall-clock diagnostics for the MPI pair/NVE path.
//!
//! Every value is in seconds. Communication timers measure time inside blocking
//! MPI calls, including waiting for other ranks; they are not pure network cost.
//! No clock synchronization is assumed and profiling adds no MPI operations.

use std::ops::AddAssign;
use std::time::Instant;

/// Order of the exclusive phases returned by [`MpiPhaseTimings::phases`].
pub const PHASE_NAMES: [&str; 11] = [
    "halo_local",
    "halo_forward_mpi",
    "halo_reverse_mpi",
    "migration_local",
    "migration_mpi",
    "reductions_mpi",
    "neighbor_check",
    "neighbor_rebuild",
    "forces",
    "integration",
    "other",
];

/// Exclusive local wall times for one profiled evaluation or step.
///
/// Summing [`Self::phases`] gives `total`, within floating-point rounding.
/// Add values on each rank across steps before reducing min/mean/max across
/// ranks. Maxima of different phases need not belong to the same rank and must
/// not be added to reconstruct the run's critical-path wall time.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct MpiPhaseTimings {
    /// Entire successful profiled call, including local checks and timer cost.
    pub total: f64,
    /// Halo selection, packing, view updates and reverse-force accumulation.
    pub halo_local: f64,
    /// Forward halo count, position and identity MPI calls.
    pub halo_forward_mpi: f64,
    /// Reverse halo force MPI calls.
    pub halo_reverse_mpi: f64,
    /// Migration ownership checks, packing, unpacking and local state rebuild.
    pub migration_local: f64,
    /// All MPI calls within migration, including counts and validation guards.
    /// May be nonzero even when no atom changes owner.
    pub migration_mpi: f64,
    /// All other MPI validation and mechanical-summary reductions.
    pub reductions_mpi: f64,
    /// Neighbor-list calls that reused a cached list without rebuilding it.
    pub neighbor_check: f64,
    /// Neighbor-list calls that rebuilt, including their rebuild decision.
    pub neighbor_rebuild: f64,
    /// Local pair-force/energy/virial accumulation kernel only.
    pub forces: f64,
    /// Velocity-Verlet drift and kick loops, excluding MPI and forces.
    pub integration: f64,
    /// Remaining local checks, bookkeeping and instrumentation overhead.
    pub other: f64,
}

impl MpiPhaseTimings {
    /// Exclusive phase durations in [`PHASE_NAMES`] order (seconds).
    pub fn phases(self) -> [f64; 11] {
        [
            self.halo_local,
            self.halo_forward_mpi,
            self.halo_reverse_mpi,
            self.migration_local,
            self.migration_mpi,
            self.reductions_mpi,
            self.neighbor_check,
            self.neighbor_rebuild,
            self.forces,
            self.integration,
            self.other,
        ]
    }

    /// Set the enclosing duration and recalculate its unclassified remainder.
    /// This deliberately replaces, rather than adds, nested `total`/`other`.
    pub(crate) fn finish(&mut self, total: f64) {
        self.total = total;
        self.other = 0.0;
        self.other = (total - self.phases().iter().sum::<f64>()).max(0.0);
    }
}

impl AddAssign for MpiPhaseTimings {
    fn add_assign(&mut self, rhs: Self) {
        self.total += rhs.total;
        self.halo_local += rhs.halo_local;
        self.halo_forward_mpi += rhs.halo_forward_mpi;
        self.halo_reverse_mpi += rhs.halo_reverse_mpi;
        self.migration_local += rhs.migration_local;
        self.migration_mpi += rhs.migration_mpi;
        self.reductions_mpi += rhs.reductions_mpi;
        self.neighbor_check += rhs.neighbor_check;
        self.neighbor_rebuild += rhs.neighbor_rebuild;
        self.forces += rhs.forces;
        self.integration += rhs.integration;
        self.other += rhs.other;
    }
}

#[inline]
pub(crate) fn start<const PROFILE: bool>() -> Option<Instant> {
    if PROFILE {
        Some(Instant::now())
    } else {
        None
    }
}

#[inline]
pub(crate) fn elapsed(start: Option<Instant>) -> f64 {
    start.map_or(0.0, |value| value.elapsed().as_secs_f64())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nested_totals_are_replaced_and_exclusive_phases_accumulate() {
        let mut pair = MpiPhaseTimings {
            forces: 2.0,
            halo_forward_mpi: 1.0,
            ..Default::default()
        };
        pair.finish(4.0);
        let mut step = MpiPhaseTimings {
            migration_mpi: 0.5,
            integration: 0.5,
            ..Default::default()
        };
        step += pair;
        step.finish(6.0);
        assert_eq!(step.other, 2.0);
        assert_eq!(step.phases().iter().sum::<f64>(), step.total);
        let mut run = MpiPhaseTimings::default();
        run += step;
        run += step;
        assert_eq!(run.total, 12.0);
        assert_eq!(run.phases().iter().sum::<f64>(), run.total);
        assert_eq!(run.forces, 4.0);
        assert_eq!(run.migration_mpi, 1.0);
    }

    #[test]
    fn disabled_profiling_never_starts_a_clock() {
        assert!(start::<false>().is_none());
        assert_eq!(elapsed(start::<false>()), 0.0);
        assert_eq!(MpiPhaseTimings::default().phases(), [0.0; 11]);
    }
}
