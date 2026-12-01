//! Rank-local velocity Verlet with typed migration and a periodic interaction halo.

use crate::decomp::DomainDecomposition;
use crate::error::{ModenaError, Result};
use crate::mpi_comm::{MpiPairEvaluation, MpiPairWorkspace, OwnedAtoms};
use crate::mpi_profile::{elapsed, start, MpiPhaseTimings};
use crate::potential::PairPotential;
use crate::system::System;
use crate::vec3::Vec3;
use mpi::collective::SystemOperation;
use mpi::traits::*;

const IDENTITY_TAG: i32 = 24;
const MIGRATION_SCALARS_TAG: i32 = 25;
const MIGRATION_IDS_TAG: i32 = 26;

#[derive(Clone, Copy, Debug)]
/// Global mechanical diagnostics and rank-local communication counters.
pub struct MpiLocalStep {
    pub step: usize,
    pub potential: f64,
    pub kinetic: f64,
    pub virial: f64,
    pub mass: f64,
    pub momentum: Vec3,
    /// Global number of atoms that changed owners during the step.
    pub migrated_atoms: u64,
    pub halo_sent_atoms: usize,
    pub halo_received_atoms: usize,
    /// Outgoing halo counts and records plus outgoing migration records.
    /// Excludes migration count collectives, reductions and MPI framing.
    pub wire_bytes_sent: u64,
    pub neighbor_rebuilds: usize,
}

/// Persistent rank-local mechanical state for a native pair potential.
///
/// All ranks call construction and steps in the same order on one
/// intra-communicator with equivalent pair potentials.
/// Each input atom is supplied by its initial owner, with a globally unique ID.
/// Optional element labels and atomic numbers are left unspecified. Species
/// indices and the mechanical state are preserved across migration.
pub struct MpiLocalNve<P: PairPotential> {
    decomp: DomainDecomposition,
    potential: P,
    owned: OwnedAtoms,
    workspace: MpiPairWorkspace,
    dt: f64,
    state: MpiLocalStep,
    failed: bool,
}

#[derive(Clone, Copy)]
struct Particle {
    gid: u64,
    species: u32,
    position: Vec3,
    velocity: Vec3,
    mass: f64,
    charge: f64,
}

impl Particle {
    fn read(owned: &OwnedAtoms, index: usize) -> Self {
        Self {
            gid: owned.gids[index],
            species: owned.system.species[index],
            position: owned.system.pos(index),
            velocity: owned.system.vel(index),
            mass: owned.system.masses[index],
            charge: owned.system.charges[index],
        }
    }

    fn scalars(self) -> [f64; 8] {
        let Vec3([x, y, z]) = self.position;
        let Vec3([vx, vy, vz]) = self.velocity;
        [x, y, z, vx, vy, vz, self.mass, self.charge]
    }
}

impl<P: PairPotential> MpiLocalNve<P> {
    pub fn new(
        world: &impl Communicator,
        decomp: DomainDecomposition,
        potential: P,
        owned: OwnedAtoms,
        dt: f64,
        skin: f64,
    ) -> Result<Self> {
        if world.test_inter() {
            return Err(ModenaError::Config(
                "MPI local NVE requires an intra-communicator".into(),
            ));
        }
        let workspace = MpiPairWorkspace::new(&decomp, skin);
        require_all(
            world,
            workspace.is_ok(),
            "invalid MPI halo workspace configuration",
        )?;
        let mut workspace = workspace?;
        let rank = world.rank() as usize;
        let sys = &owned.system;
        let n = sys.n();
        let local_ok = dt.is_finite()
            && dt > 0.0
            && decomp.grid().n_ranks() == world.size() as usize
            && sys.box_size == decomp.box_size()
            && sys.constraint_count() == 0
            && owned.gids.len() == n
            && sys.positions.len() == 3 * n
            && sys.velocities.len() == 3 * n
            && sys.species.len() == n
            && sys.masses.len() == n
            && sys.charges.len() == n
            && sys
                .positions
                .iter()
                .chain(&sys.velocities)
                .chain(&sys.charges)
                .all(|x| x.is_finite())
            && sys.masses.iter().all(|m| m.is_finite() && *m > 0.0)
            && (0..n).all(|i| decomp.owner_of(sys.pos(i)) == rank);
        require_all(world, local_ok, "invalid initial rank-local NVE state")?;
        let [x, y, z] = decomp.box_size().size.0;
        let [nx, ny, nz] = decomp.grid().nr.map(|axis| axis as f64);
        let settings = [dt, skin, decomp.cutoff(), x, y, z, nx, ny, nz];
        let mut minimum = [0.0_f64; 9];
        let mut maximum = minimum;
        world.all_reduce_into(&settings[..], &mut minimum[..], SystemOperation::min());
        world.all_reduce_into(&settings[..], &mut maximum[..], SystemOperation::max());
        if minimum != maximum {
            return Err(ModenaError::Config(
                "MPI ranks have different local NVE settings".into(),
            ));
        }
        validate_unique_ids(world, &owned.gids)?;
        let records = (0..n).map(|i| Particle::read(&owned, i)).collect();
        let mut owned = rebuild_owned(owned.system, records);
        let mut eval = workspace.evaluate(world, &decomp, &potential, &owned)?;
        owned.system.forces = std::mem::take(&mut eval.forces);
        let state = summary::<false>(
            world,
            &owned.system,
            0,
            0,
            0,
            eval,
            &mut MpiPhaseTimings::default(),
        )?;
        Ok(Self {
            decomp,
            potential,
            owned,
            workspace,
            dt,
            state,
            failed: false,
        })
    }

    pub fn owned(&self) -> Result<&OwnedAtoms> {
        if self.failed {
            return Err(ModenaError::Physics(
                "MPI local run stopped after an invalid step".into(),
            ));
        }
        Ok(&self.owned)
    }

    pub fn state(&self) -> MpiLocalStep {
        self.state
    }

    pub fn step(&mut self, world: &impl Communicator) -> Result<MpiLocalStep> {
        self.step_impl::<false>(world).map(|(state, _)| state)
    }

    /// Advance the same mechanical trajectory as [`Self::step`], with optional
    /// rank-local wall times in seconds. All existing MPI operations and their
    /// order are retained; profiling inserts no barriers or reductions.
    /// Aggregate the returned timings only after a timed run, on every rank.
    pub fn step_profiled(
        &mut self,
        world: &impl Communicator,
    ) -> Result<(MpiLocalStep, MpiPhaseTimings)> {
        self.step_impl::<true>(world)
    }

    fn step_impl<const PROFILE: bool>(
        &mut self,
        world: &impl Communicator,
    ) -> Result<(MpiLocalStep, MpiPhaseTimings)> {
        let total_start = start::<PROFILE>();
        let mut timings = MpiPhaseTimings::default();
        self.owned()?;
        match self.advance::<PROFILE>(world, &mut timings) {
            Ok(state) => {
                self.state = state;
                timings.finish(elapsed(total_start));
                Ok((state, timings))
            }
            Err(error) => {
                self.failed = true;
                Err(error)
            }
        }
    }

    fn advance<const PROFILE: bool>(
        &mut self,
        world: &impl Communicator,
        timings: &mut MpiPhaseTimings,
    ) -> Result<MpiLocalStep> {
        let step = self
            .state
            .step
            .checked_add(1)
            .ok_or_else(|| ModenaError::Physics("MPI step counter overflow".into()))?;
        let sys = &mut self.owned.system;
        let half_dt = 0.5 * self.dt;
        let drift_start = start::<PROFILE>();
        for i in 0..sys.n() {
            let velocity = sys.vel(i) + sys.force(i) * (half_dt / sys.masses[i]);
            sys.set_vel(i, velocity);
            sys.set_pos(i, sys.box_size.wrap(sys.pos(i) + velocity * self.dt));
        }
        timings.integration += elapsed(drift_start);
        require_all_profiled::<PROFILE>(
            world,
            sys.velocities
                .iter()
                .chain(&sys.positions)
                .all(|x| x.is_finite()),
            "nonfinite MPI drift",
            &mut timings.reductions_mpi,
        )?;
        let (sent, migration_bytes) =
            migrate::<PROFILE>(world, &self.decomp, &mut self.owned, timings)?;
        let mut eval = if PROFILE {
            let (eval, pair_timings) = self.workspace.evaluate_profiled(
                world,
                &self.decomp,
                &self.potential,
                &self.owned,
            )?;
            // The enclosing step's finish() replaces nested total/other, so
            // only the exclusive classified phases contribute to its budget.
            *timings += pair_timings;
            eval
        } else {
            self.workspace
                .evaluate(world, &self.decomp, &self.potential, &self.owned)?
        };
        let sys = &mut self.owned.system;
        sys.forces = std::mem::take(&mut eval.forces);
        let kick_start = start::<PROFILE>();
        for i in 0..sys.n() {
            sys.set_vel(i, sys.vel(i) + sys.force(i) * (half_dt / sys.masses[i]));
        }
        timings.integration += elapsed(kick_start);
        summary::<PROFILE>(world, sys, step, sent, migration_bytes, eval, timings)
    }
}

fn require_all(world: &impl Communicator, valid: bool, error: &'static str) -> Result<()> {
    require_all_profiled::<false>(world, valid, error, &mut 0.0)
}

fn require_all_profiled<const PROFILE: bool>(
    world: &impl Communicator,
    valid: bool,
    error: &'static str,
    mpi_seconds: &mut f64,
) -> Result<()> {
    let mut all = 0i32;
    let timer = start::<PROFILE>();
    world.all_reduce_into(&i32::from(valid), &mut all, SystemOperation::min());
    *mpi_seconds += elapsed(timer);
    if all == 0 {
        Err(ModenaError::Physics(error.into()))
    } else {
        Ok(())
    }
}

fn rebuild_owned(mut system: System, mut records: Vec<Particle>) -> OwnedAtoms {
    records.sort_unstable_by_key(|row| row.gid);
    system.atomic_numbers.clear();
    system.elements.clear();
    system.resize(records.len());
    let mut gids = Vec::with_capacity(records.len());
    for (i, row) in records.into_iter().enumerate() {
        gids.push(row.gid);
        system.set_pos(i, row.position);
        system.set_vel(i, row.velocity);
        system.species[i] = row.species;
        system.masses[i] = row.mass;
        system.charges[i] = row.charge;
    }
    OwnedAtoms { system, gids }
}

fn receive_counts<const PROFILE: bool>(
    world: &impl Communicator,
    counts: &[usize],
    width: usize,
    mpi_seconds: &mut f64,
) -> Result<Vec<usize>> {
    require_all_profiled::<PROFILE>(
        world,
        counts.iter().all(|&n| n <= i32::MAX as usize / width),
        "MPI payload exceeds per-rank count range",
        mpi_seconds,
    )?;
    let outgoing: Vec<i32> = counts.iter().map(|&n| n as i32).collect();
    let mut incoming = vec![0i32; counts.len()];
    let timer = start::<PROFILE>();
    world.all_to_all_into(&outgoing[..], &mut incoming[..]);
    *mpi_seconds += elapsed(timer);
    Ok(incoming.into_iter().map(|count| count as usize).collect())
}

fn exchange<T: Equivalence, const PROFILE: bool>(
    world: &impl Communicator,
    outgoing: Vec<Vec<T>>,
    incoming: &[usize],
    width: usize,
    tag: i32,
    mpi_seconds: &mut f64,
) -> Result<Vec<T>> {
    let rank = world.rank() as usize;
    let mut folded = Vec::new();
    let mut valid = true;
    for (peer, message) in outgoing.into_iter().enumerate() {
        let length = width * incoming[peer];
        if peer == rank {
            valid &= message.len() == length;
            folded.extend(message);
        } else if !message.is_empty() || length != 0 {
            let source = world.process_at_rank(peer as i32);
            let timer = start::<PROFILE>();
            let received = if rank < peer {
                source.send_with_tag(&message[..], tag);
                source.receive_vec_with_tag::<T>(tag).0
            } else {
                let received = source.receive_vec_with_tag::<T>(tag).0;
                source.send_with_tag(&message[..], tag);
                received
            };
            *mpi_seconds += elapsed(timer);
            valid &= received.len() == length;
            folded.extend(received);
        }
    }
    require_all_profiled::<PROFILE>(
        world,
        valid,
        "MPI payload did not match exchanged counts",
        mpi_seconds,
    )?;
    Ok(folded)
}

fn validate_unique_ids(world: &impl Communicator, ids: &[u64]) -> Result<()> {
    let size = world.size() as usize;
    let mut buckets = vec![Vec::new(); size];
    for &gid in ids {
        buckets[(gid % size as u64) as usize].push(gid);
    }
    let counts: Vec<_> = buckets.iter().map(Vec::len).collect();
    let incoming = receive_counts::<false>(world, &counts, 1, &mut 0.0)?;
    let mut check = exchange::<_, false>(world, buckets, &incoming, 1, IDENTITY_TAG, &mut 0.0)?;
    check.sort_unstable();
    require_all(
        world,
        check.windows(2).all(|row| row[0] != row[1]),
        "duplicate global MPI particle ID",
    )
}

fn migrate<const PROFILE: bool>(
    world: &impl Communicator,
    decomp: &DomainDecomposition,
    owned: &mut OwnedAtoms,
    timings: &mut MpiPhaseTimings,
) -> Result<(usize, u64)> {
    let total_start = start::<PROFILE>();
    let mpi_before = timings.migration_mpi;
    let rank = world.rank() as usize;
    let size = world.size() as usize;
    let mut moves = vec![Vec::new(); size];
    let mut keep = Vec::new();
    for i in 0..owned.system.n() {
        let owner = decomp.owner_of(owned.system.pos(i));
        if owner == rank {
            keep.push(i);
        } else {
            moves[owner].push(Particle::read(owned, i));
        }
    }
    let outgoing: Vec<_> = moves.iter().map(Vec::len).collect();
    let incoming = receive_counts::<PROFILE>(world, &outgoing, 8, &mut timings.migration_mpi)?;
    let sent = outgoing.iter().sum::<usize>();
    let received = incoming.iter().sum::<usize>();
    let mut any = 0i32;
    let timer = start::<PROFILE>();
    world.all_reduce_into(
        &i32::from(sent != 0 || received != 0),
        &mut any,
        SystemOperation::max(),
    );
    timings.migration_mpi += elapsed(timer);
    if any == 0 {
        timings.migration_local +=
            (elapsed(total_start) - (timings.migration_mpi - mpi_before)).max(0.0);
        return Ok((0, 0));
    }
    let scalars = moves
        .iter()
        .map(|batch| batch.iter().flat_map(|row| row.scalars()).collect())
        .collect();
    let ids = moves
        .iter()
        .map(|batch| {
            batch
                .iter()
                .flat_map(|row| [row.gid, u64::from(row.species)])
                .collect()
        })
        .collect();
    let scalars = exchange::<_, PROFILE>(
        world,
        scalars,
        &incoming,
        8,
        MIGRATION_SCALARS_TAG,
        &mut timings.migration_mpi,
    )?;
    let ids = exchange::<_, PROFILE>(
        world,
        ids,
        &incoming,
        2,
        MIGRATION_IDS_TAG,
        &mut timings.migration_mpi,
    )?;
    if sent != 0 || received != 0 {
        let mut particles: Vec<_> = keep.into_iter().map(|i| Particle::read(owned, i)).collect();
        for (&[gid, species], &[x, y, z, vx, vy, vz, mass, charge]) in ids
            .as_chunks::<2>()
            .0
            .iter()
            .zip(scalars.as_chunks::<8>().0)
        {
            particles.push(Particle {
                gid,
                species: species as u32,
                position: Vec3::new(x, y, z),
                velocity: Vec3::new(vx, vy, vz),
                mass,
                charge,
            });
        }
        let system = std::mem::replace(&mut owned.system, System::new(decomp.box_size()));
        *owned = rebuild_owned(system, particles);
    }
    timings.migration_local +=
        (elapsed(total_start) - (timings.migration_mpi - mpi_before)).max(0.0);
    Ok((sent, (sent as u64) * 80))
}

fn summary<const PROFILE: bool>(
    world: &impl Communicator,
    system: &System,
    step: usize,
    moved: usize,
    migration_bytes: u64,
    eval: MpiPairEvaluation,
    timings: &mut MpiPhaseTimings,
) -> Result<MpiLocalStep> {
    let mut local = [system.kinetic_energy(), 0.0, 0.0, 0.0, 0.0];
    for i in 0..system.n() {
        let mass = system.masses[i];
        local[1] += mass;
        for k in 0..3 {
            local[2 + k] += mass * system.vel(i).0[k];
        }
    }
    require_all_profiled::<PROFILE>(
        world,
        local.iter().chain(&system.forces).all(|x| x.is_finite()),
        "nonfinite rank-local MPI forces or step statistics",
        &mut timings.reductions_mpi,
    )?;
    let mut global = [0.0_f64; 5];
    let timer = start::<PROFILE>();
    world.all_reduce_into(&local[..], &mut global[..], SystemOperation::sum());
    timings.reductions_mpi += elapsed(timer);
    if !eval.potential.is_finite()
        || !eval.virial.is_finite()
        || global.iter().any(|x| !x.is_finite())
    {
        return Err(ModenaError::Physics(
            "nonfinite global MPI pair energy, virial or step statistics".into(),
        ));
    }
    let mut migrated_atoms = 0u64;
    let timer = start::<PROFILE>();
    world.all_reduce_into(&(moved as u64), &mut migrated_atoms, SystemOperation::sum());
    timings.reductions_mpi += elapsed(timer);
    Ok(MpiLocalStep {
        step,
        potential: eval.potential,
        kinetic: global[0],
        virial: eval.virial,
        mass: global[1],
        momentum: Vec3::new(global[2], global[3], global[4]),
        migrated_atoms,
        halo_sent_atoms: eval.halo_sent_atoms,
        halo_received_atoms: eval.halo_received_atoms,
        wire_bytes_sent: eval.wire_bytes_sent + migration_bytes,
        neighbor_rebuilds: eval.neighbor_rebuilds,
    })
}
