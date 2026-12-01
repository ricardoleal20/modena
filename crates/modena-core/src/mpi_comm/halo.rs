use super::{accumulate_local_pairs, neighbor_ranks, OwnedAtoms};
use crate::decomp::{DomainDecomposition, RankGrid};
use crate::error::{ModenaError, Result};
use crate::mpi_profile::{elapsed, start, MpiPhaseTimings};
use crate::neighbor::NeighborList;
use crate::potential::PairPotential;
use crate::system::{SimBox, System};
use crate::vec3::Vec3;
use mpi::collective::SystemOperation;
use mpi::point_to_point::{send_receive, send_receive_into};
use mpi::traits::*;
use std::collections::HashSet;

const BOUNDARY_MARGIN: f64 = 8.0 * f64::EPSILON;

/// A rank's pair forces, global scalars, and rank-local communication counters.
pub struct MpiPairEvaluation {
    /// Three force components per owned atom, in input order.
    pub forces: Vec<f64>,
    pub potential: f64,
    pub virial: f64,
    /// Forward records sent to peers, counting an atom once per recipient.
    pub halo_sent_atoms: usize,
    /// Forward records received from peers.
    pub halo_received_atoms: usize,
    /// Bytes sent in forward counts, identities and positions, and reverse
    /// forces. MPI message envelopes and collective reductions are excluded.
    pub wire_bytes_sent: u64,
    /// Neighbor-list rebuilds on this rank during this evaluation.
    pub neighbor_rebuilds: usize,
}

/// Reusable workspace for a single-shell halo in a fixed periodic decomposition.
///
/// Each rank stores its owned and incoming halo positions, species, and IDs.
/// Exchange refreshes membership and positions each call. The neighbor list is
/// reused when those records keep their order and stay within the Verlet skin.
pub struct MpiPairWorkspace {
    grid: RankGrid,
    rank_count: usize,
    box_size: SimBox,
    radius2: f64,
    rank: Option<usize>,
    peers: Vec<PeerHalo>,
    owned_positions: Vec<Vec3>,
    seen_ids: HashSet<u64>,
    n_owned: usize,
    local: System,
    gids: Vec<u64>,
    neighbors: NeighborList,
    pair_policy: Option<(f64, usize)>,
}

impl MpiPairWorkspace {
    /// Build a workspace with a finite nonnegative skin. Every subdomain edge
    /// must fit the decomposition cutoff plus skin for a one-shell halo.
    /// Axes with four or more ranks also need room for boundary roundoff.
    pub fn new(decomp: &DomainDecomposition, skin: f64) -> Result<Self> {
        let grid = decomp.grid();
        let box_size = decomp.box_size();
        let cutoff = decomp.cutoff();
        let neighbors = NeighborList::with_pair_scales(cutoff, skin, &[])?;
        let radius = cutoff + skin;
        let radius2 = radius * radius;
        let rank_count = grid
            .nr
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .filter(|&n| n > 0 && n <= mpi::Rank::MAX as usize)
            .ok_or_else(|| ModenaError::Config("invalid MPI rank grid size".into()))?;
        if !radius2.is_finite() || radius2 == 0.0 {
            return Err(ModenaError::Config(
                "invalid squared MPI halo radius".into(),
            ));
        }
        for (axis, (&length, &splits)) in box_size.size.0.iter().zip(&grid.nr).enumerate() {
            let edge = length / splits as f64;
            // Ownership and minimum-image distance round independently at
            // cell boundaries. Leave room so pairs across skipped cells stay
            // out of range. With up to three cells, every cell on this axis
            // is already in the periodic one-shell stencil.
            let usable_edge = if splits > 3 {
                edge - BOUNDARY_MARGIN * length
            } else {
                edge
            };
            if !edge.is_finite() || usable_edge < radius {
                return Err(ModenaError::Config(format!(
                    "MPI usable subdomain edge {axis} ({usable_edge}) must fit cutoff plus skin ({radius})"
                )));
            }
        }
        Ok(Self {
            grid,
            rank_count,
            box_size,
            radius2,
            rank: None,
            peers: Vec::new(),
            owned_positions: Vec::new(),
            seen_ids: HashSet::new(),
            n_owned: 0,
            local: System::new(box_size),
            gids: Vec::new(),
            neighbors,
            pair_policy: None,
        })
    }

    /// Collectively compute owned forces and global potential energy and virial.
    ///
    /// Call on every rank of an intra-communicator with the same decomposition,
    /// skin and pair potential.
    /// Each rank supplies only the atoms currently assigned to it, in any
    /// order, with a globally unique ID per atom. Duplicate IDs visible on the
    /// same rank are rejected collectively. The potential must be symmetric
    /// in the two species and fit the decomposition cutoff.
    pub fn evaluate<C: Communicator, P: PairPotential>(
        &mut self,
        world: &C,
        decomp: &DomainDecomposition,
        potential: &P,
        owned: &OwnedAtoms,
    ) -> Result<MpiPairEvaluation> {
        self.evaluate_impl::<false, C, P>(world, decomp, potential, owned)
            .map(|(evaluation, _)| evaluation)
    }

    /// Compute the same forces as [`Self::evaluate`], with local phase timings.
    ///
    /// Timings are seconds on this rank, including waits inside blocking MPI
    /// calls. No profiling collectives or barriers are added. Aggregate only
    /// after the timed loop; maxima of separate phases need not share a rank.
    /// The normal [`Self::evaluate`] path does not read the profiling clock.
    pub fn evaluate_profiled<C: Communicator, P: PairPotential>(
        &mut self,
        world: &C,
        decomp: &DomainDecomposition,
        potential: &P,
        owned: &OwnedAtoms,
    ) -> Result<(MpiPairEvaluation, MpiPhaseTimings)> {
        self.evaluate_impl::<true, C, P>(world, decomp, potential, owned)
    }

    fn evaluate_impl<const PROFILE: bool, C: Communicator, P: PairPotential>(
        &mut self,
        world: &C,
        decomp: &DomainDecomposition,
        potential: &P,
        owned: &OwnedAtoms,
    ) -> Result<(MpiPairEvaluation, MpiPhaseTimings)> {
        let total_start = start::<PROFILE>();
        let mut timings = MpiPhaseTimings::default();
        if world.test_inter() {
            return Err(ModenaError::Config(
                "MPI pair workspace requires an intra-communicator".into(),
            ));
        }
        let pair_policy =
            self.validate_inputs::<PROFILE, C, P>(world, decomp, potential, owned, &mut timings)?;
        let halo_start = start::<PROFILE>();
        let rank = world.rank() as usize;
        let rank_changed = self.rank != Some(rank);
        if rank_changed {
            self.peers = neighbor_ranks(self.grid, rank)
                .into_iter()
                .map(|peer| PeerHalo::new(peer, self.grid, self.box_size))
                .collect();
            self.rank = Some(rank);
        }
        timings.halo_local += elapsed(halo_start);

        let n_owned = owned.gids.len();
        let mut membership_changed = rank_changed || self.n_owned != n_owned;
        let mut halo_sent = 0;
        let mut halo_received = 0;
        for peer in &mut self.peers {
            let old_count = peer.received_count();
            peer.forward::<PROFILE, C>(
                world,
                owned,
                &self.owned_positions,
                self.radius2,
                &mut timings,
            );
            membership_changed |= old_count != peer.received_count();
            halo_sent += peer.send_indices.len();
            halo_received += peer.received_count();
        }
        let halo_start = start::<PROFILE>();
        self.n_owned = n_owned;
        let layout_changed = self.update_local_view(owned) || membership_changed;
        let policy_changed = self.pair_policy != Some(pair_policy);
        self.pair_policy = Some(pair_policy);
        let before = self.neighbors.rebuild_count();
        // The forward payload may expose duplicate IDs from different owners.
        // Complete the reverse exchange even when only this rank saw the error.
        let unique = self.gids[n_owned..]
            .iter()
            .all(|&gid| self.seen_ids.insert(gid));
        timings.halo_local += elapsed(halo_start);
        let (potential_local, virial_local) = if unique {
            let neighbor_start = start::<PROFILE>();
            if self.local.n() != 0 && (layout_changed || policy_changed) {
                self.neighbors.force_rebuild(&self.local);
            } else {
                self.neighbors.build(&self.local);
            }
            let neighbor_seconds = elapsed(neighbor_start);
            // The build call includes its displacement/cache check. Classify
            // by actual rebuilding, without changing neighbor-list behavior.
            if self.neighbors.rebuild_count() != before {
                timings.neighbor_rebuild += neighbor_seconds;
            } else {
                timings.neighbor_check += neighbor_seconds;
            }
            let forces_start = start::<PROFILE>();
            let pair_result = accumulate_local_pairs(
                &mut self.local,
                &self.gids,
                n_owned,
                &self.neighbors,
                potential,
            );
            timings.forces += elapsed(forces_start);
            pair_result
        } else {
            // This layout was not committed to the neighbor list.
            self.pair_policy = None;
            (0.0, 0.0)
        };

        let mut offset = 3 * n_owned;
        for peer in &mut self.peers {
            let end = offset + peer.recv_positions.len();
            peer.reverse::<PROFILE, C>(world, &mut self.local.forces, offset..end, &mut timings);
            offset = end;
        }

        let local = [potential_local, virial_local, f64::from(!unique)];
        let mut global = local;
        let reduction_start = start::<PROFILE>();
        world.all_reduce_into(&local, &mut global, SystemOperation::sum());
        timings.reductions_mpi += elapsed(reduction_start);
        if global[2] != 0.0 {
            return Err(ModenaError::Config("duplicate MPI atom ID in halo".into()));
        }

        let count_bytes = (self.peers.len() * size_of::<mpi::Count>()) as u64;
        let forward_bytes = halo_sent as u64 * (3 * size_of::<f64>() + 2 * size_of::<u64>()) as u64;
        let reverse_bytes = halo_received as u64 * (3 * size_of::<f64>()) as u64;
        let halo_start = start::<PROFILE>();
        let forces = self.local.forces[..3 * n_owned].to_vec();
        timings.halo_local += elapsed(halo_start);
        let evaluation = MpiPairEvaluation {
            forces,
            potential: global[0],
            virial: global[1],
            halo_sent_atoms: halo_sent,
            halo_received_atoms: halo_received,
            wire_bytes_sent: count_bytes + forward_bytes + reverse_bytes,
            neighbor_rebuilds: self.neighbors.rebuild_count() - before,
        };
        timings.finish(elapsed(total_start));
        Ok((evaluation, timings))
    }

    fn validate_inputs<const PROFILE: bool, C: Communicator, P: PairPotential>(
        &mut self,
        world: &C,
        decomp: &DomainDecomposition,
        potential: &P,
        owned: &OwnedAtoms,
        timings: &mut MpiPhaseTimings,
    ) -> Result<(f64, usize)> {
        let cutoff = potential.cutoff();
        let cutoff2 = potential.cutoff2();
        let n_types = potential.n_types();
        let rank = world.rank() as usize;
        let decomposition_matches = world.size() as usize == self.rank_count
            && self.grid == decomp.grid()
            && self.box_size == decomp.box_size()
            && self.neighbors.cutoff() == decomp.cutoff();
        let potential_fits = cutoff.is_finite()
            && cutoff > 0.0
            && cutoff <= self.neighbors.cutoff()
            && cutoff2.is_finite()
            && cutoff2 > 0.0
            && cutoff2 <= self.neighbors.cutoff().powi(2)
            && n_types != 0;
        let n_owned = owned.system.n();
        // Positions form the widest typed message (3 words per atom).
        let shape_matches = n_owned <= mpi::Count::MAX as usize / 3
            && owned.system.box_size == self.box_size
            && owned.gids.len() == n_owned
            && owned.system.positions.len() == 3 * n_owned
            && owned.system.species.len() == n_owned;
        self.owned_positions.clear();
        self.seen_ids.clear();
        let local_valid = decomposition_matches
            && potential_fits
            && shape_matches
            && owned.system.species.iter().all(|&s| (s as usize) < n_types)
            && owned.gids.iter().all(|&gid| self.seen_ids.insert(gid))
            && owned
                .system
                .positions
                .as_chunks::<3>()
                .0
                .iter()
                .all(|&xyz| {
                    let position = Vec3(xyz);
                    let wrapped = self.box_size.wrap(position);
                    if !wrapped.0.iter().all(|x| x.is_finite()) || decomp.owner_of(position) != rank
                    {
                        return false;
                    }
                    self.owned_positions.push(wrapped);
                    true
                });

        // Reducing both a configuration word and its complement gives min
        // and max in one collective. Every rank takes the same error path
        // before posting any peer messages.
        let [nx, ny, nz] = self.grid.nr.map(|n| n as u64);
        let [lx, ly, lz] = self.box_size.size.0.map(f64::to_bits);
        let configuration = [
            u64::from(local_valid),
            nx,
            ny,
            nz,
            lx,
            ly,
            lz,
            self.neighbors.cutoff().to_bits(),
            self.neighbors.skin().to_bits(),
            cutoff.to_bits(),
            cutoff2.to_bits(),
            n_types as u64,
        ];
        let local = configuration.map(|value| [value, !value]);
        let mut global = local;
        let reduction_start = start::<PROFILE>();
        world.all_reduce_into(
            local.as_flattened(),
            global.as_flattened_mut(),
            SystemOperation::min(),
        );
        timings.reductions_mpi += elapsed(reduction_start);
        if global[0][0] == 0
            || global
                .iter()
                .any(|&[min, max_complement]| min != !max_complement)
        {
            return Err(ModenaError::Config(
                "MPI pair workspace requires consistent configuration and valid owned atoms on all ranks".into(),
            ));
        }
        Ok((cutoff2, n_types))
    }

    fn update_local_view(&mut self, owned: &OwnedAtoms) -> bool {
        let n_owned = owned.gids.len();
        let total = n_owned
            + self
                .peers
                .iter()
                .map(PeerHalo::received_count)
                .sum::<usize>();
        let mut changed = self.local.n() != total;
        if changed {
            self.local.resize(total);
            self.gids.resize(total, 0);
        }
        for (i, &p) in self.owned_positions.iter().enumerate() {
            self.local.set_pos(i, p);
        }
        changed |= self.gids[..n_owned] != owned.gids
            || self.local.species[..n_owned] != owned.system.species;
        self.gids[..n_owned].copy_from_slice(&owned.gids);
        self.local.species[..n_owned].copy_from_slice(&owned.system.species);

        let mut offset = n_owned;
        for peer in &self.peers {
            let end = offset + peer.received_count();
            self.local.positions[3 * offset..3 * end].copy_from_slice(&peer.recv_positions);
            for (i, &[gid, species]) in peer.recv_ids.as_chunks::<2>().0.iter().enumerate() {
                let i = offset + i;
                let species = species as u32;
                changed |= self.gids[i] != gid || self.local.species[i] != species;
                self.gids[i] = gid;
                self.local.species[i] = species;
            }
            offset = end;
        }
        self.local.zero_forces();
        changed
    }
}

/// Bounds of a recipient's primary-image subdomain.
struct PeriodicSubdomain {
    lower: [f64; 3],
    upper: [f64; 3],
    lengths: [f64; 3],
}

impl PeriodicSubdomain {
    fn new(rank: usize, grid: RankGrid, box_size: SimBox) -> Self {
        let lengths = box_size.size.0;
        let cell = grid.cell_of(rank);
        let edge: [f64; 3] = std::array::from_fn(|i| lengths[i] / grid.nr[i] as f64);
        Self {
            lower: std::array::from_fn(|i| cell[i] as f64 * edge[i]),
            upper: std::array::from_fn(|i| {
                if cell[i] + 1 == grid.nr[i] {
                    lengths[i]
                } else {
                    (cell[i] + 1) as f64 * edge[i]
                }
            }),
            lengths,
        }
    }

    fn distance2(&self, wrapped: Vec3) -> f64 {
        let mut distance2 = 0.0;
        for (i, x) in wrapped.0.into_iter().enumerate() {
            let lo = self.lower[i];
            let hi = self.upper[i];
            let length = self.lengths[i];
            let distance = if x < lo {
                (lo - x).min(x + (length - hi))
            } else if x > hi {
                (x - hi).min((length - x) + lo)
            } else {
                0.0
            };
            // Round conservatively near a domain boundary or the halo radius.
            let conservative = (distance - BOUNDARY_MARGIN * length).max(0.0);
            distance2 += conservative * conservative;
        }
        distance2
    }
}

struct PeerHalo {
    rank: mpi::Rank,
    bounds: PeriodicSubdomain,
    send_indices: Vec<usize>,
    send_positions: Vec<f64>,
    send_ids: Vec<u64>,
    recv_positions: Vec<f64>,
    recv_ids: Vec<u64>,
    recv_forces: Vec<f64>,
}

impl PeerHalo {
    fn new(rank: usize, grid: RankGrid, box_size: SimBox) -> Self {
        Self {
            rank: rank as mpi::Rank,
            bounds: PeriodicSubdomain::new(rank, grid, box_size),
            send_indices: Vec::new(),
            send_positions: Vec::new(),
            send_ids: Vec::new(),
            recv_positions: Vec::new(),
            recv_ids: Vec::new(),
            recv_forces: Vec::new(),
        }
    }

    fn received_count(&self) -> usize {
        self.recv_positions.len() / 3
    }

    fn forward<const PROFILE: bool, C: Communicator>(
        &mut self,
        world: &C,
        owned: &OwnedAtoms,
        owned_positions: &[Vec3],
        radius2: f64,
        timings: &mut MpiPhaseTimings,
    ) {
        let halo_start = start::<PROFILE>();
        self.send_indices.clear();
        self.send_positions.clear();
        self.send_ids.clear();
        for (i, &p) in owned_positions.iter().enumerate() {
            if self.bounds.distance2(p) <= radius2 {
                self.send_indices.push(i);
                self.send_positions.extend_from_slice(&p.0);
                self.send_ids
                    .extend([owned.gids[i], u64::from(owned.system.species[i])]);
            }
        }
        // Ascending peer order is symmetric: the lowest rank with a pending
        // exchange is next on the list of its first unfinished peer.
        let peer = world.process_at_rank(self.rank);
        let n_send = self.send_indices.len() as mpi::Count;
        timings.halo_local += elapsed(halo_start);
        let communication_start = start::<PROFILE>();
        let (n_recv, _) = send_receive::<mpi::Count, _, _, _>(&n_send, &peer, &peer);
        timings.halo_forward_mpi += elapsed(communication_start);
        let halo_start = start::<PROFILE>();
        let n_recv = n_recv as usize;
        self.recv_positions.resize(3 * n_recv, 0.0);
        self.recv_ids.resize(2 * n_recv, 0);
        timings.halo_local += elapsed(halo_start);
        if n_send != 0 || n_recv != 0 {
            let communication_start = start::<PROFILE>();
            send_receive_into(
                &self.send_positions[..],
                &peer,
                &mut self.recv_positions[..],
                &peer,
            );
            send_receive_into(&self.send_ids[..], &peer, &mut self.recv_ids[..], &peer);
            timings.halo_forward_mpi += elapsed(communication_start);
        }
    }

    fn reverse<const PROFILE: bool, C: Communicator>(
        &mut self,
        world: &C,
        forces: &mut [f64],
        ghost_range: std::ops::Range<usize>,
        timings: &mut MpiPhaseTimings,
    ) {
        let halo_start = start::<PROFILE>();
        self.recv_forces.resize(3 * self.send_indices.len(), 0.0);
        timings.halo_local += elapsed(halo_start);
        if !ghost_range.is_empty() || !self.recv_forces.is_empty() {
            let peer = world.process_at_rank(self.rank);
            let communication_start = start::<PROFILE>();
            send_receive_into(
                &forces[ghost_range],
                &peer,
                &mut self.recv_forces[..],
                &peer,
            );
            timings.halo_reverse_mpi += elapsed(communication_start);
        }
        let halo_start = start::<PROFILE>();
        for (&index, force) in self
            .send_indices
            .iter()
            .zip(self.recv_forces.as_chunks::<3>().0)
        {
            for (f, contribution) in forces[3 * index..3 * index + 3].iter_mut().zip(force) {
                *f += contribution;
            }
        }
        timings.halo_local += elapsed(halo_start);
    }
}
