//! MPI backend for spatial domain decomposition (M9, `mpi` feature).
//!
//! Distributed-memory counterpart of [`crate::decomp`]. Each MPI rank owns a
//! local subset of atoms (those falling in its subdomain) plus a read-only ghost
//! halo imported from up to 26 neighboring ranks. [`MpiPairWorkspace`] filters
//! its halo at cutoff plus skin and reuses its neighbor list across evaluations.
//! The workspace and the full-halo reference use the same pair ownership:
//!
//! 1. **Forward exchange** — each rank sends positions as `f64` and particle
//!    identity as `u64`; received atoms become local ghosts.
//! 2. **Local force eval** — a neighbor list over owned + ghosts (using the
//!    global box for minimum-image); each owned atom `i` evaluates pairs
//!    `(i, j)` with `gid(i) < gid(j)`. Force on the owned `i` is applied
//!    directly; force on a ghost `j` is accumulated into a ghost-force buffer.
//! 3. **Reverse exchange** — ghost-force buffers are sent back to the ghosts'
//!    owners, which sum them into their owned forces (Newton's third law across
//!    rank boundaries).
//! 4. **All-reduce** — potential energy and virial are summed across ranks.
//!
//! The result equals the serial half-list evaluation up to floating-point
//! summation order: each pair is evaluated once (by the rank owning the
//! lower-gid atom) and each atom's force is accumulated exactly once. Verified
//! by `tests/mpi_decomp.rs` under `mpiexec -n N` at ~1e-9 agreement.
//!
//! Point-to-point exchanges visit peers in ascending rank order so matching
//! exchanges can complete in sequence.

#![cfg(feature = "mpi")]

use crate::decomp::{DomainDecomposition, RankGrid};
use crate::neighbor::NeighborList;
use crate::potential::PairPotential;
use crate::system::System;
use crate::vec3::Vec3;
use mpi::collective::SystemOperation;
use mpi::traits::*;

mod halo;
pub use halo::{MpiPairEvaluation, MpiPairWorkspace};

/// Per-rank owned-atom data: a local [`System`] (carrying the *global* box so
/// minimum-image is correct) plus the global id of each owned atom.
pub struct OwnedAtoms {
    pub system: System,
    pub gids: Vec<u64>,
}

/// The 26 distinct neighbor ranks of `rank` in the grid (periodic, excluding
/// self), in ascending order.
fn neighbor_ranks(grid: RankGrid, rank: usize) -> Vec<usize> {
    let cell = grid.cell_of(rank);
    let [x, y, z] = std::array::from_fn(|axis| {
        let i = cell[axis];
        let n = grid.nr[axis];
        [(i + n - 1) % n, i, (i + 1) % n]
    });
    let mut set = Vec::new();
    for jx in x {
        for jy in y {
            for jz in z {
                let r = grid.rank_of([jx, jy, jz]);
                if r != rank {
                    set.push(r);
                }
            }
        }
    }
    set.sort_unstable();
    set.dedup();
    set
}

/// Exchange a typed buffer with each neighbor (one value per neighbor). For each
/// neighbor `nb`: if `nb > rank`, send then receive; else receive then send.
/// Returns the received buffers in the same order as `neighbors`.
fn exchange_with_neighbors<C: Communicator, T: Equivalence + Clone>(
    world: &C,
    rank: usize,
    neighbors: &[usize],
    send_bufs: &[&[T]],
) -> Vec<Vec<T>> {
    let mut received: Vec<Option<Vec<T>>> = (0..neighbors.len()).map(|_| None).collect();
    for (idx, &nb) in neighbors.iter().enumerate() {
        let dest = world.process_at_rank(nb as mpi::Rank);
        if nb > rank {
            dest.send(send_bufs[idx]);
            let (msg, _) = world.process_at_rank(nb as mpi::Rank).receive_vec::<T>();
            received[idx] = Some(msg);
        } else {
            let (msg, _) = world.process_at_rank(nb as mpi::Rank).receive_vec::<T>();
            // Received first; now send.
            dest.send(send_bufs[idx]);
            received[idx] = Some(msg);
        }
    }
    received
        .into_iter()
        .map(|o| o.unwrap_or_default())
        .collect()
}

/// Identity records store the global ID and species as two integer words.
fn pack_identity(owned: &OwnedAtoms) -> Vec<u64> {
    assert_eq!(owned.gids.len(), owned.system.n());
    owned
        .gids
        .iter()
        .zip(&owned.system.species)
        .flat_map(|(&gid, &species)| [gid, u64::from(species)])
        .collect()
}

/// Run the full-halo reference pair evaluation across all MPI ranks.
///
/// `owned` is this rank's owned atoms (with the global box). Returns the owned
/// forces (3 per owned atom, in `owned.gids` order), the global potential
/// energy, and the global scalar virial — all identical to the serial
/// half-list evaluation.
pub fn mpi_decomposed_pair_compute<C: Communicator, P: PairPotential>(
    world: &C,
    decomp: &DomainDecomposition,
    potential: &P,
    owned: &OwnedAtoms,
) -> (Vec<f64>, f64, f64) {
    let rank = world.rank() as usize;
    let grid = decomp.grid();
    let neighbors = neighbor_ranks(grid, rank);
    let n_owned = owned.system.n();

    // --- Forward exchange: send owned atoms to each neighbor, receive ghosts. ---
    let send_positions = vec![owned.system.positions_raw(); neighbors.len()];
    let identity = pack_identity(owned);
    let send_ids = vec![identity.as_slice(); neighbors.len()];
    let ghost_positions = exchange_with_neighbors(world, rank, &neighbors, &send_positions);
    let ghost_ids = exchange_with_neighbors(world, rank, &neighbors, &send_ids);

    // Unpack ghosts. Each ghost batch is stored with its source neighbor index
    // so the reverse exchange can route forces back.
    struct GhostBatch {
        gids: Vec<u64>,
        positions: Vec<f64>,
        species: Vec<u32>,
    }
    let mut ghosts: Vec<GhostBatch> = Vec::new();
    for (positions, identity) in ghost_positions.into_iter().zip(ghost_ids) {
        let (records, remainder) = identity.as_chunks::<2>();
        assert!(remainder.is_empty());
        let ng = records.len();
        assert_eq!(positions.len(), 3 * ng);
        let mut gids = Vec::with_capacity(ng);
        let mut species = Vec::with_capacity(ng);
        for &[gid, kind] in records {
            gids.push(gid);
            species.push(u32::try_from(kind).expect("MPI species word exceeds u32"));
        }
        ghosts.push(GhostBatch {
            gids,
            positions,
            species,
        });
    }

    // --- Build the local view: owned atoms first, then ghosts. ---
    let n_ghost: usize = ghosts.iter().map(|g| g.gids.len()).sum();
    let local_n = n_owned + n_ghost;
    let mut sub = System::new(owned.system.box_size);
    sub.resize(local_n);
    let mut local_gids = Vec::with_capacity(local_n);
    for i in 0..n_owned {
        sub.set_pos(i, owned.system.pos(i));
        sub.masses[i] = owned.system.masses[i];
        sub.species[i] = owned.system.species[i];
        sub.charges[i] = owned.system.charges[i];
        local_gids.push(owned.gids[i]);
    }
    let mut ghost_offset = n_owned;
    let mut ghost_ranges = Vec::with_capacity(ghosts.len());
    for gb in &ghosts {
        let start = ghost_offset;
        for (k, &gid) in gb.gids.iter().enumerate() {
            let local = ghost_offset;
            sub.set_pos(
                local,
                Vec3::new(
                    gb.positions[3 * k],
                    gb.positions[3 * k + 1],
                    gb.positions[3 * k + 2],
                ),
            );
            sub.species[local] = gb.species[k];
            local_gids.push(gid);
            ghost_offset += 1;
        }
        ghost_ranges.push(3 * start..3 * ghost_offset);
    }

    // --- Local neighbor list over owned + ghosts (global box for min-image). ---
    let mut nl = NeighborList::new(decomp.cutoff());
    nl.build(&sub);
    let (pe, w) = accumulate_local_pairs(&mut sub, &local_gids, n_owned, &nl, potential);

    // --- Reverse exchange: send ghost forces to owners, receive our owned
    //     atoms' force contributions from each neighbor. ---
    let rev_send: Vec<&[f64]> = ghost_ranges.into_iter().map(|r| &sub.forces[r]).collect();
    let rev_recv = exchange_with_neighbors::<C, f64>(world, rank, &neighbors, &rev_send);
    // Each neighbor's received buffer has 3 * n_owned entries (the forces for the
    // owned atoms we sent them as ghosts), in the order we packed them.
    let mut owned_forces = sub.forces;
    owned_forces.truncate(3 * n_owned);
    for frecv in &rev_recv {
        for (f, contribution) in owned_forces.iter_mut().zip(frecv) {
            *f += contribution;
        }
    }

    // --- All-reduce energy and virial. ---
    let mut pe_global = 0.0f64;
    let mut w_global = 0.0f64;
    world.all_reduce_into(&pe, &mut pe_global, SystemOperation::sum());
    world.all_reduce_into(&w, &mut w_global, SystemOperation::sum());

    (owned_forces, pe_global, w_global)
}

/// A pair is evaluated by the owner of its lower-ID atom. Owned and ghost
/// forces share one buffer with the owned atoms first.
fn accumulate_local_pairs<P: PairPotential>(
    local: &mut System,
    gids: &[u64],
    n_owned: usize,
    neighbors: &NeighborList,
    potential: &P,
) -> (f64, f64) {
    let cutoff2 = potential.cutoff2();
    let mut energy = 0.0;
    let mut virial = 0.0;
    for &(a, b) in neighbors.pairs() {
        let (i, j) = match gids[a].cmp(&gids[b]) {
            std::cmp::Ordering::Less => (a, b),
            std::cmp::Ordering::Greater => (b, a),
            std::cmp::Ordering::Equal => continue,
        };
        if i >= n_owned {
            continue;
        }
        let displacement = local.box_size.min_image(local.pos(i) - local.pos(j));
        let r2 = displacement.norm2();
        if r2 >= cutoff2 || r2 < 1e-14 {
            continue;
        }
        let (u, f_over_r) = potential.energy_force(r2, local.species[i], local.species[j]);
        let force = displacement * f_over_r;
        local.add_force(i, force);
        local.add_force(j, -force);
        energy += u;
        virial += displacement.dot(force);
    }
    (energy, virial)
}
