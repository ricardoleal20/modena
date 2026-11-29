//! Launch this test binary with `mpiexec -n 2` and `mpiexec -n 4`.
//! The collective test keeps all ranks in the same sequence of MPI calls.

#![cfg(feature = "mpi")]

use modena_core::{
    decomp::{DomainDecomposition, RankGrid},
    force_model::{ForceModel, PairForceModel, Virial},
    mpi_comm::{MpiPairEvaluation, MpiPairWorkspace, OwnedAtoms},
    neighbor::NeighborList,
    potential::{LennardJones, LjTypeParams, MixingRule, PairPotential},
    system::{SimBox, System},
    vec3::Vec3,
};
use mpi::collective::SystemOperation;
use mpi::traits::*;

const CUTOFF: f64 = 2.5;
const SKIN: f64 = 0.4;

fn typed_lj(cutoff: f64) -> LennardJones {
    LennardJones::from_types(
        &[
            LjTypeParams {
                sigma: 1.0,
                epsilon: 1.0,
            },
            LjTypeParams {
                sigma: 1.07,
                epsilon: 0.63,
            },
        ],
        MixingRule::LorentzBerthelot,
        &[],
        cutoff,
    )
    .unwrap()
}

fn owned_view(system: &System, ids: &[u64], indices: &[usize]) -> OwnedAtoms {
    let mut local = System::new(system.box_size);
    local.resize(indices.len());
    for (i, &g) in indices.iter().enumerate() {
        local.set_pos(i, system.pos(g));
        local.species[i] = system.species[g];
    }
    OwnedAtoms {
        system: local,
        gids: indices.iter().map(|&i| ids[i]).collect(),
    }
}

fn assert_serial_match(
    actual: &MpiPairEvaluation,
    system: &System,
    potential: &LennardJones,
    indices: &[usize],
) {
    let mut serial = system.clone();
    let mut virial = Virial::default();
    let expected = PairForceModel::new(potential.clone())
        .compute(
            &mut serial,
            &mut virial,
            &mut NeighborList::new(potential.cutoff()),
        )
        .unwrap();
    assert!((actual.potential - expected).abs() < 1e-10);
    assert!((actual.virial - virial.w).abs() < 1e-10);
    assert_eq!(actual.forces.len(), 3 * indices.len());
    let (forces, _) = actual.forces.as_chunks::<3>();
    for (&global, components) in indices.iter().zip(forces) {
        for (&force, serial_force) in components.iter().zip(serial.force(global).0) {
            assert!(
                (force - serial_force).abs() < 1e-10,
                "atom {global}: {force} != {serial_force}",
            );
        }
    }
}

#[test]
fn rejects_halo_radius_with_nonneighbor_rounding_at_cutoff() {
    let cell = SimBox::from_array([1.769, 1.0, 1.0]);
    let grid = RankGrid { nr: [14, 1, 1] };
    let cutoff = cell.size.0[0] / grid.nr[0] as f64;
    let decomp = DomainDecomposition::new(cell, cutoff, grid).unwrap();

    // The final primary-image cell is rank 13. Rounding can put an atom
    // just inside cutoff from rank 0 in rank 12 instead.
    let first = Vec3::zero();
    let second = Vec3::new(1.642642857142857, 0.0, 0.0);
    assert_eq!((decomp.owner_of(first), decomp.owner_of(second)), (0, 12));
    assert!(cell.min_image(first - second).norm2() < cutoff * cutoff);
    assert!(MpiPairWorkspace::new(&decomp, 0.0).is_err());

    let smaller = DomainDecomposition::new(cell, cutoff - 1e-10, grid).unwrap();
    assert!(MpiPairWorkspace::new(&smaller, 0.0).is_ok());

    let full_axis = DomainDecomposition::new(
        SimBox::from_array([3.0, 1.0, 1.0]),
        1.0,
        RankGrid { nr: [3, 1, 1] },
    )
    .unwrap();
    assert!(MpiPairWorkspace::new(&full_axis, 0.0).is_ok());
}

#[test]
fn persistent_halo_matches_serial_and_rebuilds_when_needed() {
    let universe = mpi::initialize().expect("MPI initialization failed");
    let world = universe.world();
    let size = world.size() as usize;
    let rank = world.rank() as usize;
    if size != 2 && size != 4 {
        eprintln!("launch with mpiexec -n 2 or -n 4 to exercise the MPI workspace");
        return;
    }

    let cell = SimBox::from_array([20.0, if size == 4 { 20.0 } else { 10.0 }, 12.0]);
    let grid = RankGrid {
        nr: [2, size / 2, 1],
    };
    let decomp = DomainDecomposition::new(cell, CUTOFF, grid).unwrap();
    let narrow =
        DomainDecomposition::new(SimBox::from_array([5.2, 20.0, 12.0]), CUTOFF, grid).unwrap();
    assert!(MpiPairWorkspace::new(&narrow, SKIN).is_err());
    assert!(MpiPairWorkspace::new(&decomp, f64::NAN).is_err());

    let mut system = System::new(cell);
    system.resize(7);
    let near_corner = if size == 4 { 0.65 } else { 4.0 };
    let far_corner = if size == 4 { 19.35 } else { 4.0 };
    for (i, position) in [
        [9.35, 4.0, 2.0], // Internal x face, low ID on rank 0.
        [10.65, 4.0, 2.0],
        [0.65, near_corner, 7.0], // Periodic x face or xy corner.
        [19.35, far_corner, 7.0],
        [4.5, 4.5, 9.0], // Interiors do not enter the halo.
        [14.5, 4.5, 9.0],
        [7.3, 7.3, 4.0], // Within the skin at each face, outside the diagonal halo.
    ]
    .into_iter()
    .enumerate()
    {
        system.set_pos(i, Vec3(position));
    }
    system.species.copy_from_slice(&[0, 1, 1, 0, 0, 1, 0]);
    let mut ids = [
        1 << 53,
        (1 << 53) + 1,
        u64::MAX - 1,
        u64::MAX,
        u64::MAX - 10,
        12,
        13,
    ];
    let potential = typed_lj(CUTOFF);
    let indices = decomp.owned(&system, rank);
    let mut workspace = MpiPairWorkspace::new(&decomp, SKIN).unwrap();
    let mut owned = owned_view(&system, &ids, &indices);
    let first = workspace
        .evaluate(&world, &decomp, &potential, &owned)
        .unwrap();
    assert_serial_match(&first, &system, &potential, &indices);
    let (sent, received) = if size == 4 {
        ([6, 0, 1, 3][rank], [2, 3, 4, 1][rank])
    } else {
        ([3, 2][rank], [2, 3][rank])
    };
    assert_eq!(
        (first.halo_sent_atoms, first.halo_received_atoms),
        (sent, received)
    );
    let atom_counts = [sent as u64, (indices.len() * (size - 1)) as u64];
    let mut global_counts = atom_counts;
    world.all_reduce_into(&atom_counts, &mut global_counts, SystemOperation::sum());
    assert!(global_counts[0] < global_counts[1]);
    let payload_bytes = (40 * sent + 24 * received + size_of::<mpi::Count>() * (size - 1)) as u64;
    assert_eq!(first.wire_bytes_sent, payload_bytes);
    assert_eq!(first.neighbor_rebuilds, 1);

    let refresh = |workspace: &mut MpiPairWorkspace, system: &System, ids: &[u64]| {
        let result = workspace
            .evaluate(
                &world,
                &decomp,
                &potential,
                &owned_view(system, ids, &indices),
            )
            .unwrap();
        assert_serial_match(&result, system, &potential, &indices);
        result
    };
    system.add_pos(1, Vec3::new(0.1, 0.0, 0.0));
    assert_eq!(refresh(&mut workspace, &system, &ids).neighbor_rebuilds, 0);
    system.add_pos(1, Vec3::new(0.25, 0.0, 0.0));
    let touches_face_pair = usize::from(rank == 0 || rank == size / 2);
    assert_eq!(
        refresh(&mut workspace, &system, &ids).neighbor_rebuilds,
        touches_face_pair
    );
    system.species[1] = 0;
    assert_eq!(
        refresh(&mut workspace, &system, &ids).neighbor_rebuilds,
        touches_face_pair
    );
    ids.swap(0, 4);
    assert_eq!(
        refresh(&mut workspace, &system, &ids).neighbor_rebuilds,
        touches_face_pair
    );

    // Replace a halo member in the same receive slot without changing the
    // receiver's particle coordinates or count.
    let interior = system.pos(4);
    system.set_pos(4, system.pos(6));
    system.set_pos(6, interior);
    let replaced = refresh(&mut workspace, &system, &ids);
    assert_eq!(replaced.halo_received_atoms, received);
    assert_eq!(
        replaced.neighbor_rebuilds,
        usize::from(size != 4 || rank != 3)
    );

    // A malformed rank must report an error collectively before any rank
    // starts exchanging payloads. A later valid call can reuse the workspace.
    if rank == 0 {
        owned.gids.pop();
    }
    assert!(
        workspace
            .evaluate(&world, &decomp, &potential, &owned)
            .is_err()
    );
    assert_eq!(refresh(&mut workspace, &system, &ids).neighbor_rebuilds, 0);

    let mut mismatched_workspace =
        MpiPairWorkspace::new(&decomp, if rank == 0 { 0.0 } else { SKIN }).unwrap();
    let owned = owned_view(&system, &ids, &indices);
    assert!(
        mismatched_workspace
            .evaluate(&world, &decomp, &potential, &owned)
            .is_err()
    );

    let mut duplicate_ids = ids;
    duplicate_ids[1] = ids[0];
    assert!(
        workspace
            .evaluate(
                &world,
                &decomp,
                &potential,
                &owned_view(&system, &duplicate_ids, &indices)
            )
            .is_err()
    );
    assert_eq!(
        refresh(&mut workspace, &system, &ids).neighbor_rebuilds,
        touches_face_pair
    );

    let shorter_range = typed_lj(1.5);
    let narrowed = workspace
        .evaluate(&world, &decomp, &shorter_range, &owned)
        .unwrap();
    assert_serial_match(&narrowed, &system, &shorter_range, &indices);
    assert_eq!(narrowed.neighbor_rebuilds, 1);
    world.barrier();
}
