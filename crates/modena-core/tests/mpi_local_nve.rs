#![cfg(feature = "mpi")]

use modena_core::{
    decomp::{DomainDecomposition, RankGrid},
    force_model::{ForceModel, PairForceModel, Virial},
    integrator::{Integrator, VelocityVerlet},
    mpi_comm::OwnedAtoms,
    mpi_local::MpiLocalNve,
    neighbor::NeighborList,
    potential::{LennardJones, LjTypeParams, MixingRule},
    system::{SimBox, System},
    vec3::Vec3,
};
use mpi::collective::SystemOperation;
use mpi::traits::*;

fn potential() -> LennardJones {
    LennardJones::from_types(
        &[
            LjTypeParams {
                sigma: 1.0,
                epsilon: 0.3,
            },
            LjTypeParams {
                sigma: 0.92,
                epsilon: 0.21,
            },
        ],
        MixingRule::LorentzBerthelot,
        &[],
        2.2,
    )
    .unwrap()
}

fn initial() -> (System, Vec<u64>) {
    let mut sys = System::new(SimBox::from_array([16.0, 16.0, 12.0]));
    let positions = [
        [7.999, 7.999, 2.0],
        [15.998, 12.0, 5.0],
        [1.25, 12.0, 5.0],
        [3.0, 4.0, 2.0],
        [4.4, 4.0, 2.0],
        [7.1, 7.1, 2.0],
        [8.9, 9.1, 2.0],
    ];
    sys.resize(positions.len());
    for (i, position) in positions.into_iter().enumerate() {
        sys.set_pos(i, Vec3(position));
        sys.masses[i] = 1.0 + 0.1 * i as f64;
        sys.charges[i] = (-1.0_f64).powi(i as i32) * 0.025;
        sys.species[i] = (i % 2) as u32;
    }
    sys.set_vel(0, Vec3::new(0.52, 0.45, 0.0));
    sys.set_vel(1, Vec3::new(0.5, 0.0, 0.0));
    (
        sys,
        vec![
            u64::MAX,
            (1 << 53) + 1,
            1 << 53,
            100,
            102,
            101,
            u64::MAX - 1,
        ],
    )
}

fn owned_from(
    global: &System,
    gids: &[u64],
    decomp: &DomainDecomposition,
    rank: usize,
) -> OwnedAtoms {
    let indices = decomp.owned(global, rank);
    let mut system = System::new(global.box_size);
    system.resize(indices.len());
    let mut local_gids = Vec::new();
    for (local, original) in indices.into_iter().enumerate() {
        local_gids.push(gids[original]);
        system.set_pos(local, global.pos(original));
        system.set_vel(local, global.vel(original));
        system.masses[local] = global.masses[original];
        system.charges[local] = global.charges[original];
        system.species[local] = global.species[original];
        system.elements[local] = "Ar".into();
        system.atomic_numbers[local] = 18;
    }
    OwnedAtoms {
        system,
        gids: local_gids,
    }
}

fn assert_all(world: &impl Communicator, local: bool, message: &str) {
    let mut all = 0i32;
    world.all_reduce_into(&i32::from(local), &mut all, SystemOperation::min());
    assert_eq!(all, 1, "{message}");
}

fn close(left: f64, right: f64) -> bool {
    (left - right).abs() <= 1e-9 * left.abs().max(right.abs()).max(1.0)
}

#[test]
fn local_nve_matches_serial_through_rank_and_periodic_crossings() {
    let universe = mpi::initialize().unwrap();
    let world = universe.world();
    let rank = world.rank() as usize;
    let ranks = match world.size() {
        2 => [2, 1, 1],
        4 => [2, 2, 1],
        _ => {
            eprintln!("run with two or four real MPI ranks");
            return;
        }
    };
    let (mut serial, gids) = initial();
    let oracle_decomp =
        DomainDecomposition::new(serial.box_size, 2.2, RankGrid { nr: ranks }).unwrap();
    let decomp = DomainDecomposition::new(serial.box_size, 2.2, RankGrid { nr: ranks }).unwrap();
    let owned = owned_from(&serial, &gids, &decomp, rank);
    let mut empty_ranks = 0i32;
    world.all_reduce_into(
        &i32::from(owned.system.n() == 0),
        &mut empty_ranks,
        SystemOperation::sum(),
    );
    if world.size() == 4 {
        assert!(empty_ranks > 0);
    }
    let mut run = MpiLocalNve::new(&world, decomp, potential(), owned, 0.01, 0.35).unwrap();
    let model = PairForceModel::new(potential());
    let mut neighbors = NeighborList::with_skin(2.2, 0.35);
    model
        .compute(&mut serial, &mut Virial::default(), &mut neighbors)
        .unwrap();
    let mass: f64 = serial.masses.iter().sum();
    let mut integrator = VelocityVerlet::new();
    let mut migrations = 0;
    for step in 1..=64 {
        let expected = integrator
            .step(&mut serial, &model, &mut neighbors, 0.01)
            .unwrap();
        let measured = run.step(&world).unwrap();
        let current = run.owned().unwrap();
        assert_all(
            &world,
            measured.step == step
                && close(measured.potential, expected.potential)
                && close(measured.kinetic, expected.kinetic)
                && close(measured.virial, expected.virial)
                && close(measured.mass, mass),
            "global MPI diagnostics differ from serial",
        );
        let expected_local = owned_from(&serial, &gids, &oracle_decomp, rank);
        let mut correct = expected_local.gids.len() == current.gids.len()
            && current.gids.windows(2).all(|pair| pair[0] < pair[1])
            && current
                .system
                .atomic_numbers
                .iter()
                .all(|&number| number == 0)
            && current.system.elements.iter().all(|element| element == "X");
        for (i, gid) in current.gids.iter().enumerate() {
            let k = gids.iter().position(|value| value == gid).unwrap();
            correct &= expected_local.gids.contains(gid)
                && current.system.species[i] == serial.species[k]
                && current.system.charges[i] == serial.charges[k]
                && current.system.masses[i] == serial.masses[k]
                && (0..3).all(|axis| {
                    close(current.system.force(i).0[axis], serial.force(k).0[axis])
                        && close(current.system.vel(i).0[axis], serial.vel(k).0[axis])
                        && close(current.system.pos(i).0[axis], serial.pos(k).0[axis])
                });
        }
        let mut momentum = Vec3::zero();
        for i in 0..serial.n() {
            momentum += serial.vel(i) * serial.masses[i];
        }
        correct &= (0..3).all(|axis| close(measured.momentum.0[axis], momentum.0[axis]));
        assert_all(
            &world,
            correct,
            "rank-local particle order, state or momentum differs",
        );
        migrations += measured.migrated_atoms;
        if step == 1 {
            assert!(
                measured.migrated_atoms >= 2,
                "expected face/corner and PBC crossing"
            );
        }
    }
    assert!(migrations >= 2);

    let decomp = DomainDecomposition::new(serial.box_size, 2.2, RankGrid { nr: ranks }).unwrap();
    let mut repeated = gids;
    repeated[0] = repeated[1];
    let duplicate = owned_from(&initial().0, &repeated, &decomp, rank);
    assert!(MpiLocalNve::new(&world, decomp, potential(), duplicate, 0.01, 0.35).is_err());

    let cell = SimBox::from_array([16.0, 16.0, 12.0]);
    let grid = RankGrid { nr: ranks };
    let decomp = DomainDecomposition::new(cell, 2.2, grid).unwrap();
    let mut system = System::new(cell);
    system.resize(1);
    let center = grid.cell_of(rank).map(|axis| axis as f64 + 0.5);
    system.set_pos(
        0,
        Vec3::new(center[0] * 8.0, center[1] * 16.0 / ranks[1] as f64, 6.0),
    );
    system.masses[0] = f64::MAX;
    let error = MpiLocalNve::new(
        &world,
        decomp,
        potential(),
        OwnedAtoms {
            system,
            gids: vec![rank as u64],
        },
        0.01,
        0.35,
    )
    .err()
    .expect("globally overflowing mass was accepted");
    assert!(
        error.to_string().contains("nonfinite global MPI"),
        "{error}"
    );

    if world.size() == 4 {
        let cell = SimBox::from_array([20.0, 8.0, 8.0]);
        let decomp = DomainDecomposition::new(cell, 2.2, RankGrid { nr: [4, 1, 1] }).unwrap();
        let mut system = System::new(cell);
        let mut gids = Vec::new();
        if rank == 0 {
            system.resize(1);
            system.set_pos(0, Vec3::new(1.0, 2.0, 2.0));
            system.set_vel(0, Vec3::new(12.0, 0.0, 0.0));
            gids.push(u64::MAX);
        }
        let mut jumped = MpiLocalNve::new(
            &world,
            decomp,
            potential(),
            OwnedAtoms { system, gids },
            1.0,
            0.35,
        )
        .unwrap();
        let measured = jumped.step(&world).unwrap();
        let local = jumped.owned().unwrap();
        assert_eq!(measured.migrated_atoms, 1);
        assert_all(
            &world,
            if rank == 2 {
                local.gids == [u64::MAX] && local.system.pos(0).0[0] == 13.0
            } else {
                local.gids.is_empty()
            },
            "direct multi-domain migration did not preserve identity",
        );
    }
    world.barrier();
}
