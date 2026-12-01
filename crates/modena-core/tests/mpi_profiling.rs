//! Launch with `mpiexec -n 2` and `mpiexec -n 4` after building this test.
//! One test owns MPI initialization and every collective call, in fixed order.

#![cfg(feature = "mpi")]

use modena_core::{
    decomp::{DomainDecomposition, RankGrid},
    force_model::{ForceModel, PairForceModel, Virial},
    integrator::{Integrator, VelocityVerlet},
    mpi_comm::{MpiPairEvaluation, MpiPairWorkspace, OwnedAtoms},
    mpi_local::{MpiLocalNve, MpiLocalStep},
    mpi_profile::MpiPhaseTimings,
    neighbor::NeighborList,
    potential::{LennardJones, LjTypeParams, MixingRule},
    system::{SimBox, System},
    vec3::Vec3,
};
use mpi::{collective::SystemOperation, traits::*};

const CUTOFF: f64 = 2.2;
const SKIN: f64 = 0.35;
const DT: f64 = 0.01;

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
        CUTOFF,
    )
    .unwrap()
}

fn close(left: f64, right: f64) -> bool {
    (left - right).abs() <= 1e-9 * left.abs().max(right.abs()).max(1.0)
}

fn assert_all(world: &impl Communicator, valid: bool, message: &str) {
    let mut all = 0i32;
    world.all_reduce_into(&i32::from(valid), &mut all, SystemOperation::min());
    assert_eq!(all, 1, "{message}");
}

fn valid_timings(timing: MpiPhaseTimings, rebuilds: usize) -> bool {
    let phases = timing.phases();
    timing.total.is_finite()
        && timing.total >= 0.0
        && phases.iter().all(|value| value.is_finite() && *value >= 0.0)
        // Only allow floating-point summation rounding, not phase overlap.
        && phases.iter().sum::<f64>()
            <= timing.total + 64.0 * f64::EPSILON * timing.total.max(1.0)
        && (rebuilds != 0 || timing.neighbor_rebuild == 0.0)
        && (rebuilds == 0 || timing.neighbor_check == 0.0)
}

fn decomposition(system: &System, grid: RankGrid) -> DomainDecomposition {
    DomainDecomposition::new(system.box_size, CUTOFF, grid).unwrap()
}

fn owned_from(
    system: &System,
    gids: &[u64],
    decomp: &DomainDecomposition,
    rank: usize,
) -> OwnedAtoms {
    let indices = decomp.owned(system, rank);
    let mut local = System::new(system.box_size);
    local.resize(indices.len());
    for (i, &global) in indices.iter().enumerate() {
        local.set_pos(i, system.pos(global));
        local.set_vel(i, system.vel(global));
        local.masses[i] = system.masses[global];
        local.charges[i] = system.charges[global];
        local.species[i] = system.species[global];
    }
    OwnedAtoms {
        system: local,
        gids: indices.iter().map(|&i| gids[i]).collect(),
    }
}

fn same_pair(left: &MpiPairEvaluation, right: &MpiPairEvaluation) -> bool {
    left.halo_sent_atoms == right.halo_sent_atoms
        && left.halo_received_atoms == right.halo_received_atoms
        && left.wire_bytes_sent == right.wire_bytes_sent
        && left.neighbor_rebuilds == right.neighbor_rebuilds
        && close(left.potential, right.potential)
        && close(left.virial, right.virial)
        && left.forces.len() == right.forces.len()
        && left
            .forces
            .iter()
            .zip(&right.forces)
            .all(|(&a, &b)| close(a, b))
}

fn same_step(left: MpiLocalStep, right: MpiLocalStep) -> bool {
    left.step == right.step
        && left.migrated_atoms == right.migrated_atoms
        && left.halo_sent_atoms == right.halo_sent_atoms
        && left.halo_received_atoms == right.halo_received_atoms
        && left.wire_bytes_sent == right.wire_bytes_sent
        && left.neighbor_rebuilds == right.neighbor_rebuilds
        && close(left.potential, right.potential)
        && close(left.kinetic, right.kinetic)
        && close(left.virial, right.virial)
        && close(left.mass, right.mass)
        && (0..3).all(|axis| close(left.momentum.0[axis], right.momentum.0[axis]))
}

fn workspace_regression(world: &impl Communicator, grid: RankGrid) {
    let rank = world.rank() as usize;
    let axis = grid.nr.iter().position(|&n| n > 1).unwrap();
    let mut system = System::new(SimBox::cubic(20.0));
    system.resize(2);
    for (i, offset) in [-0.65, 0.65].into_iter().enumerate() {
        let mut position = [2.0; 3];
        position[axis] = 20.0 / grid.nr[axis] as f64 + offset;
        system.set_pos(i, Vec3(position));
        system.species[i] = i as u32;
    }
    let gids = [1 << 53, (1 << 53) + 1];
    let decomp = decomposition(&system, grid);
    let model = PairForceModel::new(potential());
    let mut plain = MpiPairWorkspace::new(&decomp, SKIN).unwrap();
    let mut profiled = MpiPairWorkspace::new(&decomp, SKIN).unwrap();
    let mut empty_ranks = 0i32;
    world.all_reduce_into(
        &i32::from(decomp.owned(&system, rank).is_empty()),
        &mut empty_ranks,
        SystemOperation::sum(),
    );
    assert_eq!(empty_ranks, world.size() - 2);

    // Initial build, exact cache hit, then a move beyond skin/2 without
    // changing ownership. Every result also checks the independent serial path.
    for (stage, shift) in [0.0, 0.0, 0.25].into_iter().enumerate() {
        let mut position = system.pos(1);
        position.0[axis] += shift;
        system.set_pos(1, position);
        let owned = owned_from(&system, &gids, &decomp, rank);
        let ordinary = plain
            .evaluate(world, &decomp, &potential(), &owned)
            .unwrap();
        let (measured, timing) = profiled
            .evaluate_profiled(world, &decomp, &potential(), &owned)
            .unwrap();
        let mut serial = system.clone();
        let mut virial = Virial::default();
        let energy = model
            .compute(&mut serial, &mut virial, &mut NeighborList::new(CUTOFF))
            .unwrap();
        let indices = decomp.owned(&system, rank);
        let serial_match = indices.iter().enumerate().all(|(i, &global)| {
            (0..3).all(|k| close(measured.forces[3 * i + k], serial.force(global).0[k]))
        });
        assert_all(
            world,
            same_pair(&ordinary, &measured)
                && close(measured.potential, energy)
                && close(measured.virial, virial.w)
                && serial_match
                && valid_timings(timing, measured.neighbor_rebuilds)
                && timing.migration_mpi == 0.0
                && timing.migration_local == 0.0
                && timing.integration == 0.0,
            "profiled workspace changed physics, counters or phase accounting",
        );
        let mut rebuilds = 0u64;
        world.all_reduce_into(
            &(measured.neighbor_rebuilds as u64),
            &mut rebuilds,
            SystemOperation::sum(),
        );
        if stage == 1 {
            assert_eq!(rebuilds, 0, "identical state should reuse neighbor lists");
        } else {
            assert!(rebuilds > 0, "initial state and skin crossing must rebuild");
        }
    }

    // Both paths reject a malformed local record and cross-rank duplicate IDs
    // collectively; both workspaces must remain reusable after either error.
    for duplicate in [false, true] {
        let ids = if duplicate { [gids[0]; 2] } else { gids };
        let mut invalid = owned_from(&system, &ids, &decomp, rank);
        if !duplicate && rank == 0 {
            invalid.gids.pop();
        }
        let ordinary = plain.evaluate(world, &decomp, &potential(), &invalid);
        let measured = profiled.evaluate_profiled(world, &decomp, &potential(), &invalid);
        assert_all(
            world,
            ordinary.is_err() && measured.is_err(),
            "profiled workspace did not preserve collective input rejection",
        );
        let valid = owned_from(&system, &gids, &decomp, rank);
        let ordinary = plain
            .evaluate(world, &decomp, &potential(), &valid)
            .unwrap();
        let (measured, timing) = profiled
            .evaluate_profiled(world, &decomp, &potential(), &valid)
            .unwrap();
        assert_all(
            world,
            same_pair(&ordinary, &measured) && valid_timings(timing, measured.neighbor_rebuilds),
            "profiled workspace failed to recover after collective rejection",
        );
    }
}

fn trajectory_regression(world: &impl Communicator, grid: RankGrid) {
    let rank = world.rank() as usize;
    let axis = grid.nr.iter().position(|&n| n > 1).unwrap();
    let mut serial = System::new(SimBox::cubic(20.0));
    serial.resize(4);
    let corner = Vec3(std::array::from_fn(|k| {
        if grid.nr[k] > 1 {
            20.0 / grid.nr[k] as f64 - 0.001
        } else {
            4.0
        }
    }));
    serial.set_pos(0, corner);
    let mut partner = corner;
    partner.0[axis] += 1.3;
    serial.set_pos(1, partner);
    serial.set_pos(2, Vec3([19.998; 3]));
    partner = serial.pos(2);
    partner.0[axis] = 1.3;
    serial.set_pos(3, partner);
    serial.set_vel(0, Vec3::new(0.5, 0.45, 0.55));
    serial.set_vel(2, Vec3::new(0.5, 0.45, 0.55));
    for i in 0..serial.n() {
        serial.masses[i] = 1.0 + 0.1 * i as f64;
        serial.charges[i] = if i % 2 == 0 { 0.025 } else { -0.025 };
        serial.species[i] = (i % 2) as u32;
    }
    let gids = [u64::MAX, (1 << 53) + 1, 1 << 53, u64::MAX - 1];
    let oracle = decomposition(&serial, grid);
    let mut ordinary = MpiLocalNve::new(
        world,
        decomposition(&serial, grid),
        potential(),
        owned_from(&serial, &gids, &oracle, rank),
        DT,
        SKIN,
    )
    .unwrap();
    let mut profiled = MpiLocalNve::new(
        world,
        decomposition(&serial, grid),
        potential(),
        owned_from(&serial, &gids, &oracle, rank),
        DT,
        SKIN,
    )
    .unwrap();
    let model = PairForceModel::new(potential());
    let mut neighbors = NeighborList::with_skin(CUTOFF, SKIN);
    model
        .compute(&mut serial, &mut Virial::default(), &mut neighbors)
        .unwrap();
    let mass: f64 = serial.masses.iter().sum();
    let mut integrator = VelocityVerlet::new();
    let mut no_migration_steps = 0;
    for step in 1..=16 {
        let expected = integrator
            .step(&mut serial, &model, &mut neighbors, DT)
            .unwrap();
        let plain_state = ordinary.step(world).unwrap();
        let (state, timing) = profiled.step_profiled(world).unwrap();
        let actual = profiled.owned().unwrap();
        let plain = ordinary.owned().unwrap();
        let expected_local = owned_from(&serial, &gids, &oracle, rank);
        let mut correct = actual.gids == plain.gids
            && actual.gids.len() == expected_local.gids.len()
            && actual.gids.windows(2).all(|pair| pair[0] < pair[1]);
        for (i, gid) in actual.gids.iter().enumerate() {
            let global = gids.iter().position(|value| value == gid).unwrap();
            correct &= expected_local.gids.contains(gid)
                && actual.system.species[i] == serial.species[global]
                && actual.system.masses[i] == serial.masses[global]
                && actual.system.charges[i] == serial.charges[global]
                && (0..3).all(|k| {
                    close(actual.system.pos(i).0[k], serial.pos(global).0[k])
                        && close(actual.system.vel(i).0[k], serial.vel(global).0[k])
                        && close(actual.system.force(i).0[k], serial.force(global).0[k])
                        && close(actual.system.pos(i).0[k], plain.system.pos(i).0[k])
                        && close(actual.system.vel(i).0[k], plain.system.vel(i).0[k])
                        && close(actual.system.force(i).0[k], plain.system.force(i).0[k])
                });
        }
        let mut momentum = Vec3::zero();
        for i in 0..serial.n() {
            momentum += serial.vel(i) * serial.masses[i];
        }
        assert_all(
            world,
            correct
                && state.step == step
                && same_step(state, plain_state)
                && valid_timings(timing, state.neighbor_rebuilds)
                && close(state.mass, mass)
                && close(state.potential, expected.potential)
                && close(state.kinetic, expected.kinetic)
                && close(state.virial, expected.virial)
                && (0..3).all(|k| close(state.momentum.0[k], momentum.0[k])),
            "profiled NVE changed typed state, serial trajectory, counters or phase accounting",
        );
        if step == 1 {
            assert!(
                state.migrated_atoms >= 2,
                "expected domain and periodic crossings"
            );
        }
        no_migration_steps += usize::from(state.migrated_atoms == 0);
    }
    assert!(
        no_migration_steps > 0,
        "fixture needs no-migration control steps"
    );
}

#[test]
fn profiling_preserves_serial_physics_across_rank_grids() {
    let universe = mpi::initialize().expect("MPI initialization failed");
    let world = universe.world();
    let grids: &[[usize; 3]] = match world.size() {
        2 => &[[2, 1, 1], [1, 2, 1], [1, 1, 2]],
        4 => &[
            [4, 1, 1],
            [1, 4, 1],
            [1, 1, 4],
            [2, 2, 1],
            [2, 1, 2],
            [1, 2, 2],
        ],
        _ => {
            eprintln!("run with two or four real MPI ranks to exercise profiling");
            return;
        }
    };
    for &nr in grids {
        let grid = RankGrid { nr };
        workspace_regression(&world, grid);
        trajectory_regression(&world, grid);
    }
    world.barrier();
}
