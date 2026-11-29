//! Fixed-density rank-local NVE scaling on two or four MPI ranks.
//! Usage after an MPI-enabled release build: `mpiexec -n 2 mpi_local_scaling 12 8 8 200`.

#[cfg(not(feature = "mpi"))]
fn main() {
    eprintln!("build this example with --features mpi");
}

#[cfg(feature = "mpi")]
use modena_core::{
    decomp::{DomainDecomposition, RankGrid},
    lattice,
    mpi_comm::OwnedAtoms,
    mpi_local::MpiLocalNve,
    potential::LennardJones,
    system::SimBox,
    vec3::Vec3,
};
#[cfg(feature = "mpi")]
use mpi::{collective::SystemOperation, traits::*};

#[cfg(feature = "mpi")]
fn main() {
    let universe = mpi::initialize().expect("initialize MPI");
    let world = universe.world();
    let rank = world.rank() as usize;
    let grid = RankGrid {
        nr: match world.size() {
            2 => [2, 1, 1],
            4 => [2, 2, 1],
            _ => panic!("run with two or four MPI ranks"),
        },
    };
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    let [nx, ny, nz, steps] = arguments.as_slice() else {
        panic!("usage: mpi_local_scaling <fcc-nx> <fcc-ny> <fcc-nz> <steps>");
    };
    let cells = [nx, ny, nz].map(|axis| axis.parse::<u32>().expect("integer FCC replicas"));
    let steps: usize = steps.parse().expect("integer step count");
    assert!(steps > 0);
    assert!(cells
        .iter()
        .zip(grid.nr)
        .all(|(&n, r)| n > 0 && (n as usize).is_multiple_of(r)));
    let atoms = 4u64 * cells.iter().map(|&axis| u64::from(axis)).product::<u64>();
    let lattice_constant = 1.6796;
    let cutoff = 2.5;
    let cell = SimBox::from_array(cells.map(|n| lattice_constant * f64::from(n)));
    let decomp = DomainDecomposition::new(cell, cutoff, grid).expect("decompose instance");
    let chunk = std::array::from_fn(|axis| cells[axis] / grid.nr[axis] as u32);
    let rank_cell = grid.cell_of(rank);
    let start: [u32; 3] = std::array::from_fn(|axis| chunk[axis] * rank_cell[axis] as u32);
    let shift = Vec3(start.map(|i| f64::from(i) * lattice_constant));
    let mut system = lattice::fcc(lattice_constant, chunk, "Ar");
    system.box_size = cell;
    let mut gids = Vec::with_capacity(system.n());
    for i in 0..system.n() {
        let local_cell = i as u64 / 4;
        let [_, ly, lz] = chunk.map(u64::from);
        let x = u64::from(start[0]) + local_cell / (ly * lz);
        let y = u64::from(start[1]) + local_cell / lz % ly;
        let z = u64::from(start[2]) + local_cell % lz;
        let gid = 4 * ((x * u64::from(cells[1]) + y) * u64::from(cells[2]) + z) + i as u64 % 4;
        gids.push(gid);
        // The offset keeps a lattice point away from a subdomain face at initialization.
        system.set_pos(i, system.pos(i) + shift + Vec3::new(0.02, 0.02, 0.02));
        system.set_vel(
            i,
            Vec3([1.0, 1.7, 2.3].map(|k| 0.24 * (k * gid as f64).sin())),
        );
        system.masses[i] = 1.0;
    }
    let lj = LennardJones::new(1.0, 1.0, cutoff).unwrap();
    let mut run = MpiLocalNve::new(&world, decomp, lj, OwnedAtoms { system, gids }, 0.002, 0.35)
        .expect("initialize rank-local NVE");
    for _ in 0..20 {
        run.step(&world).expect("warmup step");
    }
    let start_energy = run.state().kinetic + run.state().potential;
    world.barrier();
    let start = std::time::Instant::now();
    let mut local = [0u64; 3];
    let mut migrated = 0u64;
    for _ in 0..steps {
        let state = run.step(&world).expect("timed step");
        local[0] += state.wire_bytes_sent;
        local[1] += state.halo_sent_atoms as u64;
        local[2] += state.neighbor_rebuilds as u64;
        migrated += state.migrated_atoms;
    }
    let elapsed = start.elapsed().as_secs_f64();
    let mut wall = 0.0_f64;
    world.all_reduce_into(&elapsed, &mut wall, SystemOperation::max());
    let mut total = [0u64; 3];
    world.all_reduce_into(&local[..], &mut total[..], SystemOperation::sum());
    let state = run.state();
    let delta_per_atom = (state.kinetic + state.potential - start_energy) / atoms as f64;
    assert_eq!(state.mass, atoms as f64);
    if rank == 0 {
        println!("atoms,ranks,steps,us_per_step,wire_bytes,halo_records,rank_rebuilds,migrations,delta_energy_per_atom");
        println!(
            "{atoms},{},{steps},{:.6},{},{},{},{migrated},{delta_per_atom:.9e}",
            world.size(),
            wall * 1e6 / steps as f64,
            total[0],
            total[1],
            total[2]
        );
    }
}
