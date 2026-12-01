//! Fixed-density rank-local NVE scaling with optional phase profiling.
//! See docs/MPI_PROFILING.md for timing semantics and reproducible campaigns.

#[cfg(any(feature = "mpi", test))]
#[path = "support/mpi_scaling.rs"]
mod config;

#[cfg(not(feature = "mpi"))]
fn main() -> std::process::ExitCode {
    eprintln!("build this example with --features mpi");
    std::process::ExitCode::FAILURE
}

#[cfg(feature = "mpi")]
use modena_core::{
    decomp::DomainDecomposition,
    lattice,
    mpi_comm::OwnedAtoms,
    mpi_local::MpiLocalNve,
    mpi_profile::{MpiPhaseTimings, PHASE_NAMES},
    potential::LennardJones,
    vec3::Vec3,
};
#[cfg(feature = "mpi")]
use mpi::{collective::SystemOperation, traits::*};

#[cfg(feature = "mpi")]
fn initial_owned(
    options: &config::Options,
    decomp: &DomainDecomposition,
    rank: usize,
) -> OwnedAtoms {
    let cells = options.cells;
    let grid = decomp.grid();
    let chunk = std::array::from_fn(|axis| cells[axis] / grid.nr[axis] as u32);
    let rank_cell = grid.cell_of(rank);
    let start: [u32; 3] = std::array::from_fn(|axis| chunk[axis] * rank_cell[axis] as u32);
    let shift = Vec3(start.map(|i| f64::from(i) * config::LATTICE_CONSTANT));
    let mut system = lattice::fcc(config::LATTICE_CONSTANT, chunk, "Ar");
    system.box_size = decomp.box_size();
    let mut gids = Vec::with_capacity(system.n());
    for i in 0..system.n() {
        let local_cell = i as u64 / 4;
        let [_, ly, lz] = chunk.map(u64::from);
        let x = u64::from(start[0]) + local_cell / (ly * lz);
        let y = u64::from(start[1]) + local_cell / lz % ly;
        let z = u64::from(start[2]) + local_cell % lz;
        let gid = 4 * ((x * u64::from(cells[1]) + y) * u64::from(cells[2]) + z) + i as u64 % 4;
        gids.push(gid);
        // Preserve the original B12 state, independent of the requested grid.
        system.set_pos(i, system.pos(i) + shift + Vec3::new(0.02, 0.02, 0.02));
        system.set_vel(
            i,
            Vec3([1.0, 1.7, 2.3].map(|k| 0.24 * (k * gid as f64).sin())),
        );
        system.masses[i] = 1.0;
    }
    OwnedAtoms { system, gids }
}

#[cfg(feature = "mpi")]
fn main() -> std::process::ExitCode {
    use config::{rank_stats, Options};
    use serde_json::json;
    let universe = mpi::initialize().expect("initialize MPI");
    let world = universe.world();
    let rank = world.rank() as usize;
    let ranks = world.size() as usize;
    let args: Vec<_> = std::env::args().skip(1).collect();
    // Help is collective too, so MPMD argument mismatches cannot strand ranks.
    let help = args == ["--help"] || args == ["-h"];
    let mut all_help = 0i32;
    let mut any_help = 0i32;
    world.all_reduce_into(&i32::from(help), &mut all_help, SystemOperation::min());
    world.all_reduce_into(&i32::from(help), &mut any_help, SystemOperation::max());
    if any_help != 0 {
        if rank == 0 {
            println!("{}", config::USAGE);
        }
        return if all_help != 0 {
            std::process::ExitCode::SUCCESS
        } else {
            std::process::ExitCode::FAILURE
        };
    }
    let parsed = Options::parse(&args, ranks).and_then(|options| {
        options
            .decomposition()
            .map(|d| (options, d))
            .map_err(|e| e.to_string())
    });
    let mut valid = 0i32;
    world.all_reduce_into(
        &i32::from(parsed.is_ok()),
        &mut valid,
        SystemOperation::min(),
    );
    if valid == 0 {
        if let Err(error) = parsed {
            eprintln!("rank {rank}: {error}\n{}", config::USAGE);
        }
        return std::process::ExitCode::FAILURE;
    }
    let (options, decomp) = parsed.unwrap();
    let threads = rayon::current_num_threads();
    // Also agree on loop bounds before any rank enters a warmup/measurement loop.
    let settings = [
        options.cells[0] as u64,
        options.cells[1] as u64,
        options.cells[2] as u64,
        options.grid[0] as u64,
        options.grid[1] as u64,
        options.grid[2] as u64,
        options.steps as u64,
        options.warmup as u64,
        u64::from(options.profile),
        u64::from(options.json),
        threads as u64,
    ];
    let mut minimum = settings;
    let mut maximum = settings;
    world.all_reduce_into(&settings, &mut minimum, SystemOperation::min());
    world.all_reduce_into(&settings, &mut maximum, SystemOperation::max());
    if minimum != maximum {
        if rank == 0 {
            eprintln!("MPI ranks have different benchmark arguments or Rayon thread counts");
        }
        return std::process::ExitCode::FAILURE;
    }
    let owned = initial_owned(&options, &decomp, rank);
    let lj = LennardJones::new(1.0, 1.0, config::CUTOFF).unwrap();
    let mut run = MpiLocalNve::new(&world, decomp, lj, owned, config::DT, config::SKIN)
        .expect("initialize rank-local NVE");
    for _ in 0..options.warmup {
        if options.profile {
            // Warm the selected code path, but discard all warmup timings.
            run.step_profiled(&world).expect("profiled warmup step");
        } else {
            run.step(&world).expect("warmup step");
        }
    }
    let initial = run.state();
    let start_energy = initial.kinetic + initial.potential;
    let mut timing = MpiPhaseTimings::default();
    let mut counters = [0u64; 3];
    let mut migrated = 0u64;
    world.barrier();
    let start = std::time::Instant::now();
    for _ in 0..options.steps {
        let state = if options.profile {
            let (state, step_timing) = run.step_profiled(&world).expect("timed profiled step");
            timing += step_timing;
            state
        } else {
            run.step(&world).expect("timed step")
        };
        counters[0] += state.wire_bytes_sent;
        counters[1] += state.halo_sent_atoms as u64;
        counters[2] += state.neighbor_rebuilds as u64;
        // Already global; never sum this counter over ranks a second time.
        migrated += state.migrated_atoms;
    }
    let elapsed = start.elapsed().as_secs_f64();
    // All reporting collectives are outside the measured loop. No phase barriers.
    let mut total = [0u64; 3];
    world.all_reduce_into(&counters, &mut total, SystemOperation::sum());
    let state = run.state();
    let mut count = 0u64;
    world.all_reduce_into(
        &(run.owned().unwrap().system.n() as u64),
        &mut count,
        SystemOperation::sum(),
    );
    let delta_per_atom = (state.kinetic + state.potential - start_energy) / options.atoms as f64;
    assert_eq!(state.mass, options.atoms as f64);
    assert_eq!(count, options.atoms);
    assert!(delta_per_atom.is_finite());
    assert_eq!(state.step, options.warmup + options.steps);

    // Rank-local phase sums preserve correlation with the actual slow rank.
    let mut local = vec![elapsed, timing.total];
    local.extend(timing.phases());
    local.push(
        timing.halo_forward_mpi
            + timing.halo_reverse_mpi
            + timing.migration_mpi
            + timing.reductions_mpi,
    );
    local.push(timing.migration_local + timing.migration_mpi);
    let width = local.len();
    let mut gathered = vec![0.0; ranks * width];
    world.all_gather_into(&local[..], &mut gathered[..]);
    let mut rank_counters = vec![0u64; ranks * 3];
    world.all_gather_into(&counters, &mut rank_counters[..]);
    if rank != 0 {
        return std::process::ExitCode::SUCCESS;
    }

    let scale = 1e6 / options.steps as f64;
    let stats = |index| {
        rank_stats(
            &(0..ranks)
                .map(|r| gathered[r * width + index] * scale)
                .collect::<Vec<_>>(),
        )
    };
    let wall = stats(0);
    let mut names = vec!["step_total"];
    names.extend(PHASE_NAMES);
    names.extend(["communication_total", "migration_total"]);
    let profile = options.profile.then(|| {
        let aggregates: std::collections::BTreeMap<_, _> = names.iter().enumerate()
            .map(|(i, name)| (*name, stats(i + 1))).collect();
        let by_rank: Vec<_> = (0..ranks).map(|r| {
            let phases: std::collections::BTreeMap<_, _> = names.iter().enumerate()
                .map(|(i, name)| (*name, gathered[r * width + i + 1] * scale)).collect();
            json!({"rank": r, "wall_us_per_step": gathered[r * width] * scale,
                "timings_us_per_step": phases, "wire_bytes": rank_counters[r * 3],
                "halo_records": rank_counters[r * 3 + 1], "neighbor_rebuilds": rank_counters[r * 3 + 2]})
        }).collect();
        json!({"aggregates_us_per_step": aggregates, "by_rank": by_rank})
    });
    if options.json {
        println!(
            "{}",
            json!({
                "schema_version": 1, "atoms": options.atoms, "ranks": ranks, "steps": options.steps,
                "cells": options.cells, "grid": options.grid, "warmup": options.warmup,
                "profiled": options.profile, "rayon_threads_per_rank": threads,
                "dt": config::DT, "skin": config::SKIN, "cutoff": config::CUTOFF,
                "lattice_constant": config::LATTICE_CONSTANT, "us_per_step": wall.max,
                "wall_us_per_step": wall, "wire_bytes": total[0], "halo_records": total[1],
                "rank_rebuilds": total[2], "migrations": migrated, "delta_energy_per_atom": delta_per_atom,
                "physical": {"mass": state.mass, "atom_count": count, "final_step": state.step,
                    "start_energy": start_energy, "final_energy": state.kinetic + state.potential,
                    "potential": state.potential, "kinetic": state.kinetic, "virial": state.virial,
                    "start_momentum": initial.momentum.0, "final_momentum": state.momentum.0},
                "profile": profile
            })
        );
    } else {
        // Keep the nine historical columns first, with their original meanings.
        let mut header: Vec<String> = "atoms,ranks,steps,us_per_step,wire_bytes,halo_records,rank_rebuilds,migrations,delta_energy_per_atom,grid_x,grid_y,grid_z,warmup,profiled,rayon_threads_per_rank".split(',').map(str::to_owned).collect();
        let mut row = vec![
            options.atoms.to_string(),
            ranks.to_string(),
            options.steps.to_string(),
            format!("{:.6}", wall.max),
            total[0].to_string(),
            total[1].to_string(),
            total[2].to_string(),
            migrated.to_string(),
            format!("{delta_per_atom:.9e}"),
            options.grid[0].to_string(),
            options.grid[1].to_string(),
            options.grid[2].to_string(),
            options.warmup.to_string(),
            options.profile.to_string(),
            threads.to_string(),
        ];
        for (i, name) in names.iter().enumerate() {
            let values = stats(i + 1);
            for (suffix, value) in [
                ("min", values.min),
                ("mean", values.mean),
                ("max", values.max),
            ] {
                header.push(format!("{name}_us_{suffix}"));
                row.push(if options.profile {
                    format!("{value:.6}")
                } else {
                    String::new()
                });
            }
        }
        println!("{}\n{}", header.join(","), row.join(","));
    }
    std::process::ExitCode::SUCCESS
}
