//! Paired whole-step timing for natural Verlet rebuilds in the B04 moderate cell.

#[cfg(not(feature = "neighbor-diagnostics"))]
fn main() {
    eprintln!("build with --features neighbor-diagnostics");
}

#[cfg(feature = "neighbor-diagnostics")]
fn main() -> Result<(), Box<dyn std::error::Error>> {
    use modena_core::{
        force_model::{ForceModel, PairForceModel, Virial},
        integrator::{Integrator, VelocityVerlet},
        neighbor::{NeighborBuildStrategy, NeighborList},
        potential::LennardJones,
        system::{SimBox, System},
        vec3::Vec3,
    };
    use serde::Deserialize;
    use std::time::Instant;

    const DT: f64 = 0.002;
    const VELOCITY_SCALE: f64 = 12.0;
    const STEPS_PER_BLOCK: usize = 40;
    const WARMUP_BLOCKS: usize = 5;
    const MEASURED_BLOCKS: usize = 20;

    #[derive(Deserialize)]
    struct Snapshot {
        family: String,
        n: usize,
        basis: [[f64; 3]; 3],
        positions: Vec<[f64; 3]>,
        velocities: Vec<[f64; 3]>,
    }

    struct Replica {
        system: System,
        neighbors: NeighborList,
        integrator: VelocityVerlet,
    }

    let path = std::env::args_os()
        .nth(1)
        .ok_or("supply a B04 moderate snapshot JSON")?;
    let snapshot: Snapshot = serde_json::from_reader(std::fs::File::open(path)?)?;
    assert_eq!(snapshot.family, "moderate");
    assert!(matches!(snapshot.n, 2048 | 8192));
    assert_eq!(snapshot.n, snapshot.positions.len());
    assert_eq!(snapshot.n, snapshot.velocities.len());
    let mut system = System::new(SimBox::triclinic(snapshot.basis.map(Vec3)));
    system.resize(snapshot.n);
    for (i, (position, velocity)) in snapshot
        .positions
        .into_iter()
        .zip(snapshot.velocities)
        .enumerate()
    {
        system.set_pos(i, Vec3(position));
        system.set_vel(i, Vec3(velocity) * VELOCITY_SCALE);
        system.masses[i] = 1.0;
    }
    let model = PairForceModel::new(LennardJones::new(1.0, 1.0, 2.5)?);
    let mut replicas = [
        NeighborBuildStrategy::Scalar,
        NeighborBuildStrategy::FractionalStencil,
    ]
    .map(|strategy| Replica {
        system: system.clone(),
        neighbors: NeighborList::with_skin(2.5, 0.3)
            .with_triclinic_strategy_for_diagnostics(strategy),
        integrator: VelocityVerlet::new(),
    });
    for replica in &mut replicas {
        model.compute(
            &mut replica.system,
            &mut Virial::default(),
            &mut replica.neighbors,
        )?;
    }
    let mut maximum = 0.0_f64;
    println!("atoms,threads,block,first,scalar_ns,fractional_ns,scalar_rebuilds,fractional_rebuilds,fractional_selected,relative_state_error");
    for block in 0..WARMUP_BLOCKS + MEASURED_BLOCKS {
        let mut wall = [0u128; 2];
        let mut rebuilds = [0usize; 2];
        let mut selected = 0usize;
        let mut observables = [[0.0; 3]; 2];
        let first = (block + usize::from(std::env::var_os("B04_REVERSE_ORDER").is_some())) % 2;
        for index in [first, 1 - first] {
            let replica = &mut replicas[index];
            let start = Instant::now();
            for _ in 0..STEPS_PER_BLOCK {
                let old = replica.neighbors.rebuild_count();
                let output = replica.integrator.step(
                    &mut replica.system,
                    &model,
                    &mut replica.neighbors,
                    DT,
                )?;
                let rebuilt = replica.neighbors.rebuild_count() - old;
                rebuilds[index] += rebuilt;
                if index == 1
                    && rebuilt > 0
                    && replica
                        .neighbors
                        .triclinic_build_diagnostics()
                        .is_some_and(|report| {
                            report.selected == NeighborBuildStrategy::FractionalStencil
                        })
                {
                    selected += rebuilt;
                }
                observables[index] = [output.kinetic, output.potential, output.virial];
            }
            wall[index] = start.elapsed().as_nanos();
        }
        assert_eq!(rebuilds[0], rebuilds[1]);
        let [left, right] = &replicas;
        assert_eq!(left.neighbors.pairs(), right.neighbors.pairs());
        for (scalar, candidate) in [
            (&left.system.positions[..], &right.system.positions[..]),
            (&left.system.velocities[..], &right.system.velocities[..]),
            (&left.system.forces[..], &right.system.forces[..]),
            (&observables[0][..], &observables[1][..]),
        ] {
            for (&a, &b) in scalar.iter().zip(candidate) {
                assert!(a.is_finite() && b.is_finite());
                maximum = maximum.max((a - b).abs() / a.abs().max(b.abs()).max(1.0));
            }
        }
        assert!(maximum <= 1e-9, "trajectory parity error {maximum}");
        if block >= WARMUP_BLOCKS {
            println!(
                "{},{},{},{first},{},{},{},{},{selected},{maximum:.9e}",
                snapshot.n,
                rayon::current_num_threads(),
                block - WARMUP_BLOCKS,
                wall[0],
                wall[1],
                rebuilds[0],
                rebuilds[1]
            );
        }
    }
    Ok(())
}
