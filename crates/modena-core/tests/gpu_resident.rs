#![cfg(feature = "gpu")]

use modena_core::{
    force_model::{ForceModel, PairForceModel, Virial},
    gpu_comm::GpuResidentNve,
    lattice,
    neighbor::NeighborList,
    potential::LennardJones,
    vec3::Vec3,
    System,
};

fn fixture() -> System {
    let mut system = lattice::fcc(1.64, [2, 2, 2], "Ar");
    system.set_pos(0, Vec3::new(0.03, 0.02, 0.01));
    system.set_vel(0, Vec3::new(-0.1, 0.0, 0.0));
    system
}

fn backend(system: &System) -> Option<GpuResidentNve> {
    let resident = GpuResidentNve::new(system, 1.0, 1.0, 1.5, 0.001).unwrap();
    if resident.is_none() {
        assert!(
            std::env::var_os("MODENA_REQUIRE_GPU").is_none(),
            "GPU adapter required for B11 evidence"
        );
        eprintln!("no GPU adapter available for resident test");
    }
    resident
}

#[test]
fn resident_batch_skips_host_transfers_until_observation() {
    let system = fixture();
    let Some(mut resident) = backend(&system) else {
        return;
    };
    let uploaded = resident.transfers().uploaded_bytes;
    assert!(uploaded > 0);
    resident.advance(32).unwrap();
    assert_eq!(resident.step(), 32);
    assert_eq!(resident.transfers().uploaded_bytes, uploaded);
    assert_eq!(resident.transfers().readback_bytes, 0);
    let state = resident.observe().unwrap();
    assert_eq!(state.step, 32);
    assert_ne!(state.positions[0], 0.03_f32);
    assert!(state.forces.iter().all(|value| value.is_finite()));
    assert_eq!(
        resident.transfers().readback_bytes,
        (11 * system.n() * 4) as u64
    );
}

#[test]
fn resident_matches_reference_and_observation_cadence() {
    let mut system = fixture();
    let Some(mut direct) = backend(&system) else {
        return;
    };
    let mut observed = backend(&system).unwrap();
    direct.advance(32).unwrap();
    for _ in 0..8 {
        observed.advance(4).unwrap();
        observed.observe().unwrap();
    }
    let full = direct.observe().unwrap();
    let frequent = observed.observe().unwrap();
    assert_eq!(full.positions, frequent.positions);
    assert_eq!(full.velocities, frequent.velocities);
    assert_eq!(full.forces, frequent.forces);

    let force = PairForceModel::new(LennardJones::new(1.0, 1.0, 1.5).unwrap());
    let mut neighbors = NeighborList::new(1.5);
    let mut virial = Virial::default();
    force
        .compute(&mut system, &mut virial, &mut neighbors)
        .unwrap();
    let mut potential = 0.0;
    for _ in 0..32 {
        for i in 0..system.n() {
            let half = system.vel(i) + system.force(i) * 0.0005;
            system.set_vel(i, half);
            system.set_pos(i, system.pos(i) + half * 0.001);
        }
        system.wrap_positions();
        system.zero_forces();
        virial = Virial::default();
        potential = force
            .compute(&mut system, &mut virial, &mut neighbors)
            .unwrap();
        for i in 0..system.n() {
            system.set_vel(i, system.vel(i) + system.force(i) * 0.0005);
        }
    }
    for i in 0..system.n() {
        let offset = 3 * i;
        let position = Vec3(std::array::from_fn(|axis| {
            full.positions[offset + axis].into()
        }));
        assert!(system.box_size.min_image(position - system.pos(i)).norm() < 1e-4);
        for axis in 0..3 {
            let j = offset + axis;
            assert!((f64::from(full.velocities[j]) - system.velocities[j]).abs() < 1e-4);
            assert!(
                (f64::from(full.forces[j]) - system.forces[j]).abs()
                    <= 1e-3 * system.forces[j].abs().max(1.0)
            );
        }
    }
    assert!((full.potential - potential).abs() <= 1e-3 * potential.abs().max(1.0));
    assert!((full.virial - virial.w).abs() <= 1e-3 * virial.w.abs().max(1.0));
}
