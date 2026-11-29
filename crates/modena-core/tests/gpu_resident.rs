#![cfg(feature = "gpu")]

use modena_core::{
    force_model::{ForceModel, PairForceModel, Virial},
    gpu_comm::GpuResidentNve,
    lattice,
    neighbor::NeighborList,
    potential::LennardJones,
    system::SimBox,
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
    backend_with(system, 1.0, 0.001)
}

fn backend_with(system: &System, epsilon: f64, dt: f64) -> Option<GpuResidentNve> {
    let resident = GpuResidentNve::new(system, 1.0, epsilon, 1.5, dt).unwrap();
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

#[test]
fn resident_energy_history_matches_each_completed_step_across_batches() {
    let mut system = lattice::fcc(1.64, [3, 3, 2], "Ar");
    system.set_pos(0, Vec3::new(0.03, 0.02, 0.01));
    system.set_vel(system.n() - 1, Vec3::new(-0.1, 0.02, 0.0));
    let Some(mut history) = backend(&system) else {
        return;
    };
    let mut explicit = backend(&system).unwrap();
    let initial = history.transfers();
    assert!(history.advance_with_energy(usize::MAX).is_err());
    assert_eq!(history.transfers(), initial);
    assert_eq!(history.step(), 0);
    history.advance(3).unwrap();
    explicit.advance(3).unwrap();

    let before = history.transfers();
    assert!(history.advance_with_energy(0).unwrap().is_empty());
    assert_eq!(history.transfers(), before);
    assert_eq!(history.step(), 3);
    assert!(history.advance_with_energy(usize::MAX).is_err());
    assert_eq!(history.transfers(), before);
    assert_eq!(history.step(), 3);

    let mut energies = history.advance_with_energy(259).unwrap();
    assert_eq!(energies.len(), 259);
    assert_eq!(history.step(), 262);
    let extra = history.advance_with_energy(2).unwrap();
    assert_eq!(extra.len(), 2);
    energies.extend(extra);
    assert_eq!(history.step(), 264);
    assert_eq!(history.transfers().uploaded_bytes, before.uploaded_bytes);
    assert_eq!(history.transfers().readback_bytes, 261 * 3 * 4);
    assert_eq!(
        history.transfers().compute_submissions,
        before.compute_submissions + 3
    );

    let mut max_normalized_error = [0.0_f64; 3];
    for energy in energies {
        explicit.advance(1).unwrap();
        let snapshot = explicit.observe().unwrap();
        for (max_error, (name, reduced, observed)) in max_normalized_error.iter_mut().zip([
            ("kinetic", energy.kinetic, snapshot.kinetic),
            ("potential", energy.potential, snapshot.potential),
            ("virial", energy.virial, snapshot.virial),
        ]) {
            let error = (reduced - observed).abs() / observed.abs().max(1.0);
            *max_error = max_error.max(error);
            assert!(
                error <= 2e-6,
                "{name} at step {}: reduced {reduced}, observed {observed}",
                snapshot.step
            );
        }
    }
    eprintln!("max normalized errors [kinetic, potential, virial] {max_normalized_error:?}");
    let compact = history.observe().unwrap();
    let full = explicit.observe().unwrap();
    assert_eq!(compact.positions, full.positions);
    assert_eq!(compact.velocities, full.velocities);
    assert_eq!(compact.forces, full.forces);
}

#[test]
fn resident_energy_history_reports_nonfinite_reduction_after_submission() {
    let mut system = System::new(SimBox::new(Vec3::new(4.0, 4.0, 4.0)));
    system.resize(1);
    system.set_vel(0, Vec3::new(1e20, 0.0, 0.0));
    let Some(mut resident) = backend(&system) else {
        return;
    };
    assert!(resident.advance_with_energy(2).is_err());
    assert_eq!(resident.step(), 2);
    assert_eq!(resident.transfers().readback_bytes, 2 * 3 * 4);
    assert!(resident.observe().unwrap().kinetic.is_finite());
}

#[test]
fn resident_energy_history_handles_representable_energy_at_large_velocity() {
    let mut system = System::new(SimBox::new(Vec3::new(4.0, 4.0, 4.0)));
    system.resize(1);
    system.masses[0] = 1e-6;
    system.set_vel(0, Vec3::new(1e20, 0.0, 0.0));
    let Some(mut resident) = backend(&system) else {
        return;
    };
    let record = resident.advance_with_energy(1).unwrap()[0];
    let expected = resident.observe().unwrap().kinetic;
    assert!((record.kinetic - expected).abs() <= 2e-6 * expected);
}

#[test]
fn resident_rejects_epsilon_that_would_round_to_zero() {
    let system = fixture();
    for epsilon in [-1e-50, 1e-50] {
        assert!(GpuResidentNve::new(&system, 1.0, epsilon, 1.5, 0.001).is_err());
    }
}

#[test]
fn resident_rejects_unrepresentable_sigma_square() {
    let mut system = System::new(SimBox::cubic(4e19));
    system.resize(1);
    assert!(GpuResidentNve::new(&system, 2e19, 1.0, 1.8e19, 0.001).is_err());
}

#[test]
fn resident_drift_preserves_coordinates_with_large_displacements() {
    let mut system = System::new(SimBox::new(Vec3::new(4.0, 4.0, 5.0)));
    system.resize(1);
    let speed = f64::from(1_u32 << 26);
    system.set_pos(0, Vec3::new(1.0, 2.0, 3.0));
    system.set_vel(0, Vec3::new(speed, -speed, speed));
    let Some(mut resident) = backend_with(&system, 0.0, 1.0) else {
        return;
    };
    resident.advance_with_energy(1).unwrap();
    assert_eq!(resident.observe().unwrap().positions, [1.0, 2.0, 2.0]);
}

#[test]
fn resident_rejects_unrepresentable_initial_displacement() {
    let mut system = System::new(SimBox::cubic(4.0));
    system.resize(1);
    system.set_vel(0, Vec3::new(2.0, 0.0, 0.0));
    assert!(GpuResidentNve::new(&system, 1.0, 0.0, 1.5, f64::from(f32::MAX)).is_err());
}

#[test]
fn resident_energy_history_reports_nonfinite_position_with_finite_energy() {
    let mut system = System::new(SimBox::cubic(3e38));
    system.resize(1);
    system.set_pos(0, Vec3::new(2e38, 0.0, 0.0));
    system.set_vel(0, Vec3::new(1.0, 0.0, 0.0));
    let Some(mut resident) = backend_with(&system, 0.0, 2e38) else {
        return;
    };
    assert!(resident.advance_with_energy(1).is_err());
    assert_eq!(resident.step(), 1);
    assert_eq!(resident.transfers().readback_bytes, 12);
    assert!(resident.observe().is_err());
}

#[test]
fn resident_observes_current_energy_without_advancing_or_mapping_state() {
    let system = fixture();
    let Some(mut resident) = backend(&system) else {
        return;
    };
    for step in [0, 2] {
        let before = resident.transfers();
        let energy = resident.observe_energy().unwrap();
        let after = resident.transfers();
        assert_eq!(resident.step(), step);
        assert_eq!(after.uploaded_bytes, before.uploaded_bytes);
        assert_eq!(after.readback_bytes - before.readback_bytes, 12);
        assert_eq!(after.compute_submissions - before.compute_submissions, 1);
        let full = resident.observe().unwrap();
        for (compact, explicit) in [
            (energy.kinetic, full.kinetic),
            (energy.potential, full.potential),
            (energy.virial, full.virial),
        ] {
            assert!((compact - explicit).abs() <= 2e-6 * explicit.abs().max(1.0));
        }
        if step == 0 {
            resident.advance(2).unwrap();
        }
    }
}

#[test]
fn resident_reports_unrepresentable_total_energy_at_step_zero() {
    let mut system = lattice::fcc(1.64, [4, 4, 4], "Ar");
    system.masses.fill(1.0);
    for velocity in system.velocities.as_chunks_mut::<3>().0 {
        velocity[0] = 2e18;
    }
    let Some(mut resident) = backend_with(&system, 0.0, 0.001) else {
        return;
    };
    let before = resident.transfers();
    assert!(resident.observe_energy().is_err());
    let after = resident.transfers();
    assert_eq!(resident.step(), 0);
    assert_eq!(after.uploaded_bytes, before.uploaded_bytes);
    assert_eq!(after.readback_bytes - before.readback_bytes, 12);
    assert_eq!(after.compute_submissions - before.compute_submissions, 1);
    let explicit = resident.observe().unwrap();
    assert!(explicit.kinetic.is_finite() && explicit.kinetic > f64::from(f32::MAX));
}
