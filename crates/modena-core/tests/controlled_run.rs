//! Interactive control uses the same integration loop and sampling schedule.

use std::cell::Cell;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc;

use modena_core::{RunEvent, RunSpec, Simulation, UnitSystem};

fn simulation() -> Simulation {
    Simulation::builder()
        .fcc(1.7, [3; 3], "Ar")
        .lj(1.0, 1.0, 2.4)
        .langevin(0.002, 1.0, 0.8, 19)
        .run(RunSpec {
            steps: 11,
            log_every: 2,
            trajectory_every: 3,
            ..RunSpec::default()
        })
        .build()
        .unwrap()
}

#[test]
fn blocking_between_steps_preserves_random_stream_and_full_rate_diagnostics() {
    let mut reference = simulation();
    let expected = reference.run().unwrap();
    let mut sim = simulation();
    let mut gates = Vec::new();
    let mut frames = Vec::new();
    let mut rows = Vec::new();
    let mut pressure = Vec::new();
    // A rendezvous issues one permit at a time without relying on wall time.
    let (tx, rx) = mpsc::sync_channel(0);
    let controller = std::thread::spawn(move || {
        for step in 0..11 {
            tx.send(step).unwrap();
        }
    });
    let summary = sim
        .run_controlled(
            |s| {
                assert_eq!(s.current_step(), rx.recv().unwrap());
                gates.push(s.trajectory_snapshot().unwrap());
                true
            },
            |event| match event {
                RunEvent::Frame {
                    step,
                    time,
                    positions,
                } => {
                    frames.push((*step, (*time, positions.clone())));
                }
                RunEvent::Thermo { step, .. } => rows.push(*step),
                RunEvent::Pressure { step, .. } => pressure.push(*step),
                _ => {}
            },
        )
        .unwrap();
    drop(rx); // An unexpectedly early exit must fail the sender instead of hanging.
    controller.join().unwrap();
    assert_eq!(gates.len(), 11);
    assert_eq!(rows, [0, 2, 4, 6, 8, 10]);
    assert_eq!(pressure, rows);
    assert_eq!(frames.len(), 3);
    for ((step, frame), expected_step) in frames.into_iter().zip([3, 6, 9]) {
        assert_eq!(step, expected_step);
        assert_eq!(frame, gates[step]);
    }
    assert_eq!(sim.system().positions, reference.system().positions);
    assert_eq!(sim.system().velocities, reference.system().velocities);
    assert_eq!(summary.conservation, expected.conservation);
    assert_eq!(summary.steps, expected.steps);
}

#[test]
fn zero_and_off_stride_stops_leave_the_last_completed_state_usable() {
    for stop_at in [0, 1, 5] {
        let mut sim = simulation();
        let initial_pressure_seen = Cell::new(false);
        let mut finished = Vec::new();
        let mut frames = Vec::new();
        let summary = sim
            .run_controlled(
                |s| {
                    assert!(initial_pressure_seen.get());
                    s.current_step() < stop_at
                },
                |e| match e {
                    RunEvent::Pressure { step: 0, .. } => initial_pressure_seen.set(true),
                    RunEvent::Frame { step, .. } => frames.push(*step),
                    RunEvent::Finished { summary } => finished.push(summary.steps),
                    _ => {}
                },
            )
            .unwrap();
        assert_eq!(summary.steps, stop_at);
        assert_eq!(finished, [stop_at]);
        assert_eq!(frames, (3..=stop_at).step_by(3).collect::<Vec<_>>());
        assert_eq!(sim.current_step(), stop_at);
        assert_eq!(sim.trajectory_snapshot().unwrap().0, stop_at as f64 * 0.002);
        assert_eq!(sim.run().unwrap().steps, 11);
    }
}

#[test]
fn real_snapshot_preserves_global_time_across_a_checkpoint() {
    let dir = tempfile::tempdir().unwrap();
    let deck = || {
        Simulation::builder()
            .units(UnitSystem::Real)
            .fcc(4.0, [2; 3], "Ar")
            .lj(2.0, 0.6, 3.5)
            .velocity_verlet(0.001)
            .temperature(100.0)
            .steps(7)
    };
    let mut sim = deck()
        .restart("state.chk", 100)
        .build_with_base(dir.path())
        .unwrap();
    assert_eq!(sim.trajectory_snapshot().unwrap().1[3], 2.0);
    sim.run_controlled(|s| s.current_step() < 5, |_| {})
        .unwrap();
    let snapshot = sim.trajectory_snapshot().unwrap();
    assert!((snapshot.0 - 0.005).abs() < 1e-12);
    let mut restored = deck()
        .restore("state.chk")
        .build_with_base(dir.path())
        .unwrap();
    assert_eq!(restored.trajectory_snapshot().unwrap(), snapshot);
    restored
        .run_controlled(|s| s.current_step() < 6, |_| {})
        .unwrap();
    assert!((restored.trajectory_snapshot().unwrap().0 - 0.006).abs() < 1e-12);
}

#[test]
fn streaming_stop_flag_still_takes_effect_at_the_event_boundary() {
    let mut sim = simulation();
    let stop = AtomicBool::new(false);
    let summary = sim
        .run_streaming(Some(&stop), |event| {
            if matches!(event, RunEvent::Frame { step: 3, .. }) {
                stop.store(true, Ordering::Release);
            }
        })
        .unwrap();
    assert_eq!(summary.steps, 3);
    assert_eq!(sim.current_step(), 3);
}
