//! Matched direct-Ewald and SPME evaluations of a frozen neutral B05 snapshot.

use modena_core::{
    ewald::EwaldForceModel,
    force_model::ForceModel,
    neighbor::NeighborList,
    spme::{mesh_for_box, SpmeForceModel},
    stress::{ModelEvaluation, TensorAvailability},
    system::{SimBox, System},
    vec3::Vec3,
};
use serde::Deserialize;
use serde_json::{json, Value};
use std::{hint::black_box, time::Instant};

const A: f64 = 2.2;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Deserialize)]
struct Snapshot {
    id: String,
    cell: [f64; 3],
    positions: Vec<[f64; 3]>,
    charges: Vec<f64>,
    scales: Vec<Value>,
}

struct Measurement {
    evaluation: ModelEvaluation,
    forces: Vec<f64>,
    timing_ns: Vec<u128>,
}

fn measure(model: &dyn ForceModel, source: &System, rc: f64, timed: bool) -> Result<Measurement> {
    let mut system = source.clone();
    let mut neighbors = NeighborList::with_skin(rc, 0.3);
    let evaluation = model.evaluate(&mut system, &mut neighbors)?;
    let forces = system.forces.clone();
    let mut timing_ns = Vec::new();
    if timed {
        for _ in 0..5 {
            system.zero_forces();
            model.evaluate(&mut system, &mut neighbors)?;
        }
        for _ in 0..5 {
            let start = Instant::now();
            for _ in 0..5 {
                system.zero_forces();
                black_box(model.evaluate(&mut system, &mut neighbors)?);
                black_box(&system.forces);
            }
            timing_ns.push(start.elapsed().as_nanos() / 5);
        }
    }
    Ok(Measurement {
        evaluation,
        forces,
        timing_ns,
    })
}

fn errors(test: &Measurement, reference: &Measurement) -> Result<Value> {
    let n = reference.forces.len() as f64 / 3.0;
    let mut sum = 0.0;
    let mut scale = 0.0;
    let mut norm_max = 0.0_f64;
    for (a, b) in test
        .forces
        .as_chunks::<3>()
        .0
        .iter()
        .zip(reference.forces.as_chunks::<3>().0)
    {
        let square: f64 = a.iter().zip(b).map(|(a, b)| (a - b).powi(2)).sum();
        sum += square;
        scale += b.iter().map(|x| x * x).sum::<f64>();
        norm_max = norm_max.max(square.sqrt());
    }
    let (TensorAvailability::Complete(s1), TensorAvailability::Complete(s2)) =
        (&test.evaluation.tensor, &reference.evaluation.tensor)
    else {
        return Err("missing paired stress tensor".into());
    };
    let tensor_max =
        s1.0.iter()
            .zip(s2.0)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
    let force_rms = (sum / n).sqrt();
    Ok(json!({
        "force_rms":force_rms, "force_relative_rms": force_rms / (scale/n).sqrt().max(1e-8),
        "force_max":norm_max, "energy_per_atom":(test.evaluation.energy-reference.evaluation.energy).abs()/n,
        "virial_per_atom":(test.evaluation.scalar_virial-reference.evaluation.scalar_virial).abs()/n,
        "tensor_max_per_atom":tensor_max/n,
    }))
}

fn main() -> Result<()> {
    let path = std::env::args_os()
        .nth(1)
        .ok_or("supply a frozen neutral B05 snapshot JSON")?;
    let input: Snapshot = serde_json::from_reader(std::fs::File::open(path)?)?;
    let n = input.positions.len();
    assert!(matches!(n, 64 | 216));
    assert!(
        input.id.starts_with(&format!("cubic-{n}-neutral-"))
            || input.id.starts_with(&format!("ortho-{n}-neutral-"))
    );
    assert_eq!(input.charges.len(), n);
    assert!(input.scales.is_empty() && input.charges.iter().sum::<f64>() == 0.0);
    let rc = 0.49 * input.cell.into_iter().fold(f64::INFINITY, f64::min);
    let mesh_cutoffs: &[f64] = if n == 216 {
        &[48.0, 64.0, 80.0]
    } else {
        &[64.0, 80.0, 96.0, 128.0]
    };
    let mut rows = Vec::new();
    for shift in [[0.0; 3], [0.37, 0.61, 0.83]] {
        let mut system = System::new(SimBox::from_array(input.cell));
        system.resize(input.positions.len());
        system.charges.clone_from(&input.charges);
        for (i, position) in input.positions.iter().enumerate() {
            system.set_pos(
                i,
                Vec3(std::array::from_fn(|a| {
                    (position[a] + shift[a] * input.cell[a]).rem_euclid(input.cell[a])
                })),
            );
        }
        let baseline = measure(
            &EwaldForceModel::new(5.5 / A, rc, 64.0 / A)?,
            &system,
            rc,
            true,
        )?;
        let high = measure(
            &EwaldForceModel::new(6.0 / A, rc, 80.0 / A)?,
            &system,
            rc,
            false,
        )?;
        let convergence = errors(&baseline, &high)?;
        let mut candidates = Vec::new();
        for kappa_a in [3.0, 3.6, 4.2] {
            for &kcut_a in mesh_cutoffs {
                let candidate = SpmeForceModel::new(kappa_a / A, rc, kcut_a / A)?;
                let result = measure(&candidate, &system, rc, true)?;
                candidates.push(json!({"kappa_a":kappa_a,"kcut_a":kcut_a,
                    "method":"spme",
                    "mesh":mesh_for_box(&system.box_size,kcut_a/A),"errors":errors(&result,&high)?,
                    "timing_ns_per_eval":result.timing_ns}));
            }
        }
        for kappa_a in [2.4, 3.0, 3.6, 4.2] {
            for kcut_a in [12.0, 16.0, 20.0, 24.0, 32.0, 40.0] {
                let candidate = EwaldForceModel::new(kappa_a / A, rc, kcut_a / A)?;
                let result = measure(&candidate, &system, rc, true)?;
                candidates.push(json!({"method":"direct","kappa_a":kappa_a,"kcut_a":kcut_a,
                    "errors":errors(&result,&high)?,"timing_ns_per_eval":result.timing_ns}));
            }
        }
        rows.push(
            json!({"translation":shift,"reference_convergence":convergence,
            "direct_baseline_timing_ns_per_eval":baseline.timing_ns,"candidates":candidates}),
        );
    }
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({"fixture":input.id,"atoms":n,"real_cutoff":rc,
        "threads":rayon::current_num_threads(),"rows":rows}))?
    );
    Ok(())
}
