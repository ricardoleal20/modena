//! Draw the frozen B08 rigid-gas chains using the production barostat kernel.

use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

use modena_core::{
    barostat::{Barostat, MolecularMonteCarloBarostat},
    constraints::{Constraints, RigidWater},
    error::Result,
    force_model::{ForceModel, Virial},
    io::input::BarostatSpec,
    neighbor::NeighborList,
    stress::ModelEvaluation,
    system::{SimBox, System},
    vec3::Vec3,
};
use serde_json::{json, Value};

const WATERS: usize = 4;
const CUTOFF: f64 = 2.0;
const BURN_IN: usize = 4_096;
const RETAINED: usize = 65_536;
const MAX_BOND_ERROR: f64 = 1e-10;
const SEEDS: [u64; 8] = [401, 402, 403, 404, 405, 406, 407, 408];
const START_VOLUMES: [f64; 8] = [128.0, 216.0, 343.0, 512.0, 512.0, 729.0, 1000.0, 1331.0];

struct IdealGas;

impl ForceModel for IdealGas {
    fn neighbor_cutoff(&self) -> Option<f64> {
        Some(CUTOFF)
    }

    fn compute(&self, _: &mut System, _: &mut Virial, _: &mut NeighborList) -> Result<f64> {
        Ok(0.0)
    }

    fn evaluate(&self, _: &mut System, _: &mut NeighborList) -> Result<ModelEvaluation> {
        Ok(ModelEvaluation::zero())
    }
}

struct Chain {
    system: System,
    constraints: Constraints,
    controller: MolecularMonteCarloBarostat,
    active_model: Box<dyn ForceModel>,
    neighbors: NeighborList,
    evaluation: ModelEvaluation,
}

impl Chain {
    fn new(seed: u64, volume: f64, alternate_images: bool) -> Result<Self> {
        let edge = volume.cbrt();
        let mut system = System::new(SimBox::cubic(edge));
        system.resize(3 * WATERS);
        system.set_constraint_count(3 * WATERS)?;
        let angle = 109.47_f64.to_radians();
        let masses = [15.9994, 1.008, 1.008];
        let offsets = [
            Vec3::zero(),
            Vec3::new(1.0, 0.0, 0.0),
            Vec3::new(angle.cos(), angle.sin(), 0.0),
        ];
        let center_offset =
            (offsets[1] * masses[1] + offsets[2] * masses[2]) * masses.iter().sum::<f64>().recip();
        let mut constraints = Constraints::default();
        for (water, fraction) in [
            [0.25, 0.25, 0.25],
            [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.75],
            [0.75, 0.75, 0.25],
        ]
        .into_iter()
        .enumerate()
        {
            let first = 3 * water;
            let center = Vec3(fraction) * edge;
            let quarter_turn = water as f64 * std::f64::consts::FRAC_PI_2;
            let (sin, cos) = quarter_turn.sin_cos();
            for (atom, offset) in offsets.iter().enumerate() {
                let Vec3([x, y, z]) = *offset - center_offset;
                let rotated = Vec3::new(cos * x - sin * y, sin * x + cos * y, z);
                let image = if alternate_images {
                    [
                        Vec3::zero(),
                        Vec3::new(edge, -edge, 0.0),
                        Vec3::new(0.0, edge, -edge),
                    ][atom]
                } else {
                    Vec3::zero()
                };
                system.set_pos(first + atom, center + rotated + image);
                system.masses[first + atom] = masses[atom];
            }
            constraints.waters.push(RigidWater {
                first,
                d_oh: 1.0,
                d_hh: 2.0 * (0.5 * angle).sin(),
            });
        }
        let spec = BarostatSpec::MolecularMonteCarlo {
            target_pressure: 0.01,
            target_temperature: 1.0,
            max_log_volume: 0.8,
            interval: 1,
            seed,
        };
        let controller = MolecularMonteCarloBarostat::new(
            &system,
            constraints.clone(),
            Box::new(IdealGas),
            &spec,
        )?;
        assert_eq!(controller.min_box_edge(), 4.0);
        Ok(Self {
            system,
            constraints,
            controller,
            active_model: Box::new(IdealGas),
            neighbors: NeighborList::new(CUTOFF),
            evaluation: ModelEvaluation::zero(),
        })
    }

    fn initial_state(&self) -> Value {
        json!({
            "cell": self.system.box_size.size.0,
            "positions": self.system.positions,
            "velocities": self.system.velocities,
            "masses": self.system.masses,
            "constraints": self.constraints,
        })
    }

    fn step(&mut self) -> Result<f64> {
        if let Some(accepted) = self.controller.evaluate_runner_move(
            &mut self.system,
            &mut self.active_model,
            &mut self.neighbors,
            &self.evaluation,
            1.0,
        )? {
            self.evaluation = accepted.model;
        }
        Ok(self.system.box_size.volume())
    }

    fn max_bond_error(&self) -> f64 {
        let mut max_error = 0.0_f64;
        for water in &self.constraints.waters {
            let o = water.first;
            for (i, j, expected) in [
                (o, o + 1, water.d_oh),
                (o, o + 2, water.d_oh),
                (o + 1, o + 2, water.d_hh),
            ] {
                let observed = self
                    .system
                    .box_size
                    .min_image(self.system.pos(j) - self.system.pos(i))
                    .norm();
                max_error = max_error.max((observed - expected).abs());
            }
        }
        max_error
    }
}

fn write_json(path: &Path, value: &Value) -> std::io::Result<()> {
    let mut out = BufWriter::new(File::create_new(path)?);
    serde_json::to_writer_pretty(&mut out, value)?;
    out.flush()
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args_os()
        .nth(1)
        .ok_or("usage: b08_ideal_water OUTPUT_DIRECTORY")?;
    let output = Path::new(&output);
    fs::create_dir(output)?;

    let mut chains: Vec<_> = SEEDS
        .into_iter()
        .zip(START_VOLUMES)
        .map(|(seed, volume)| Chain::new(seed, volume, false))
        .collect::<Result<_>>()?;
    let mut alternate = Chain::new(SEEDS[0], START_VOLUMES[0], true)?;
    for (&seed, chain) in SEEDS.iter().zip(&chains) {
        write_json(
            &output.join(format!("initial-{seed}.json")),
            &chain.initial_state(),
        )?;
    }
    write_json(
        &output.join("initial-equivalent-images.json"),
        &alternate.initial_state(),
    )?;
    write_json(
        &output.join("protocol.json"),
        &json!({
            "molecules": WATERS,
            "min_volume": chains[0].controller.min_box_edge().powi(3),
            "burn_in_attempts": BURN_IN,
            "retained_attempts": RETAINED,
            "seeds": SEEDS,
            "maximum_bond_error": MAX_BOND_ERROR,
        }),
    )?;

    let mut results = Vec::new();
    for (&seed, mut chain) in SEEDS.iter().zip(chains.drain(..)) {
        let file = format!("volumes-{seed}.f64le");
        let mut samples = BufWriter::new(File::create_new(output.join(&file))?);
        let mut maximum_bond_error = 0.0_f64;
        for attempt in 0..BURN_IN + RETAINED {
            let volume = chain.step()?;
            samples.write_all(&volume.to_le_bytes())?;
            maximum_bond_error = maximum_bond_error.max(chain.max_bond_error());
            if seed == SEEDS[0] && attempt < 1_024 {
                let alternate_volume = alternate.step()?;
                if alternate_volume.to_bits() != volume.to_bits()
                    || alternate.max_bond_error() > MAX_BOND_ERROR
                {
                    return Err(
                        format!("equivalent-image chain differs at attempt {attempt}").into(),
                    );
                }
            }
        }
        samples.flush()?;
        let state = chain.controller.checkpoint_state()?;
        results.push(json!({
            "seed": seed,
            "volume_file": file,
            "maximum_bond_error": maximum_bond_error,
            "attempted": state["attempted"],
            "accepted": state["accepted"],
            "controller_state": state,
        }));
    }
    write_json(
        &output.join("results.json"),
        &json!({"chains": results, "equivalent_image_attempts": 1024}),
    )?;
    Ok(())
}
