//! Frozen SPC/E Hamiltonian comparison fixtures and native provider evaluations.

use modena_core::{
    barostat::MolecularVolumeGeometry,
    constraints::{Constraints, RigidWater},
    ewald::EwaldForceModel,
    force_model::{ForceModel, PairForceModel},
    lattice::water_lattice,
    neighbor::{NeighborList, PairScale},
    potential::{LennardJones, LjTypeParams, MixingRule},
    spme::{SpmeForceModel, mesh_for_box},
    system::System,
    units::UnitFactors,
};
use serde_json::{Value, json};

const WATERS: usize = 64;
const CUTOFF: f64 = 5.5;
const KAPPA: f64 = 0.65;
const OH_ANGLE: f64 = 109.47;

fn evaluate(
    model: &dyn ForceModel,
    system: &mut System,
    neighbors: &mut NeighborList,
    units: UnitFactors,
) -> modena_core::error::Result<Value> {
    system.zero_forces();
    let result = model.evaluate(system, neighbors)?;
    let forces: Vec<[f64; 3]> = system
        .forces
        .as_chunks::<3>()
        .0
        .iter()
        .map(|force| force.map(|value| value * units.epsilon / units.sigma))
        .collect();
    Ok(json!({
        "energy_kcal_mol": result.energy * units.epsilon,
        "forces_kcal_mol_angstrom": forces,
    }))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let units = UnitFactors::new(3.166, 0.1554, 15.9994);
    let cutoff = units.to_reduced_length(CUTOFF);
    let kappa = KAPPA * units.sigma;
    let d_oh = units.to_reduced_length(1.0);
    let d_hh = 2.0 * d_oh * (0.5 * OH_ANGLE.to_radians()).sin();
    let waters: Vec<_> = (0..WATERS)
        .map(|water| RigidWater {
            first: 3 * water,
            d_oh,
            d_hh,
        })
        .collect();
    let pair_scales: Vec<_> = waters
        .iter()
        .flat_map(|water| {
            let o = water.first;
            [(o, o + 1), (o, o + 2), (o + 1, o + 2)]
        })
        .map(|(i, j)| PairScale {
            i,
            j,
            lj: 0.0,
            coulomb: 0.0,
        })
        .collect();
    let mut initial = water_lattice(
        WATERS,
        0.997,
        d_oh,
        OH_ANGLE,
        -0.8476 * units.charge,
        0.4238 * units.charge,
        1.0,
        units.to_reduced_mass(1.008),
        7,
        1.0 / units.sigma,
    )?;
    initial.set_constraint_count(3 * WATERS)?;
    // Break exact lattice symmetries with a reproducible rigid displacement.
    for water in &waters {
        let site = (water.first / 3) as f64;
        let offset = [site.sin(), (2.0 * site).cos(), (3.0 * site).sin()];
        for atom in water.first..water.first + 3 {
            for (axis, value) in offset.iter().enumerate() {
                initial.positions[3 * atom + axis] += units.to_reduced_length(0.13) * value;
            }
        }
    }
    initial.wrap_positions();
    let geometry = MolecularVolumeGeometry::new(
        &initial,
        Constraints {
            bonds: Vec::new(),
            waters,
        },
        cutoff,
    )?;
    let lj = PairForceModel::new(LennardJones::from_types(
        &[
            LjTypeParams {
                sigma: 1.0,
                epsilon: 1.0,
            },
            LjTypeParams {
                sigma: 1.0,
                epsilon: 0.0,
            },
        ],
        MixingRule::LorentzBerthelot,
        &[],
        cutoff,
    )?);

    let mut snapshots = Vec::new();
    for (name, ratio) in [("base", 1.0_f64), ("contracted", 0.92), ("expanded", 1.08)] {
        let mut system = geometry
            .trial(&initial, ratio.ln())?
            .ok_or("registered snapshot is outside the molecular volume domain")?;
        let positions: Vec<_> = system
            .positions
            .as_chunks::<3>()
            .0
            .iter()
            .map(|xyz| xyz.map(|value| value * units.sigma))
            .collect();
        let mut neighbors =
            NeighborList::with_pair_scales(cutoff, units.to_reduced_length(0.3), &pair_scales)?;
        let lj_result = evaluate(&lj, &mut system, &mut neighbors, units)?;
        let mut coulomb = Vec::new();
        for (method, kc) in [
            ("direct", 7.0),
            ("direct", 8.0),
            ("spme", 6.0),
            ("spme", 12.0),
        ] {
            let kcut = kc * units.sigma;
            let (model, mesh): (Box<dyn ForceModel>, _) = if method == "direct" {
                (Box::new(EwaldForceModel::new(kappa, cutoff, kcut)?), None)
            } else {
                (
                    Box::new(SpmeForceModel::new(kappa, cutoff, kcut)?),
                    Some(mesh_for_box(&system.box_size, kcut)),
                )
            };
            coulomb.push(json!({
                "method": method,
                "kspace_cutoff_inv_angstrom": kc,
                "mesh": mesh,
                "result": evaluate(model.as_ref(), &mut system, &mut neighbors, units)?,
            }));
        }
        snapshots.push(json!({
            "name": name,
            "volume_ratio": ratio,
            "cell_angstrom": system.box_size.size.0.map(|value| value * units.sigma),
            "positions_angstrom": positions,
            "lj": lj_result,
            "coulomb": coulomb,
        }));
    }
    println!(
        "{}",
        json!({
            "cutoff_angstrom": CUTOFF,
            "kappa_inv_angstrom": KAPPA,
            "snapshots": snapshots,
        })
    );
    Ok(())
}
