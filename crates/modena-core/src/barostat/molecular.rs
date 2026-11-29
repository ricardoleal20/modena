use crate::constraint_stress::{constraint_geometry, ConstraintGeometry};
use crate::constraints::Constraints;
use crate::error::{ModenaError, Result};
use crate::stress::ConstraintSolverOptions;
use crate::system::{SimBox, System};
use crate::vec3::Vec3;

/// Isotropic trial geometry for a fully periodic orthorhombic system of disjoint
/// rigid water triples. Each mass-weighted center scales in fractional space
/// while the internal Cartesian offsets and velocities are preserved.
///
/// This helper does not evaluate forces or perform a Metropolis step.
pub struct MolecularVolumeGeometry {
    constraints: Constraints,
    min_box_edge: f64,
}

impl MolecularVolumeGeometry {
    /// Validate the live system and declare its volume domain. The shortest
    /// edge must strictly exceed twice the larger of `cutoff` and the longest
    /// allowed bond length. A cutoff of zero supports noninteracting systems.
    pub fn new(system: &System, constraints: Constraints, cutoff: f64) -> Result<Self> {
        if constraints.waters.is_empty() || !constraints.bonds.is_empty() {
            return Err(ModenaError::Config(
                "molecular volume geometry requires only rigid waters".into(),
            ));
        }
        if !cutoff.is_finite() || cutoff < 0. {
            return Err(ModenaError::Config(
                "molecular volume cutoff must be finite and nonnegative".into(),
            ));
        }
        constraints.validate_parameters()?;
        let longest_bond = constraints
            .waters
            .iter()
            .map(|w| w.d_oh.max(w.d_hh))
            .fold(0., f64::max);
        let squared = longest_bond * longest_bond;
        let allowed_length = (squared + squared_tolerance(squared)).sqrt().next_up();
        let min_box_edge = 2. * cutoff.max(allowed_length);
        if !min_box_edge.is_finite() {
            return Err(ModenaError::Config(
                "molecular volume edge bound is not representable".into(),
            ));
        }
        let geometry = Self {
            constraints,
            min_box_edge,
        };
        geometry.validate(system)?;
        Ok(geometry)
    }

    /// Number of disjoint water triples that cover this geometry.
    pub fn molecule_count(&self) -> usize {
        self.constraints.waters.len()
    }

    /// Exclusive lower bound on each cell edge, in reduced length units.
    pub fn min_box_edge(&self) -> f64 {
        self.min_box_edge
    }

    /// Validate the live system and construct a separate trial system.
    ///
    /// `None` denotes an ordinary rejection at the fixed edge bound. Invalid
    /// live state or unrepresentable trial geometry returns an error. If the
    /// cell rounds to its original value, the result is an unchanged clone.
    /// A changed trial has a zeroed force buffer that must be evaluated before
    /// it can replace the live system.
    pub fn trial(&self, system: &System, log_volume_delta: f64) -> Result<Option<System>> {
        let live_geometry = self.validate(system)?;
        let scale = (log_volume_delta / 3.).exp();
        if !log_volume_delta.is_finite() || !scale.is_finite() || scale <= 0. {
            return Err(geometry_error("unrepresentable log-volume proposal"));
        }
        let mut cell = system.box_size;
        cell.scale_uniform(scale);
        if cell == system.box_size {
            return Ok(Some(system.clone()));
        }
        if !valid_cell(cell) {
            return Err(geometry_error("unrepresentable trial cell"));
        }
        if !self.inside_edge_bound(cell) {
            return Ok(None);
        }

        let mut trial = system.clone();
        trial.box_size = cell;
        // B07 certifies three consecutive edges per water in the same order as
        // Constraints::waters: O–H1, O–H2, H1–H2.
        let (edges, _) = live_geometry.edges.as_chunks::<3>();
        for (water, [oh1, oh2, _]) in self.constraints.waters.iter().zip(edges) {
            let first = water.first;
            let masses = &system.masses[first..first + 3];
            let max_mass = masses.iter().copied().fold(0., f64::max);
            let relative_mass = std::array::from_fn::<_, 3, _>(|i| masses[i] / max_mass);
            let total = relative_mass.iter().sum::<f64>();
            let center_offset = oh1.reference * (relative_mass[1] / total)
                + oh2.reference * (relative_mass[2] / total);

            let anchor = system.pos(first);
            let old_lengths = system.box_size.size.0;
            let new_center = Vec3(std::array::from_fn(|k| {
                let length = old_lengths[k];
                let center = anchor.0[k].rem_euclid(length) + center_offset.0[k];
                (center.rem_euclid(length) / length) * cell.size.0[k]
            }));
            for (offset, relative) in [Vec3::zero(), oh1.reference, oh2.reference]
                .into_iter()
                .enumerate()
            {
                trial.set_pos(
                    first + offset,
                    cell.wrap(new_center + (relative - center_offset)),
                );
            }
        }

        let trial_geometry = self.validate(&trial)?;
        // Wrapping can change integer image shifts. Compare the physical bond
        // vectors, with a cell-scale rounding allowance kept below the solver's
        // absolute bond-length precision scale.
        let largest_edge = cell.size.0.into_iter().fold(1., f64::max);
        let roundoff = (128. * f64::EPSILON * largest_edge)
            .min(ConstraintSolverOptions::DEFAULT.tolerance.sqrt());
        for (old, new) in live_geometry.edges.iter().zip(&trial_geometry.edges) {
            if (new.reference - old.reference).norm() > roundoff {
                return Err(geometry_error("trial did not preserve a rigid bond vector"));
            }
        }
        trial.zero_forces();
        Ok(Some(trial))
    }

    fn inside_edge_bound(&self, cell: SimBox) -> bool {
        cell.size.0.into_iter().all(|edge| edge > self.min_box_edge)
    }

    fn validate(&self, system: &System) -> Result<ConstraintGeometry> {
        if system.box_size.is_triclinic() {
            return Err(ModenaError::Config(
                "molecular volume geometry requires an orthorhombic cell".into(),
            ));
        }
        if !valid_cell(system.box_size) || !self.inside_edge_bound(system.box_size) {
            return Err(geometry_error(
                "cell is outside the molecular volume domain",
            ));
        }
        if self.molecule_count().checked_mul(3) != Some(system.n())
            || system.constraint_count() != system.n()
        {
            return Err(geometry_error(
                "rigid waters must cover the system and match its constraint count",
            ));
        }
        if system.forces.iter().any(|force| !force.is_finite()) {
            return Err(geometry_error("nonfinite force buffer"));
        }
        let geometry = constraint_geometry(system, &self.constraints)?;
        for edge in &geometry.edges {
            let squared = edge.distance * edge.distance;
            if (edge.reference.norm2() - squared).abs() > squared_tolerance(squared) {
                return Err(geometry_error(format!(
                    "bond {}–{} does not match its rigid length",
                    edge.i, edge.j
                )));
            }
        }
        Ok(geometry)
    }
}

fn valid_cell(cell: SimBox) -> bool {
    let volume = cell.volume();
    volume.is_finite()
        && volume > 0.
        && cell
            .size
            .0
            .into_iter()
            .all(|edge| edge.is_finite() && edge > 0.)
}

fn squared_tolerance(squared: f64) -> f64 {
    // The position projector uses an absolute length-squared tolerance. The
    // relative term only allows roundoff when reconstructing that residual.
    ConstraintSolverOptions::DEFAULT.tolerance + (64. * f64::EPSILON) * squared
}

fn geometry_error(message: impl std::fmt::Display) -> ModenaError {
    ModenaError::Physics(format!("molecular volume geometry: {message}"))
}

#[cfg(test)]
mod tests {
    use super::MolecularVolumeGeometry;
    use crate::constraints::{Constraint, Constraints, RigidWater};
    use crate::system::{SimBox, System};
    use crate::vec3::Vec3;

    const EDGES: [f64; 3] = [10., 12., 14.];
    const WHOLE: [[f64; 3]; 6] = [
        [9.75, 11.8, 13.9],
        [10.55, 12.4, 13.9],
        [9.75, 11.8, 14.9],
        [0.003, 0.1, 3.5],
        [-0.597, 0.9, 3.5],
        [0.003, 0.1, 2.5],
    ];
    const BONDS: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

    fn water(first: usize) -> RigidWater {
        RigidWater {
            first,
            d_oh: 1.,
            d_hh: 2_f64.sqrt(),
        }
    }

    fn fixture() -> (System, Constraints) {
        let mut system = System::new(SimBox::from_array(EDGES));
        system.resize(6);
        system.masses.copy_from_slice(&[16., 1., 2., 18., 2., 1.]);
        system.set_constraint_count(6).unwrap();
        for (i, atom) in WHOLE.into_iter().enumerate() {
            system.set_pos(
                i,
                Vec3(std::array::from_fn(|k| atom[k].rem_euclid(EDGES[k]))),
            );
            system.set_vel(i, Vec3::new(i as f64 * 0.1, -0., 0.5));
        }
        system.forces.fill(7.);
        let constraints = Constraints {
            bonds: vec![],
            // Non-atom order is intentional. The edge ledger follows topology order.
            waters: vec![water(3), water(0)],
        };
        (system, constraints)
    }

    fn closest_axis(delta: f64, edge: f64) -> f64 {
        [delta, delta + edge, delta - edge]
            .into_iter()
            .min_by(|a, b| a.abs().total_cmp(&b.abs()))
            .unwrap()
    }

    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|v| v.to_bits()).collect()
    }

    #[test]
    fn scales_the_mass_centers_of_split_waters_without_distorting_bonds() {
        let (system, constraints) = fixture();
        let geometry = MolecularVolumeGeometry::new(&system, constraints, 3.).unwrap();
        assert_eq!(geometry.molecule_count(), 2);
        assert_eq!(geometry.min_box_edge(), 6.);
        for scale in [0.9_f64, 1.1] {
            let trial = geometry.trial(&system, 3. * scale.ln()).unwrap().unwrap();
            assert!(
                (trial.box_size.volume() / system.box_size.volume() - scale.powi(3)).abs() < 2e-14
            );
            assert_eq!(bits(&trial.velocities), bits(&system.velocities));
            assert_eq!(trial.masses, system.masses);
            assert_eq!(trial.constraint_count(), system.constraint_count());
            assert!(trial.forces.iter().all(|&f| f == 0.));
            assert_eq!(system.forces, vec![7.; 18]);
            // Water 2's stored O–H1 image changes on expansion. The physical
            // minimum-image vector is still the same (checked below).
            assert!(system.pos(4).0[0] - system.pos(3).0[0] > 0.);
            if scale > 1. {
                assert!(trial.pos(4).0[0] - trial.pos(3).0[0] < 0.);
            }
            for first in [0, 3] {
                let total_mass: f64 = system.masses[first..first + 3].iter().sum();
                for (axis, old_length) in EDGES.into_iter().enumerate() {
                    let length = trial.box_size.size.0[axis];
                    assert!((length - scale * old_length).abs() < 1e-13);
                    let mut observed_center = 0.;
                    let mut expected_center = 0.;
                    let anchor = trial.pos(first).0[axis];
                    for i in first..first + 3 {
                        let offset = closest_axis(trial.pos(i).0[axis] - anchor, length);
                        let mass = system.masses[i];
                        observed_center += mass * (anchor + offset) / total_mass;
                        expected_center += mass * WHOLE[i][axis] / total_mass;
                    }
                    let expected = expected_center.rem_euclid(old_length) * scale;
                    assert!(closest_axis(observed_center - expected, length).abs() < 1e-12);
                    for (i, j) in BONDS {
                        let delta = trial.pos(first + j).0[axis] - trial.pos(first + i).0[axis];
                        let expected = WHOLE[first + j][axis] - WHOLE[first + i][axis];
                        assert!((closest_axis(delta, length) - expected).abs() < 1e-12);
                    }
                }
            }
        }
    }

    #[test]
    fn aliases_across_many_periodic_images_have_the_same_trial_geometry() {
        let (system, constraints) = fixture();
        let geometry = MolecularVolumeGeometry::new(&system, constraints, 3.).unwrap();
        let expected = geometry.trial(&system, 0.2).unwrap().unwrap();
        let mut aliased = system.clone();
        for i in 0..aliased.n() {
            let shifts = [20 + i as i32, -22 - i as i32, 30 - i as i32];
            aliased.add_pos(
                i,
                Vec3(std::array::from_fn(|k| f64::from(shifts[k]) * EDGES[k])),
            );
        }
        let actual = geometry.trial(&aliased, 0.2).unwrap().unwrap();
        for i in 0..system.n() {
            for k in 0..3 {
                let difference = actual.pos(i).0[k] - expected.pos(i).0[k];
                assert!(closest_axis(difference, expected.box_size.size.0[k]).abs() < 1e-11);
            }
        }
    }

    #[test]
    fn rejects_below_the_fixed_bound_and_preserves_rounded_identity() {
        let (mut system, constraints) = fixture();
        // An unwrapped coordinate must survive a move whose box is unchanged.
        system.add_pos(0, Vec3::new(EDGES[0], 0., 0.));
        let geometry = MolecularVolumeGeometry::new(&system, constraints, 4.5).unwrap();
        let before = bits(&system.positions);
        assert_eq!(geometry.min_box_edge(), 9.);
        assert!(geometry
            .trial(&system, 3. * 0.89_f64.ln())
            .unwrap()
            .is_none());
        assert_eq!(bits(&system.positions), before);
        assert_eq!(system.box_size.size.0, EDGES);
        assert_eq!(system.forces, vec![7.; 18]);
        let same = geometry.trial(&system, f64::EPSILON / 4.).unwrap().unwrap();
        assert_eq!(same.box_size, system.box_size);
        assert_eq!(bits(&same.positions), before);
        assert_eq!(bits(&same.velocities), bits(&system.velocities));
        assert_eq!(bits(&same.forces), bits(&system.forces));
    }

    #[test]
    fn constrains_the_shortest_edge_by_the_rigid_bonds_without_a_pair_cutoff() {
        let (system, constraints) = fixture();
        let geometry = MolecularVolumeGeometry::new(&system, constraints, 0.).unwrap();
        assert!(geometry.min_box_edge() > 2. * 2_f64.sqrt());
        assert!(geometry.min_box_edge() < 2. * 2_f64.sqrt() + 1e-8);
        // All three proposed edges would be finite, but the shortest is too small.
        assert!(geometry
            .trial(&system, 3. * 0.27_f64.ln())
            .unwrap()
            .is_none());
    }

    #[test]
    fn rejects_wrong_topology_and_nonfinite_live_state() {
        let (system, constraints) = fixture();
        let mut missing = constraints.clone();
        missing.waters.pop();
        assert!(MolecularVolumeGeometry::new(&system, missing, 3.).is_err());
        let mut overlap = constraints.clone();
        overlap.waters[0] = water(0);
        assert!(MolecularVolumeGeometry::new(&system, overlap, 3.).is_err());
        let mut loose = constraints.clone();
        loose.bonds.push(Constraint { i: 0, j: 3, d: 1. });
        assert!(MolecularVolumeGeometry::new(&system, loose, 3.).is_err());
        let mut invalid = system.clone();
        invalid.set_constraint_count(3).unwrap();
        assert!(MolecularVolumeGeometry::new(&invalid, constraints.clone(), 3.).is_err());
        assert!(MolecularVolumeGeometry::new(&system, constraints.clone(), -3.).is_err());
        assert!(MolecularVolumeGeometry::new(&system, constraints.clone(), 5.).is_err());

        let geometry = MolecularVolumeGeometry::new(&system, constraints, 4.5).unwrap();
        assert!(geometry.trial(&system, f64::NAN).is_err());
        let mut invalid = system.clone();
        invalid.positions[0] = f64::NAN;
        assert!(geometry.trial(&invalid, -1.).is_err());
        let mut invalid = system.clone();
        invalid.forces[0] = f64::INFINITY;
        assert!(geometry.trial(&invalid, 0.).is_err());
        let mut invalid = system.clone();
        invalid.add_pos(1, Vec3::new(0.01, 0., 0.));
        assert!(geometry.trial(&invalid, 0.1).is_err());
        let mut invalid = system.clone();
        invalid.box_size = SimBox::from_array([8., 12., 14.]);
        assert!(geometry.trial(&invalid, 0.1).is_err());
        invalid.box_size = SimBox::triclinic([
            Vec3::new(10., 0., 0.),
            Vec3::new(2., 12., 0.),
            Vec3::new(0., 0., 14.),
        ]);
        assert!(geometry.trial(&invalid, 0.1).is_err());
    }
}
