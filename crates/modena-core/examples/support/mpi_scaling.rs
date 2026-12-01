//! Parsing and rank statistics shared with the example's unit tests.

pub const USAGE: &str = "mpi_local_scaling <fcc-nx> <fcc-ny> <fcc-nz> <steps> [--grid RX RY RZ] [--warmup N] [--profile] [--format csv|json]";
#[cfg(feature = "mpi")]
pub const LATTICE_CONSTANT: f64 = 1.6796;
#[cfg(feature = "mpi")]
pub const CUTOFF: f64 = 2.5;
#[cfg(feature = "mpi")]
pub const SKIN: f64 = 0.35;
#[cfg(feature = "mpi")]
pub const DT: f64 = 0.002;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Options {
    pub cells: [u32; 3],
    pub steps: usize,
    pub grid: [usize; 3],
    pub warmup: usize,
    pub profile: bool,
    pub json: bool,
    pub atoms: u64,
}

impl Options {
    pub fn parse(args: &[String], ranks: usize) -> Result<Self, String> {
        if args.len() < 4 {
            return Err(USAGE.into());
        }
        let integer = |s: &str| {
            s.parse::<usize>()
                .map_err(|_| format!("invalid integer: {s}"))
        };
        let mut cells = [0; 3];
        for (axis, value) in cells.iter_mut().enumerate() {
            *value = args[axis]
                .parse::<u32>()
                .map_err(|_| "invalid FCC replicas")?;
        }
        let steps = integer(&args[3])?;
        let mut grid = None;
        let mut warmup = 20;
        let mut profile = false;
        let mut json = false;
        let mut seen = std::collections::HashSet::new();
        let mut i = 4;
        while i < args.len() {
            let option = args[i].as_str();
            if !seen.insert(option) {
                return Err(format!("duplicate option: {option}"));
            }
            let value = |offset: usize| {
                args.get(i + offset)
                    .map(String::as_str)
                    .ok_or_else(|| format!("missing value for {option}"))
            };
            match option {
                "--grid" => {
                    grid = Some([
                        integer(value(1)?)?,
                        integer(value(2)?)?,
                        integer(value(3)?)?,
                    ]);
                    i += 4;
                }
                "--warmup" => {
                    warmup = integer(value(1)?)?;
                    i += 2;
                }
                "--profile" => {
                    profile = true;
                    i += 1;
                }
                "--format" => {
                    json = match value(1)? {
                        "json" => true,
                        "csv" => false,
                        other => return Err(format!("unknown output format: {other}")),
                    };
                    i += 2;
                }
                other => return Err(format!("unknown option: {other}")),
            }
        }
        let grid = match grid {
            Some(grid) => grid,
            None => match ranks {
                1 => [1, 1, 1],
                2 => [2, 1, 1],
                4 => [2, 2, 1],
                _ => return Err("supply --grid RX RY RZ for this MPI size".into()),
            },
        };
        let product = grid.into_iter().try_fold(1usize, usize::checked_mul);
        if grid.contains(&0) || product != Some(ranks) || ranks == 0 {
            return Err("positive grid dimensions must multiply to the MPI size".into());
        }
        if steps == 0 || steps.checked_add(warmup).is_none() {
            return Err("steps must be positive and steps + warmup must fit usize".into());
        }
        if !cells
            .iter()
            .zip(grid)
            .all(|(&n, r)| n > 0 && (n as usize).is_multiple_of(r))
        {
            return Err("positive FCC replicas must be divisible by each grid dimension".into());
        }
        let atoms = cells
            .into_iter()
            .try_fold(4u64, |n, axis| n.checked_mul(axis.into()))
            .ok_or("FCC atom count overflows u64")?;
        // The mass control and all initial global IDs must remain exact.
        if atoms > (1u64 << 53) || atoms > usize::MAX as u64 / 3 {
            return Err("FCC atom count exceeds exact mass or addressable coordinate range".into());
        }
        // lattice::fcc computes its local size in u32; MPI's widest halo
        // message has three scalar words per local atom. Reject before allocation.
        let local_atoms = atoms / ranks as u64;
        if local_atoms > u32::MAX as u64 || local_atoms > i32::MAX as u64 / 3 {
            return Err("local FCC atom count exceeds lattice or MPI payload count range".into());
        }
        Ok(Self {
            cells,
            steps,
            grid,
            warmup,
            profile,
            json,
            atoms,
        })
    }

    #[cfg(feature = "mpi")]
    pub fn decomposition(
        &self,
    ) -> modena_core::error::Result<modena_core::decomp::DomainDecomposition> {
        use modena_core::{
            decomp::{DomainDecomposition, RankGrid},
            mpi_comm::MpiPairWorkspace,
            system::SimBox,
        };
        let cell = SimBox::from_array(self.cells.map(|n| LATTICE_CONSTANT * f64::from(n)));
        let decomp = DomainDecomposition::new(cell, CUTOFF, RankGrid { nr: self.grid })?;
        // Use the production halo guard, including its boundary-roundoff margin.
        MpiPairWorkspace::new(&decomp, SKIN)?;
        Ok(decomp)
    }
}

#[derive(Clone, Copy, Debug, serde::Serialize)]
pub struct RankStats {
    pub min: f64,
    pub mean: f64,
    pub max: f64,
}

pub fn rank_stats(values: &[f64]) -> RankStats {
    assert!(!values.is_empty());
    RankStats {
        min: values.iter().copied().fold(f64::INFINITY, f64::min),
        mean: values.iter().sum::<f64>() / values.len() as f64,
        max: values.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn parse(text: &str, ranks: usize) -> Result<Options, String> {
        Options::parse(
            &text
                .split_whitespace()
                .map(str::to_owned)
                .collect::<Vec<_>>(),
            ranks,
        )
    }

    #[test]
    fn legacy_defaults_and_explicit_grids() {
        assert_eq!(parse("12 8 8 200", 2).unwrap().grid, [2, 1, 1]);
        let old = parse("12 8 8 200", 4).unwrap();
        assert_eq!(
            (old.grid, old.warmup, old.profile, old.atoms),
            ([2, 2, 1], 20, false, 3072)
        );
        let slab = parse(
            "12 8 8 200 --grid 4 1 1 --profile --warmup 0 --format json",
            4,
        )
        .unwrap();
        assert_eq!(slab.grid, [4, 1, 1]);
        assert!(slab.profile && slab.json);
        assert_eq!(slab.warmup, 0);
        assert_eq!(parse("12 8 8 200 --grid 3 1 1", 3).unwrap().grid, [3, 1, 1]);
        assert_eq!(parse("12 8 8 200", 1).unwrap().grid, [1, 1, 1]);
    }

    #[test]
    fn rejects_invalid_or_ambiguous_configuration() {
        for args in [
            "",
            "12 8 8 0",
            "0 8 8 200",
            "11 8 8 200",
            "12 8 8 200 --grid 0 2 1",
            "12 8 8 200 --grid 2 2 1",
            "12 8 8 200 --grid 2 1",
            "12 8 8 200 --unknown",
            "12 8 8 200 --warmup -1",
            "12 8 8 200 --profile --profile",
            "12 8 8 200 --format yaml",
        ] {
            assert!(parse(args, 2).is_err(), "accepted {args}");
        }
        assert!(parse("12 8 8 200", 3).is_err());
        assert!(parse(&format!("12 8 8 200 --grid {} 2 2", usize::MAX), 4).is_err());
        assert!(parse(&format!("12 8 8 {} --warmup 1", usize::MAX), 2).is_err());
        assert!(parse("4294967294 4294967294 4294967294 1", 2).is_err());
        assert!(parse("1024 1024 1024 1", 1).is_err());
        assert!(parse("600 600 600 1", 1).is_err());
    }

    #[cfg(feature = "mpi")]
    #[test]
    fn validates_cutoff_plus_skin_with_production_guard() {
        assert!(parse("12 8 8 2 --grid 4 1 1", 4)
            .unwrap()
            .decomposition()
            .is_ok());
        assert!(parse("4 4 4 2 --grid 4 1 1", 4)
            .unwrap()
            .decomposition()
            .is_err());
        assert!(parse("12 8 8 2 --grid 1 1 4", 4)
            .unwrap()
            .decomposition()
            .is_ok());
    }

    #[test]
    fn rank_maxima_are_not_additive() {
        let phase_a = rank_stats(&[9.0, 1.0]);
        let phase_b = rank_stats(&[1.0, 9.0]);
        let wall = rank_stats(&[10.0, 10.0]);
        assert_eq!(wall.max, 10.0);
        assert_eq!(phase_a.max + phase_b.max, 18.0);
        assert_eq!(phase_a.mean + phase_b.mean, wall.mean);
    }
}
