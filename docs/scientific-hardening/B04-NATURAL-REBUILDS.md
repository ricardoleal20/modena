# B04 follow-up for natural triclinic neighbor rebuilds

The frozen G4 campaign measured zero natural rebuilds in its required moderate-cell Verlet-skin cases. The follow-up uses the same deterministic moderate-cell snapshots of 2,048 and 8,192 atoms and keeps the 0.3 skin. It multiplies the initial zero-mean velocities by 12 and integrates with a reduced timestep of 0.002. The two replay replicas start from identical positions and velocities in a fixed cell with the same shifted-force Lennard-Jones model. `neighbor-diagnostics` selects the scalar and fractional strategies explicitly.

Run five warmup blocks and twenty measured blocks of forty complete velocity Verlet steps, with one and four Rayon threads at both sizes. Alternate which strategy runs first in each block and repeat the series with the leading order reversed. Count every natural rebuild and identify actual fractional selections. At each block boundary compare the exact ordered pairs and require positions, velocities, forces, kinetic and potential energy, and scalar virial to agree within `1e-9` using a unit scale floor. Retain sample timings even when either strategy loses.

The primary result is paired fractional/scalar wall time by measured block. At least two measured rebuilds per replica and execution of the fractional builder are required to interpret the comparison. Report paired medians and resample four adjacent blocks together for a descriptive bootstrap interval within each series. The measured workload explores the missing natural-rebuild path. The frozen small-system, fallback and unreduced-cell evaluations remain separate.

## Measured results

All eight series ran on Apple M3 Pro. Every compared pair list, position, velocity, force and sampled observable matched exactly. Each 2,048-atom replica rebuilt 30 times and each 8,192-atom replica rebuilt 36 times in 800 measured steps. Every candidate rebuild used the fractional stencil.

| Atoms | Rayon threads | Fractional/scalar median, first series | Fractional/scalar median, reverse series |
| ---: | ---: | ---: | ---: |
| 2,048 | 1 | 0.831 | 0.840 |
| 2,048 | 4 | 0.807 | 0.798 |
| 8,192 | 1 | 0.332 | 0.335 |
| 8,192 | 4 | 0.226 | 0.226 |

At 8,192 atoms the speedup was 2.99–3.01× with one thread and 4.42–4.43× with four. The bootstrap upper bound remained below 0.844 in every series. The two 2,048-atom single-thread timings exceed the original 10% noise screens. The first series had 11.53% drift between halves, and the reversed series had a relative interval width of 10.55%. Their ratios are descriptive. These timings include whole integration blocks with the parity comparison outside the clock. The host also ran the B08 water and B10 DFT jobs.

The existing instrumented G4 runner supplied twenty separate small-cell and fallback replays. With zero skin the boundary and grid-cap controls selected the scalar fallback with the expected reason on every measured build, and full steps took 1.85–1.99× the scalar request. With skin 0.3 those controls had zero measured rebuilds. Among 200 measured builds per 256-atom elongated case, 118 with zero skin and 108 with skin 0.3 selected the fractional strategy. The all-scalar gate therefore failed on both thread counts. The basis-change rebuilds completed. The combined evidence leaves broad G4 acceptance incomplete, and `Auto` selects `Scalar`. Raw control receipts and the analyzer output are in `target/b04-natural-controls/`.

## Reproduction

The measured binary used Rust 1.100.0 and core base `17c378ec`, with SHA-256 `280277faa9de3f57d1582d37a5f234ea656fe9c469ffb82848e7af47ce0c7429`. Raw CSV blocks and input hashes are in `target/b04-natural-evidence/`. Rebuild and run the experiment from the repository root.

```sh
cargo build --release --locked -p modena-core --features neighbor-diagnostics --example triclinic_nve_ladder
python3 bench/b04_natural_rebuilds.py target/release/examples/triclinic_nve_ladder target/b04-natural-rerun
```
