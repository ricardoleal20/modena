![MODENA — Molecular dynamics. Built in Rust.](assets/brand/modena-banner.png)

# MODENA

**Molecular Dynamics Engine for Numerical Atomistics.** An open-source Rust
engine for configuring, running, and inspecting classical atomistic simulations.

[![CI](https://github.com/ricardoleal20/modena/actions/workflows/ci.yml/badge.svg)](https://github.com/ricardoleal20/modena/actions/workflows/ci.yml)
[![Rust: 1.90+](https://img.shields.io/badge/Rust-1.90%2B-10262B?logo=rust&logoColor=white)](Cargo.toml)
[![Status: Early development](https://img.shields.io/badge/Status-Early_development-087F78)](docs/VALIDATED_SCOPE.md)
[![License: MIT](https://img.shields.io/badge/License-MIT-087F78.svg)](LICENSE)
[![DOI for MODENA v0.2.0](https://zenodo.org/badge/DOI/10.5281/zenodo.25116056.svg)](https://doi.org/10.5281/zenodo.25116056)

[Workbench](#modena-workbench) · [Quickstart](#build-and-run) · [Capabilities](#what-you-can-explore) ·
[Python & MCP](#choose-your-interface) · [Documentation](#documentation) ·
[Contributing](#contributing)

[MODENA Workbench](crates/modena-cli/workbench/README.md) is the official
graphical interface. Follow a simulation directly from Rust, pause at an
integration step, and inspect the particle motion behind a measurement.
Use the CLI for batch runs, the Rust library to extend the engine, Python to
configure runs or MCP to expose tools to a local client.

> **Early development · v0.2.0.** Before continuing an older simulation, see
> the [pressure and checkpoint migration notes](docs/releases/v0.2.0.md#upgrading-from-011).
> Numerical checks cover selected models and workflows. Liquid density remains inconclusive.
> Read the [validation scope and known limitations](docs/VALIDATED_SCOPE.md)
> before interpreting results.

## MODENA Workbench

With the CLI installed from this checkout, run

```sh
modena workbench
```

Your default browser opens **New simulation**. Pick **Quick run · NVE**,
rotate the FCC preview and choose **Run simulation**. Rust starts immediately.
Use **Pause** and **Step** to inspect the next integration step. After **Stop**
or completion, choose **Download report** to save the results, then **New
simulation** to change the settings. Keep the terminal open until you finish.

From the repository root with Rust 1.90+, you can also launch without installing.

```sh
cargo run --locked --release --bin modena -- workbench
```

Use `--no-open` to print the private loopback URL without opening a browser.
To load an [existing input](examples/workbench/argon.toml), use
`modena workbench -i examples/workbench/argon.toml`, open the printed URL
and press **Start**. Add `-o run.html` to generate an offline report directly.
See the [Workbench guide](crates/modena-cli/workbench/README.md) for the
builder's scope, simulation controls and sampling limits.

## Why explore MODENA?

- **A small starting point.** The default CPU/Rayon build needs Rust 1.90+;
  no MPI installation or GPU runtime is required.
- **Inspect the whole workflow.** Text-based inputs, trajectory and thermo
  outputs, and restart checkpoints make runs accessible to your own tools.
- **Build on the engine.** Rust traits and documented input wiring provide
  extension points for new models and methods.
- **Follow the evidence.** Focused numerical checks, explicit limitations, and
  reproduction instructions accompany the implemented methods.

## Build and run

Install **Rust 1.90 or newer** and Git, then run from the repository root:

```bash
git clone https://github.com/ricardoleal20/modena.git
cd modena
cargo build --locked --release --bin modena

# Validate the input configuration.
cargo run --locked --release --bin modena -- check -i examples/argon_nve.toml

# Run your first simulation.
cargo run --locked --release --bin modena -- run -i examples/argon_nve.toml
```

The [argon example](examples/argon_nve.toml) runs **256 Lennard-Jones particles
for 2,000 NVE steps** in reduced units. Output paths resolve relative to the
input file:

| Output | What to inspect |
| --- | --- |
| `examples/argon_nve_traj.xyz` | Particle positions across trajectory frames |
| `examples/argon_nve_energy.csv` | Thermodynamic values across the run |
| CLI summary | Final thermo, ensemble-aware energy errors, fluctuations and slope |

Energy error is one numerical diagnostic; it does not establish physical
accuracy or converged sampling. NVE metrics use initial kinetic energy as the
reference and remain `Uncalibrated` until tolerances are selected; NVT/NPT have
no NVE verdict. See [B06 diagnostics and sampling analysis](docs/B06_ENERGY_DIAGNOSTICS.md).

To put the CLI on your Cargo binary path from this checkout:

```bash
cargo install --locked --path crates/modena-cli
modena --help
modena check -i examples/argon_nve.toml
modena run -i examples/argon_nve.toml
```

Keep running example commands from the repository root so the input paths resolve.

## What you can explore

| Area | Implemented methods and workflows |
| --- | --- |
| Pair interactions | Lennard-Jones, Buckingham, Morse, soft-sphere, and tabulated models |
| Optional external provider | Pinned ASE EMT total energy/forces/stress for fully periodic, unconstrained fixed-cell real-unit NVE/NVT with explicit atomic numbers and masses |
| Molecular interactions | Bond, angle, and dihedral terms; topology weights and exceptions; typed XYZ input |
| Time integration & ensembles | Velocity-Verlet NVE; Langevin BAOAB, stochastic velocity rescaling, and Nosé–Hoover chains for NVT |
| Electrostatics | Direct Ewald and orthorhombic SPME |
| Constraints & pressure | SHAKE/RATTLE, rigid-water projection, isotropic Monte Carlo NPT for unconstrained atoms or native rigid water, and diagnostic pressure tensors |
| Run workflows | TOML configuration, reduced/real unit I/O, XYZ trajectories, CSV logs, optional pressure JSONL, and v3 checkpoints |

For native rigid water, use `molecular_monte_carlo` with Langevin BAOAB in an
orthorhombic cell. Other constrained NPT and anisotropic coupling remain unsupported.
Set `pressure_jsonl` under `[run]` for [diagnostic pressure observations](docs/releases/b07-pressure-api.md).
The legacy CSV pressure excludes constraint impulses.

CPU/Rayon is the default. The experimental [resident GPU mode](crates/modena-cli/README.md#resident-gpu-velocity-verlet)
requires the `gpu` feature and `modena run --resident-gpu` for supported
Lennard-Jones NVE inputs. The [MPI library](crates/modena-core/README.md)
supports rank-local pair NVE. See [method coverage and limitations](docs/VALIDATED_SCOPE.md).

The [ASE EMT guide](docs/B01_EXTERNAL_PROVIDER.md) gives optional installation,
exact-pin discovery and a short Cu input. The default starts a Python process
per evaluation. Select `transport = "persistent"` under `[model]` to reuse a
worker. [Reference checks](docs/B09_VERIFICATION.md) cover both transports.
The default native build needs no Python or ASE.

### Pick an example

| Explore | Start here |
| --- | --- |
| Adaptive time stepping (research) | [ART-MTS CLI and exercises](examples/art_mts/README.md) · [Method and benchmark](docs/research/ART_MTS_EXPERIMENT.md) |
| Your first NVE run | [Lennard-Jones argon](examples/argon_nve.toml) |
| Temperature control | [Langevin NVT](examples/argon_nvt.toml) |
| Molecular input & restart | [Chemical workflow guide](examples/chemical/README.md) |
| Charged particles | [Ionic SPME input](examples/chemical/ionic_spme.toml) |
| Isotropic pressure coupling | [Monte Carlo NPT input](examples/chemical/mc_npt.toml) |
| Fixed-volume water | [Water NVT input](examples/chemical/water_nvt.toml) |
| Rigid water with molecular volume moves | [Water NPT input](examples/chemical/water_npt.toml) |

These short examples are starting points for exploring the code, not validated
material parameter sets or equilibrium production studies.

## Choose your interface

| Interface | Use it to… | Guide |
| --- | --- | --- |
| **Workbench** | Control a live simulation, analyze trajectories and share offline reports | [Workbench guide](crates/modena-cli/workbench/README.md) |
| **CLI** | Validate TOML inputs and run simulations from a terminal or script | [modena-cli](crates/modena-cli/README.md) |
| **Rust** | Embed and extend the engine | [modena-core](crates/modena-core/README.md) · [Extension guide](docs/EXTENDING.md) |
| **Python** | Build typed configurations and collect thermodynamic rows | [Python setup & examples](python/README.md) |
| **MCP** | Expose local simulation tools to an MCP client | [modena-mcp](crates/modena-mcp/README.md) |

The Python package requires Python 3.11+ and drives a separate MODENA CLI
executable through a subprocess. Its base package has no runtime dependencies.
The MCP server runs locally with your filesystem permissions; read the
[security policy](SECURITY.md) before running untrusted inputs.

## Documentation

| Looking for… | Read |
| --- | --- |
| Methods, evidence, and current limitations | [Validation scope](docs/VALIDATED_SCOPE.md) |
| Adding a potential or wiring a new input | [Extending the engine](docs/EXTENDING.md) |
| Units and normalization | [Unit conventions](docs/scientific-hardening/UNITS.md) |
| Numerical checks and reproduction | [Scientific results](docs/scientific-hardening/RESULTS.md) · [Verification guide](docs/scientific-hardening/VERIFY.md) |
| Release history | [Changelog](CHANGELOG.md) · [v0.2.0 release notes](docs/releases/v0.2.0.md) |
| Project internals and direction | [Architecture](ARCHITECTURE.md) · [Roadmap](ROADMAP.md) |
| Icons, banner, and visual identity | [Brand assets](assets/brand/README.md) · [Design system](DESIGN.md) |

Architecture and roadmap documents include design intent and historical
status. Use the validation scope, current source, and tests for release scope.

## Contributing

Help make molecular simulation easier to inspect and extend. Documentation
improvements, small reproducible bug reports, independent numerical checks,
and focused code changes are welcome.

1. Read the [contribution guide](CONTRIBUTING.md) and
   [code of conduct](CODE_OF_CONDUCT.md).
2. Find or open an [issue](https://github.com/ricardoleal20/modena/issues).
   Discuss substantial changes before implementation.
3. Make a focused change and run the relevant checks:

```bash
RAYON_NUM_THREADS=1 cargo test --locked --workspace
cargo fmt --all -- --check
cargo clippy --locked --workspace --all-targets -- -D warnings
```

For numerical changes, include units, tolerances, and an independent basis for
the expected result. The contribution guide covers the scientific harness,
Python checks, and optional backend checks.

Need help? See [support](SUPPORT.md). For repository practices, see
[commit rules](COMMIT_RULES.md), [governance](GOVERNANCE.md), and the
[maintainer guide](docs/MAINTAINING.md).

## License and citation

MODENA is available under the [MIT license](LICENSE).
If you use MODENA in research, cite the version or commit you used.
GitHub's **Cite this repository** option reads [CITATION.cff](CITATION.cff).

> MODENA contributors (2026). *MODENA: Molecular Dynamics Engine for Numerical
> Atomistics* (v0.2.0) [Software]. Zenodo.
> [https://doi.org/10.5281/zenodo.25116056](https://doi.org/10.5281/zenodo.25116056)

To cite the project across all versions, use the
[project DOI](https://doi.org/10.5281/zenodo.25116055).
