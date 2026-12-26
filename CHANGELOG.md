# Changelog

## Unreleased

- Launch the official graphical interface with `modena workbench`. The CLI
  opens a local browser where you can configure and run NVE or NVT argon
  simulations, download the input TOML and start another run. Add `--no-open`
  for manual access. Existing files work with `-i`.
- Stream CPU simulations directly from Rust with pause, single-step, resume,
  stop and pacing controls. Add offline trajectory reports, analysis, XYZ
  and CSV monitoring and exports.
- Add `Simulation::run_controlled` and `trajectory_snapshot` for step-boundary
  decisions and inspection without changing the existing output schedule.

## 0.2.0 — 2026-12-12 (prerelease)

See the [upgrade guide](docs/releases/v0.2.0.md#upgrading-from-011) before
continuing a 0.1.1 run.

### Pressure, sampling and restart

- Add B07 endpoint and interval pressure tensors, optional `run.pressure_jsonl`
  and stress-aware `MODENA_RESTART 3` checkpoints. Preserve scalar CSV behavior
  and read older mechanical checkpoints. Reject inconsistent constraint
  histories and ambiguous periodic bond images. Pressure remains diagnostic.
  See the [API migration](docs/releases/b07-pressure-api.md) and
  [LAMMPS comparisons](docs/scientific-hardening/B07-RESULTS.md).
- **Rust API changes.** Update `Barostat::apply` to return `Result<()>`.
  Add `pressure_jsonl` and `energy_error_thresholds` to `RunSpec` literals.
  Handle `RunEvent::Pressure`, the `conservation` field of `RunEvent::Thermo`,
  the `step` field of `RunEvent::Failed`, the new `ConservationReport` fields
  and `BarostatSpec::MolecularMonteCarlo`.
- Add B08 molecular Monte Carlo volume moves for native rigid water with
  Langevin BAOAB. The [64-water comparison](docs/scientific-hardening/B08-DENSITY-SAMPLING-FOLLOWUP.md)
  met coordination and radial distribution criteria. Density remains inconclusive.
- Expose molecular NPT and pressure JSONL in the MCP schema and Python
  configuration. Update MCP capability descriptions for v3 restart.
- Implement B06 full-rate, energy-offset-invariant integration diagnostics,
  ensemble-aware advisories with optional caller-selected tolerances, CLI/Python/
  MCP reports, failure-step telemetry and observable sampling analysis with
  burn-in, autocorrelation, effective samples and replica spread.
- **Breaking real-pressure correction.** Use exact standard atmospheres
  (68568.42296625092 per kcal/(mol Å³)). Review real pressure targets and
  inverse-pressure compressibility. Reduced inputs and fixed-cell integration
  mechanics are unchanged. Fixed-cell v2 continuation accepts only the exact
  legacy pressure-factor difference. Old real pressure-coupled runs require
  a new protocol or explicit `state_only` import.

### Geometry, electrostatics and execution

- Add B04 [bounded periodic image graphs](docs/B04_PERIODIC_GRAPHS.md)
  and triclinic neighbor diagnostics. Retain the scalar default after
  [fallback measurements](docs/scientific-hardening/B04-NATURAL-REBUILDS.md).
- Add B05 offline SPME calibration and profiling. Share sine and cosine
  argument reduction in direct Ewald. Tuned direct Ewald was faster at
  matched `1e-3` accuracy on the [tested neutral cells](docs/scientific-hardening/B05-NEUTRAL-IONIC-FOLLOWUP.md).
- Add B11 opt-in [resident GPU integration](crates/modena-cli/README.md#resident-gpu-velocity-verlet)
  for single-species Lennard-Jones NVE with `run --resident-gpu`.
- Add B12 rank-local pair NVE with filtered halos and typed MPI migration.
  Preserve exact atom IDs above 2⁵³. [Two- and four-rank tests](docs/superpowers/specs/2026-11-29-b12-mpi-local-halos-design.md)
  compare trajectories with a serial reference.
- Add B03's benchmark-only scalar SoA/AoSoA4/Cluster4 full-step experiment,
  strict executable/saved-state checks and reproducible all-case rejection.
  Preserve production storage, dispatch and defaults. See
  [B03 verification and limits](docs/B03_VERIFICATION.md).
- Add B02's model-owned dense native CPU pair workspace and parallel output
  block reduction, with a nonblocking serial fallback for shared/nested calls.
  Preserve serial arithmetic and bounded snapshot neighbors. Retain O(TN)
  high-water scratch memory.
  **Breaking Rust API change.** Replace `PairForceModel { potential }` literals with
  `new` or `from_boxed`. See [B02 migration and limits](docs/B02_PAIR_SCRATCH.md)
  and [fresh local verification](docs/B02_VERIFICATION.md).

### External providers and reference workflows

- Add B10 [FCC aluminium reference and acquisition tools](docs/scientific-hardening/B10-AL-FCC-PROTOCOL.md#refined-dataset-and-model-evaluation).
  Refined Quantum ESPRESSO labels passed convergence controls. The fitted
  surrogate remained paused because uncertainty exceeded its budget.
- Add B09's opt-in persistent pinned ASE EMT sessions while retaining the
  one-shot default and unchanged physical/checkpoint identity. Session errors
  are terminal and clean up the direct child. Public Rust `AseEmtSpec` literals
  require the new `transport` field. Omitting it in TOML keeps the prior default.
- Add optional `modena.ase.ModenaCalculator` and strict native shifted-force LJ
  snapshot CLI with energy/forces only for a single species and full periodic
  orthorhombic cells. No tensor stress or general DFT/ML calculator support.
- Record [B09 transport parity and startup savings](docs/B09_VERIFICATION.md)
  for short Cu runs with pinned ASE versions.
- Reject retries and checkpoint writes on failed `Simulation` instances.
  Preserve the last good file and count only completed steps.
- Add cancellable setup via `Simulation::from_config_with_stop` and public
  `ModenaError::Cancelled`. Exhaustive error matches must handle the new variant.
  MCP honors queued/setup cancellation at safe boundaries. Resolve path-like
  relative interpreters against the input directory or MCP `work_dir` while
  preserving virtual environment symlinks.
- Add B01's optional pinned ASE EMT total provider through the real-unit runner,
  explicit atomic numbers, provider-stress virial, restart identity, CLI
  discovery, Python configuration and MCP transport. Coverage includes
  snapshot and derivative parity with the installed provider.
- **Breaking Rust API changes.** Add System and continuation atomic numbers,
  `ModelSpec::AseEmt`, `RunMetadata.provider` and
  `PressureStatus::UnconstrainedProviderStress`. Borrow or clone `RunMetadata`
  and `RunSummary`, which no longer implement `Copy`. External continuation
  requires matching runtime identity and atomic numbers. See
  [B01 migration](docs/B01_EXTERNAL_PROVIDER.md#checkpoints-and-public-api-migration).
- Emit a separate runtime metadata line with `--diagnostics-json`.
  Python's optional `RunResult.metadata` defaults to `None` with older CLIs.

### Packaging, tooling and maintenance

- Refresh Cargo dependencies, workflow actions, and the optional MCP SDK.
  Adapt benchmark and GPU APIs while retaining the Rust 1.90 compiler floor.
- Group compatible Dependabot updates and check both Cargo workspaces and the
  optional Python tooling in CI.
- Complete contribution and commit guidance, issue and pull request templates,
  conduct, security, and maintainer policies.
- Document a proposed design system and scientific interface guidance.
- Include MIT notices and discovery metadata in distributable packages.
- Correct MCP response field names to the protocol's camelCase wire format.
- Reject overflowing structure counts and invalid cost estimates with recoverable
  MCP errors. Reserve queued and running capacity atomically and validate entire
  sweeps before launching jobs.
- Rust callers of `RunManager::estimate_run_cost` now handle a `Result` so invalid
  input is reported explicitly.

## 0.1.1 — 2026-10-22 (prerelease)

### Numerical methods and workflows

- Correct stochastic velocity rescaling and constrained Langevin sampling;
  track kinetic degrees of freedom and report constraint projection failures.
- Refresh force, energy, and virial caches after changes of box or replica state.
- Interpolate tabulated energy and force with a shared Hermite polynomial.
- Use strain derivatives for Ewald/SPME virials and handle triclinic pair and
  direct-Ewald geometry.
- Add unconstrained isotropic Monte Carlo NPT with rejected-move rollback.
  Reject constrained NPT and full anisotropic coupling.
- Preserve stochastic and extended ensemble state in checkpoints; validate
  physical identity during continuation and provide explicit state-only import.
- Correct real-unit charge normalization. Earlier real electrostatic runs with
  a reference length other than one use a different Hamiltonian and are not
  interchangeable through normal continuation.
- Add typed molecular input, separate LJ/Coulomb topology weights, stricter input
  checks, and consistent Python/MCP units and metadata.
- Add focused numerical regression tests and benchmark provenance tools.
- Add independent CSVR kinetic-energy and signed-velocity regression checks.
- Respect custom Cargo target directories in the Python client, clean up
  temporary inputs on errors, and preserve CLI failures before parsing output.

### Documentation and build metadata

- Replace broad completion claims with an early development scope and explicit
  limitations.
- Document the CLI quickstart, contribution process, support, and Rust extension
  contracts; add software citation metadata.
- Use the public repository URL in Cargo metadata.
- Raise the declared Rust minimum to 1.90 to cover resolved optional GPU
  dependencies, with a CI build check for that compiler version.
- Select the MPI test executable from Cargo's artifact messages in CI.

## 0.1.0

Initial development version. Earlier reports and benchmark measurements remain
in the repository with their original provenance; they do not validate later
versions.
