# Validation scope and known limitations

MODENA is an early development engine. This document describes implemented
methods, their focused regression coverage, and the limits of the release.
A passing test or a completed run does not certify arbitrary inputs or
converged material properties.

## Methods with focused coverage

| Area | Implementation and evidence |
| --- | --- |
| ART-MTS (experimental) | [The dedicated CLI](research/ART_MTS_EXPERIMENT.md) checks trajectory and energy bounds for two coupled quartic oscillators. Regression tests cover partial failures, rollback and search. The periodic dimer example uses an empirical estimator. General MD certification is outside scope. |
| Pair interactions | Lennard-Jones, Buckingham, Morse, soft-sphere, and tabulated models. Force/energy and cutoff checks cover selected parameters. Tabulated energy and force share cubic Hermite interpolation, including the lower endpoint tangent extension; the legacy selector is still named `linear`. |
| Periodic geometry | [B04 directed image graphs](B04_PERIODIC_GRAPHS.md) preserve integer cell shifts under explicit resource bounds. Graph masks allow partial periodicity. Classical dynamics still requires a fully periodic cell. |
| Native CPU pair scratch | Model-owned dense O(TN) partitions, unchanged serial threshold/order, nonblocking serial fallback and bounded prebuilt snapshot lists. Warm allocation, E/F/W, resizing, composition and nested/shared-model tests; [B02 verification](B02_VERIFICATION.md) and [migration/performance limits](B02_PAIR_SCRATCH.md). |
| Benchmark-only packed pair layouts | Serial-scalar SoA/AoSoA4/Cluster4 experiment with exact logical-ID/mask and independent numerical checks. Both complete full-step protocols reject every declared comparison; production storage/dispatch/defaults are unchanged. [B03 verification and limits](B03_VERIFICATION.md), [all-case measurements](B03_PACKED_LAYOUT.md). No SIMD/parallel packed result follows. |
| Optional ASE EMT | Pinned total energy/forces/stress, seven standard EMT metals with explicit Z/masses, real units and full PBC, unconstrained fixed-cell NVE/NVT. Default one-shot and opt-in persistent sessions share physical identity/checkpoints. Displaced orthorhombic/skew Cu parity, derivatives, translation, restart and session failure/cleanup checks against installed EMT; [B01 reference](B01_VERIFICATION.md), [B09 transport evidence](B09_VERIFICATION.md). |
| MODENA as ASE calculator | Optional native shifted-force single-species LJ energy/forces through the strict snapshot CLI; full PBC and positive diagonal orthorhombic cells only. Independent analytic pair/finite-difference checks and cache/failure/input validation; no tensor stress, charge/spin, constraints or general calculator selection. [B09 scope](B09_VERIFICATION.md). |
| NVE | Velocity-Verlet, with short energy/momentum tests and a timestep convergence check. Pair and direct-Ewald paths support orthorhombic and triclinic periodic cells. |
| NVT | Stochastic velocity rescaling, Langevin BAOAB, and Nosé–Hoover chains. Coverage includes conditional/stationary kinetic moments, free-atom Maxwell variance, selected constrained sampling, and extended-Hamiltonian checks. |
| Molecular models | Bond/angle/dihedral terms, explicit topology weights and exceptions, typed XYZ, SHAKE/RATTLE, and rigid-water projection. Force gradients, constraint errors, and selected rigid-rotation statistics are checked. |
| Electrostatics | Direct Ewald and orthorhombic SPME. Checks include force/energy gradients, strain virials, background/exclusion terms, and mesh refinement against direct Ewald for selected charged configurations. |
| Offline SPME calibration | The [initial B05 campaign](scientific-hardening/B05-SPME-RESULTS.md) selected no new default. In [separate neutral 64- and 216-ion comparisons](scientific-hardening/B05-NEUTRAL-IONIC-FOLLOWUP.md), tuned direct Ewald was faster at matched `1e-3` accuracy. No tested mesh met every `1e-4` criterion. |
| Pressure coupling | Isotropic Monte Carlo NPT for unconstrained atoms and molecular Monte Carlo for native rigid water. Tests cover ideal-gas volume statistics, cache integrity on acceptance and rejection, and [rigid molecular moves](scientific-hardening/B08-NPT-PROTOCOL.md). |
| Diagnostic pressure | Velocity Verlet and Langevin BAOAB expose endpoint and interval observations through the Rust API and optional `run.pressure_jsonl`. A missing contribution can leave the total unavailable. See [B07 evidence](scientific-hardening/B07-RESULTS.md). |
| Restart | Runner v3 checkpoints preserve stochastic and extended state, physical identity and pressure history. Tests compare uninterrupted and split runs for selected integrators and reject inconsistent constraint histories. |

Start with [the argon examples](../examples/) and
[chemical workflows](../examples/chemical/README.md).
Representative tests are
[`sampling_hardening.rs`](../crates/modena-core/tests/sampling_hardening.rs),
[`rigid_sampling.rs`](../crates/modena-core/tests/rigid_sampling.rs),
[`force_hardening.rs`](../crates/modena-core/tests/force_hardening.rs),
[`barostat_hardening.rs`](../crates/modena-core/tests/barostat_hardening.rs), and
[`runner_hardening.rs`](../crates/modena-core/tests/runner_hardening.rs).

## Limits that affect interpretation

- **Pair scratch trades retained memory for reuse.** Warm force-sized
  allocations fall to zero, while O(TN) high-water capacity remains idle and
  process RSS can increase. A repeated local N5000/four-thread full-CLI benefit
  supports that declared case; larger/default-pool performance is uncertain,
  with regressing series retained. See [B02 evidence](B02_PAIR_SCRATCH.md).
- **External EMT checks are bounded reference checks.** They establish interface,
  conversion and derivative agreement with the same installed model, not Cu
  material accuracy, converged sampling or independent-engine parity. B09's
  local short-Cu full-run timing ratios quantify avoided repeated startup,
  not isolated steady solver speed; external cost estimates are unsupported.
  `asap_cutoff=false` only; unsupported charges/spin, partial PBC, constraints,
  NPT and composition fail. See [B01 usage/migration](B01_EXTERNAL_PROVIDER.md).
- **Pressure remains diagnostic.** The legacy CSV scalar excludes constraint
  impulses. The new endpoint uses constraint reactions and the interval uses
  mechanical impulses when available. Both passed the [neutral 32-water NVE
  comparison](scientific-hardening/B07-RESULTS.md#neutral-water-nve-pressure-window)
  with LAMMPS and direct Ewald over the registered window. The 32³ SPME mesh
  failed the conservative comparison. Overall B07 scientific acceptance failed.
- **Rigid water is the supported constrained NPT case.** Use
  `molecular_monte_carlo` with constrained Langevin BAOAB, a matching positive
  target temperature and an orthorhombic cell. Each edge must exceed twice
  the model cutoff. The runner rejects anisotropic coupling and the legacy
  piston. Berendsen coupling is for equilibration.
- **Water density remains inconclusive.** The [extended OpenMM comparison](scientific-hardening/B08-DENSITY-SAMPLING-FOLLOWUP.md)
  for 64 waters met the oxygen radial distribution and coordination margins
  at both timesteps. Four density chains had fewer than 20 effective samples.
  The minimum was 9.29. These results apply to the tested model and protocol.
- **The aluminium surrogate remains paused.** The [B10 FCC aluminium study](scientific-hardening/B10-AL-FCC-PROTOCOL.md#refined-dataset-and-model-evaluation)
  completed 28 reference geometries and added one converged compression label.
  After refitting, the uncertainty for that case still exceeded its budget
  by a factor of 302. The study provides reference tooling only.
- **Triclinic neighbor selection stays scalar by default.** The fractional
  strategy improved [measured integration blocks](scientific-hardening/B04-NATURAL-REBUILDS.md)
  on moderate cells, but fallback costs exceeded the target.
- **Mesh accuracy depends on resolution.** SPME supports orthorhombic cells.
  A finite charged mesh can exert net force under a common translation; it
  retains all center-of-mass kinetic modes. Pair/direct-Ewald dynamics remove
  three modes only when the protocol conserves initialized zero momentum;
  Langevin retains them. Compare degrees of freedom before comparing temperature.
- **Replica exchange needs broader validation.** Swap and force-cache tests
  cover mechanics, not general convergence or equilibrium distributions.
- **GPU and MPI are experimental.** The ordinary runner defaults to CPU/Rayon.
  With a GPU build, [`run --resident-gpu`](../crates/modena-cli/README.md#resident-gpu-velocity-verlet)
  uses f32 device state for fresh, single-species Lennard-Jones NVE runs of
  up to 8,192 equal-mass atoms in a fixed orthorhombic cell. The [Metal
  comparison](superpowers/specs/2026-11-29-b11-resident-gpu-design.md#reproduction-on-the-integrated-core)
  favored resident integration at 2,048 atoms. The CPU won at 256 in the
  original measurements. The [MPI library](superpowers/specs/2026-11-29-b12-mpi-local-halos-design.md)
  matched serial pair NVE trajectories on two and four ranks. At 3,072 atoms
  four ranks were slower than two on the measured host. Special-pair policies
  and changing cells remain unsupported in the MPI decomposition.
- **No general performance claim follows from the tests.** GPU tests may skip
  without an adapter. MPI needs a real multirank launch. A successful build or
  skip provides no hardware accuracy or scaling evidence.

NVE drift is one numerical diagnostic. For thermostatted or pressure-coupled
runs, system total energy changes through energy exchange; it is not the
conserved quantity. Small drift cannot establish correct ensemble sampling,
a correct force law, or converged observables.

[B06 diagnostics](B06_ENERGY_DIAGNOSTICS.md) report energy changes, maximum
excursion, range, RMS and slope at every integration step in reduced units.
The normalized excursion uses initial kinetic energy, independently of the
potential-energy zero. NVE classification requires explicit tolerances;
NVT/NPT receive `not_applicable`. The legacy endpoint-relative number is
retained for compatibility, without selecting the runner's verdict.

## Units and restart compatibility

The runner writes `MODENA_RESTART 3`. The Rust reader `load_with_stress`
also reads v1 and v2 mechanical files without pressure history. On v2
continuation the first interval lacks the initial model tensor. See the
[pressure and restart guide](releases/b07-pressure-api.md#continuing-from-checkpoints)
for legacy export and history semantics.

Real pressure now uses the exact-SI standard-atmosphere scale
68568.42296625092 per kcal/(mol Å³). Independent cold-Cu/direct ASE and native
pressure-target/compressibility checks cover the correction. Fixed-cell real
checkpoint migration accepts only the exact old pressure-factor difference;
old real pressure-coupled runs require an explicit new protocol. Reduced
configurations and fixed-cell integration mechanics are unchanged. See the
[B01 final-fix evidence](B01_VERIFICATION.md#corrected-pressure-units-and-final-fix-evidence).

Real inputs use Å, ps, kcal/mol, amu, K, elementary charge, and atm. Thermodynamic
output uses the selected units; checkpoint mechanics and conservation energies
remain reduced. Tabulated input is supplied in reduced units.

The corrected real charge normalization is
`q* = q_e sqrt(332.06371 / (sigma_Å epsilon_kcal/mol))`.
The earlier factor changed Coulomb energy by sigma². Old real electrostatic
results with sigma different from one describe a different Hamiltonian.
Normal continuation checks identity and rejects incompatible checkpoints;
state-only import is an explicit protocol change, not migration of old physics.
See [unit normalization](scientific-hardening/UNITS.md).

## Evidence and reproduction

Run `RAYON_NUM_THREADS=1 cargo test --locked --workspace` for regression
checks with the calibration fixtures' required worker count. For the
bounded numerical harness:

```bash
cargo build --locked --release --bin modena
cargo build --locked --release -p modena-core --example scientific_validation
python3 bench/validate.py --output target/scientific-smoke
```

The harness needs Python 3.11 or newer. Its output records expected values,
tolerances, and independent bases. Selected observable series additionally
report explicit burn-in, estimated autocorrelation/effective samples,
conditional approximate mean bands and spread between replicas. These
finite-series estimates and bounded checks do not validate the ensemble.

[Scientific results](scientific-hardening/RESULTS.md) and
[verification records](scientific-hardening/VERIFY.md) preserve earlier
measurements with commit and environment provenance. Their passing results
belong to the recorded revisions. New release checks must be recorded separately;
CI configuration alone is not evidence that remote CI has run.

The workspace declares Rust 1.90. CI checks the default and GPU targets and
the separate validation harness with this compiler. See the [v0.2.0
verification record](releases/v0.2.0-verification.md) for the candidate's
actual tests, environments and skips. The [v0.1.1 record](releases/v0.1.1-verification.md)
applies only to that earlier revision.

## Historical material

[Benchmark methodology](../bench/BENCHMARKS.md) and the scientific records link
raw data and earlier reports. Timings, error bounds, and explanations apply to
their recorded inputs, resources, accuracy settings, and revisions. They are
not re-established by this documentation update.

[`ARCHITECTURE.md`](../ARCHITECTURE.md), [`ROADMAP.md`](../ROADMAP.md), and older
planning notes include design intent and past status. Use this document, the
current source, and the tests for release scope.
