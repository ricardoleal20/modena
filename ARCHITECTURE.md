> Current supported domain (2026-11-05): pairs, ions, fixed-volume molecules;
> orthorhombic SPME; triclinic pair/direct Ewald. Constrained pressure is diagnostic
> without validated impulse stress. Canonical NPT uses unconstrained isotropic MC;
> anisotropic/constrained coupling is rejected. MPI/GPU are experimental pair
> backends with restricted policies/boxes, not full production acceleration.
> [Current evidence](docs/scientific-hardening/RESULTS.md).
> Optional pinned ASE EMT additionally supports fully periodic, unconstrained
> fixed-cell real-unit NVE/NVT. [B01 scope and evidence](docs/B01_EXTERNAL_PROVIDER.md).

# MODENA — Architecture & Methods

This document describes MODENA's algorithms at the precision needed for the
Methods section of a paper: the force/energy convention, neighbor search,
integration, parallel decomposition, and the two novelty features (the
agent-native interface and the conservation contract). It is a *methods*
document, not a benchmark report — for measured numbers see
`bench/BENCHMARKS.md` (single-core vs LAMMPS), `bench/scaling/SCALING.md`
(parallel scaling), and `bench/validation/VALIDATION.md` (non-LJ physics
validation).

## 1. Design overview

MODENA is a classical molecular-dynamics engine written in Rust, structured as
a Cargo workspace:

| Crate | Role |
|---|---|
| `modena-core` | Potentials, neighbor search, integrators, thermostats/barostats, electrostatics, bonded + constraints, parallel decomposition, the `ForceModel`/`Integrator` trait seams, and the streaming runner. |
| `modena-cli` | Parses TOML, runs batch jobs, and hosts MODENA Workbench, the official graphical interface. |
| `modena-mcp` | Agent-native MCP server exposing the streaming runner to LLM agents (Feature A). |
| `modena-bench` | Criterion micro-benchmarks (force kernel, integrator step, neighbor build). |

The two central abstraction seams are the `ForceModel` trait (computes all
forces + PE + virial for a configuration) and the `Integrator` trait (advances
the system one step, calling a `ForceModel`). A new potential — analytical,
many-body, or a learned ML surrogate — implements `ForceModel` and drops into
the engine without touching the integrator, thermostat, or I/O. This is the
extension point a NequIP/MACE-style model will use.

### Workbench and the integration loop

[Workbench](crates/modena-cli/workbench/README.md) owns one CPU simulation
at a time. Without an input file, the CLI binds a private loopback URL and
invokes the desktop browser launcher with that URL as a single argument.
The embedded setup form posts at most 4 KiB of JSON to the same origin.
Rust accepts a fixed set of numeric parameters and an ensemble selection.
It validates sampling budgets and builds a reduced-unit FCC argon input via
`Simulation::builder`. The same configuration feeds TOML downloads and the
CPU runner. Only the CLI can supply paths or select another model.

The builder serializes run creation and assigns a fresh URL to each run.
An active or paused simulation blocks replacement. A successful new run
replaces the previous recording in memory. Stale tabs cannot control it.
The file-based mode retains the original one-run URL and waits for Start.

The solver thread calls `Simulation::run_controlled`,
which shares the streaming integration loop. A synchronous callback before
each step waits for permission, grants a step, or ends the run cleanly. The
integrator, stochastic state and energy monitor stay alive across pauses.
Rate limiting changes wall time only.

The CLI keeps a bounded recording. At step boundaries it publishes the complete
prefix of frame and thermodynamic events. Each browser consumes deltas over
Server-Sent Events and posts commands to the same loopback origin. On reconnect,
the event ID represents the two counts already received. Socket writes occur
outside the simulation lock. A temporary snapshot at an unsampled step can
show current coordinates without adding observations to the recording.
The batch report and live download share one renderer.

### 1.1 First external total provider (B01)

`ModelSpec::AseEmt` selects a separate total-model construction path. A bundled
core-package Python resource invokes installed `ase.calculators.emt.EMT` in a
fresh no-shell process per snapshot. Explicit atomic numbers, positions and
cell rows cross protocol `modena-ase-emt-v1`; required energy/forces/stress and
the complete pinned runtime identity are validated before accumulation. Wire
units are Å/eV; the core remains reduced. Tensile-positive provider stress gives
`W=-V trace(stress)` and `UnconstrainedProviderStress` pressure metadata.

This model declares provider-managed neighbors and has no native neighbor
cutoff. Native pair/composite construction remains in its existing branch;
the total provider receives no automatic native terms. The runner permits only
real-unit fully periodic unconstrained fixed-cell NVE/NVT with supported Z,
explicit mechanical masses and `asap_cutoff=false`. Checkpoints preserve Z
and physical runtime identity; native signatures remain unchanged. Owned
provider metadata makes `RunMetadata`/`RunSummary` Clone rather than Copy.
See [B01](docs/B01_EXTERNAL_PROVIDER.md) for public API migration, transport
bounds and limitations. This one-shot reference is separate from B09 worker
persistence and does not validate a material or provide a generic ML adapter.

## 2. Force / energy convention (the conservation contract)

**Every pair potential in MODENA returns `(U, f_over_r)` such that the reported
potential energy is the exact integral of the reported force:**

```
dU/dr = −F(r),   where F(r) = f_over_r · r
```

This is enforced at the `PairPotential` trait level and verified for every
registered potential by property-based tests (`tests/property_consistency.rs`:
force = −∇U by finite differences, no NaN/Inf, continuity at the cutoff). The
consequence is that the reported NVE Hamiltonian `H = KE + PE` is consistent
with the continuous equations of motion. A finite-step symplectic integrator
has discretization error; it does not conserve that Hamiltonian exactly.
Inspect the energy-error band and its timestep convergence separately from a
secular trend. This is the conservation contract (Feature B; see §7).

### 2.1 Shifted-force form

All shipped pair potentials (Lennard-Jones, Buckingham, Morse, soft-sphere, and
tabulated) use the **shifted-force** form (Toxvaerd, 1993), which makes both the
energy and the force continuous (→0) at the cutoff:

```
U_sf(r) = U(r) − U(rc) + (r − rc)·F(rc)
F_sf(r) = F(r) − F(rc)
```

where `F(rc)` is the *raw* radial force magnitude at the cutoff. With
`f_over_r = F_sf / r`, the identity `dU_sf/dr = −F_sf` holds exactly. The
force-shifted form is what gives velocity-Verlet its good NVE conservation under
a truncated potential: the force is continuous at `rc`, so there is no impulse
as a pair crosses the cutoff.

**LAMMPS correspondence.** `lj/smooth/linear` uses the same shifted-force LJ
Hamiltonian. Both report an energy whose radial derivative matches the force;
there is no basis for the earlier claim that LAMMPS's energy was inconsistent.
Velocity-Verlet has bounded discretization error, not exact energy conservation.
The current comparison matches lattice constant, cutoff, skin, timestep and
3N-3 kinetic DOF. RNG algorithms differ, so drift differences between independent
microstates do not demonstrate engine superiority.

### 2.2 Multi-species parameters

Multi-species systems use per-type-pair `(σ, ε)` tables combined with the
Lorentz–Berthelot rule by default (`σ_ij = (σ_i+σ_j)/2`, `ε_ij = √(ε_i·ε_j)`),
with optional explicit per-pair overrides. The cutoff is uniform across all
pairs (the standard assumption for cell-list neighbor search). The per-pair
`U(rc)` and `F(rc)` are precomputed at construction, so the inner loop does one
table lookup per pair.

## 3. Neighbor search

A cell (Verlet) list with a **skin** (M7). The box is binned into cells of side
≥ `cutoff`; pairs are enumerated within each cell and its 13 forward neighbor
cells (a half list — see §4). The skin extends the bin radius by a configurable
margin so the list need not be rebuilt every step: rebuild occurs only when any
atom has moved more than half the skin since the last build, checked cheaply via
a per-atom displacement bound. The skin is set by the TOML `run.neighbor_skin`
(default `0.3`, LAMMPS's default; `0` rebuilds every step). The displacement
test uses the *minimum-image* per-atom displacement — the integrator wraps
positions into the box each step, so a raw comparison would flag every atom
that ever crossed a periodic face and force a rebuild every step. On the
864-atom LJ benchmark the default skin cuts the step cost ~2.7× (2030 → 753
µs/step). Minimum-image distances are computed against the
*global* box (the `SimBox::min_image` operation), supporting orthorhombic
periodicity. Triclinic boxes are supported at the `SimBox` seam level; the
parallel decomposition (§5) and barostats are orthorhombic-only.

## 4. Half-list force evaluation (native CPU)

`PairForceModel` evaluates the `PairPotential` over a **half neighbor list**:
each pair `(i, j)` is stored once, and Newton's third law writes both
`f_i += f_over_r·r_ij` and `f_j −= f_over_r·r_ij`. This halves the pair work
relative to a full list. Below 100,000 half pairs or in a one-thread pool, the
unchanged serial loop applies. Larger passes attempt a nonblocking lease of
model-owned scratch; contention or a poisoned lease takes the serial path.
Each useful contiguous pair partition owns a reusable `3N` force accumulator,
cleared on every pass, with local energy/virial sums. Disjoint output blocks
reduce partitions in fixed order at a fixed leased pool size, without atomics.
Pool size changes or contention fallback can change summation order. Parallel
pool shrinkage drops excess partitions; remaining atom capacities retain their
high water until model drop, so idle scratch retains O(TN) memory. See
[B02 migration, measurements and limits](docs/B02_PAIR_SCRATCH.md) and
[fresh verification](docs/B02_VERIFICATION.md). The scalar
pressure virial is accumulated as `W = Σ_ij r_ij·F_ij` (each pair once);
pressure (reduced) = `(2·KE + W)/(3V)`.

**M3 accumulate contract.** When bonded interactions or Coulomb terms are
present, a `CompositeForceModel` runs several `ForceModel`s in sequence. Each
model *accumulates* into `system.forces` and `virial` (via `add_force`); the
caller (the integrator or the composite) zeroes forces + virial once before the
pass. This lets a pair model compose with bonded / electrostatic models without
one clobbering the other.

## 5. Parallel decomposition (M9)

Spatial domain decomposition for distributed-memory (MPI) and GPU execution.

### 5.1 Ownership and the ghost halo

The orthorhombic periodic box is partitioned into a `nr[0]×nr[1]×nr[2]` grid of
subdomains — one per rank (`RankGrid`). Each rank *owns* the atoms whose centers
fall in its subdomain; atoms in the 26 periodic neighbor subdomains are imported
as read-only *ghosts* so the local pair kernel sees a complete neighborhood. The
grid is constrained (`RankGrid::balanced`) so every subdomain edge is `≥ cutoff`,
which makes a **single shell** of neighbor subdomains a sufficient ghost halo: a
pair with true minimum-image distance `< cutoff` has both partners present as
owned-or-ghost on the owning rank.

### 5.2 Work partition — equal up to floating-point summation order

Pair work is partitioned by ownership of the **lower-global-id atom**: rank `r`
evaluates pair `(i, j)` (with `gid(i) < gid(j)`) iff atom `i` is owned by `r`.
The partner `j` is either owned by `r` (a *local* pair — Newton's third law
writes both `f_i` and `f_j`) or a *ghost* on `r` (its force is written to the
local ghost-force buffer and reduced back to its owner). **Each pair has exactly
one evaluator and each atom exactly one force accumulator**, so the decomposed
force/energy/virial summed over ranks equals the serial half-list evaluation up
to floating-point summation order (the same pair set, accumulated in
rank-dependent order — the tests assert agreement at ~10⁻⁹, not bit-equality).
This is the correctness anchor verified in `tests/decomp.rs` (single- and
multi-rank == serial, halo sufficiency, post-migration match, decomposed-NVE
conservation) and across two real MPI ranks in `tests/mpi_decomp.rs`.

### 5.3 MPI halo exchange (`mpi` feature)

The distributed driver (`mpi_comm.rs`) performs the LAMMPS-style exchange each
force evaluation:

1. **Forward exchange** — each rank sends its owned atoms (position, species,
   global id, packed into one `f64` buffer) to its 26 neighbor ranks; received
   atoms become local ghosts.
2. **Local force eval** — a neighbor list over owned + ghosts (minimum-image
   against the global box); each owned atom `i` evaluates pairs `(i, j)` with
   `gid(i) < gid(j)`. Force on the owned `i` is applied directly; force on a
   ghost `j` is accumulated into a ghost-force buffer.
3. **Reverse exchange** — ghost-force buffers are sent back to the ghosts'
   owners, which sum them into their owned forces (Newton's third law across
   rank boundaries).
4. **All-reduce** — potential energy and virial are summed across ranks.

The point-to-point exchange is **deadlock-free by canonical ordering**: with
each neighbor, the higher-ranked process sends first and the lower-ranked
receives first, so no pair of blocking send/receive calls ever wait on each
other. The `LocalCommunicator` simulates `P` ranks in one process (forces
written directly to a shared `System`, so the reverse reduce is a no-op) — used
by the in-process example and the decomp unit tests, which need no MPI runtime.

**Atom migration.** After atoms cross a subdomain face, ownership is recomputed
from current positions; the migration count and re-partition are verified by
`tests/decomp.rs::ownership_migration_after_displacement`.

### 5.4 GPU pair kernel (`gpu` feature)

`GpuPairForceModel` offloads the LJ pair evaluation to a WGSL compute shader via
`wgpu`. Each thread computes one atom's force (the all-pairs form, f32): the
shifted-force energy/force matching the CPU path, half-pair energy and half-pair
virial (each pair visited twice across the two threads), and orthorhombic
minimum-image `d − box·round(d/box)`. The constructor returns `None` when no
adapter is present, so headless CI self-skips gracefully. The kernel computes in
f32 against the CPU's f64, so it is validated to single-precision agreement
(`tests/gpu_pair.rs`) and checked for NVE conservation under integration (the f32
drift tolerance is looser than the f64 CPU path but still far below any
non-conservative failure).

## 6. Integration & ensembles

**Velocity-Verlet (NVE).** The symplectic half-kick / drift / force / half-kick
form. `system.forces` holds `F(t)` on entry and `F(t+dt)` on exit, so the runner
computes forces once before the loop and the first half-kick uses the cached
`F(t)` — one force evaluation per step. With `constraints` set, SHAKE is applied
to the post-drift positions and RATTLE to the post-kick velocities (the
symplectic RATTLE scheme on the constraint manifold); tolerance 10⁻¹⁰, capped at
100 iterations.

**Langevin BAOAB (NVT).** The Leimkuhler–Matthews BAOAB splitting — a
stochastic, config-space-isotropic integrator with favorable sampling properties
at large `dt`.

**Thermostats / barostats (M5).** Velocity rescaling, Berendsen, and a Nosé–Hoover
chain for NVT; unconstrained isotropic Monte Carlo for canonical NPT. Berendsen
is equilibration only and the legacy piston is experimental. Full anisotropic
and constrained NPT are rejected. Replica
exchange (parallel tempering) is implemented as an outer driver over
independent replicas.

## 7. Novelty features

### 7.1 Feature A — agent-native interface (`modena-mcp`)

The streaming runner (`Simulation::run_streaming`) emits a step-level
`RunEvent` stream (`Started`, `Thermo`, `Frame`, `Finished`, `Failed`) and
accepts an early-stop flag. The `modena-mcp` crate exposes this over MCP, so an
LLM agent can launch a run, observe thermodynamic samples as they are
produced, and interrupt. (Frame events carry display-oriented positions whose
step is forwarded; the trajectory itself is written to disk at full precision,
exactly as in the blocking CLI path — the trajectory file is the faithful
record, the MCP layer surfaces the thermochemistry.) File output (CSV log, XYZ
trajectory) is
written exactly as in the blocking CLI path, in addition to the callback — so a
run observed by an agent produces the same on-disk artifacts as a CLI run. The
blocking `run()` is `run_streaming` with no stop flag and a no-op sink.

### 7.2 Feature B — conservation contract

The force/energy consistency invariant (§2) is encoded as a trait-level
contract and verified by property-based tests for every potential, not just the
production LJ. `EnergyMonitor` records every integration step in reduced
energy/time, independently of output cadence, using centered online moments.
`ConservationReport` carries endpoint change, maximum excursion, range, RMS and
OLS slope. Its new normalization uses initial kinetic energy and is invariant
to a constant potential-energy offset within floating-point precision. NVE
advisories require selected `run.energy_error_thresholds`; otherwise the metric
is `Uncalibrated`. Thermal/pressure coupling gets `NotApplicable`, and zero
initial kinetic energy leaves normalization unavailable. The legacy endpoint
number and legacy constructors retain their historical semantics; they do not
drive the runner's verdict. See [B06](docs/B06_ENERGY_DIAGNOSTICS.md) for the
metric definitions, API changes and separate observable sampling analysis.

## 8. Reproducibility

- **Build:** `cargo build --release` (binary `target/release/modena`).
  `RUSTFLAGS="-D warnings"`; `rust-toolchain.toml` pins the toolchain.
- **LJ vs LAMMPS:** `bench/run_comparison.sh` runs the matched pairs and emits
  `bench/results/comparison.csv`; methodology + results in
  `bench/BENCHMARKS.md`. Requires `lmp_serial` on PATH.
- **Parallel scaling:** examples under `crates/modena-core/examples/` driven by
  `mpiexec`; results in `bench/scaling/SCALING.md`.
- **Non-LJ validation:** `bench/validation/VALIDATION.md` + matched decks.
- **Tests:** `cargo test --workspace` (default); `--features mpi` and
  `--features gpu` exercise the parallel backends. `cargo fmt --check` and
  `cargo clippy --all-targets -- -D warnings` (plus the `mpi`/`gpu` feature
  variants) are CI gates.
- **CI:** `.github/workflows/ci.yml` — fmt, clippy (default+gpu), MPI job
  (`mpiexec -n 2`, `--oversubscribe` on single-slot runners), GPU compile+skip,
  build+test on ubuntu+macos, bench-compile.

All benchmark numbers in the repo are measured on the recorded hardware, never
extrapolated; configurations too slow to run are skipped and documented as such.
