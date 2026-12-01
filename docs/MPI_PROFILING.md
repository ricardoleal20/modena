# MPI local NVE profiling

This patch adds opt-in wall-clock instrumentation to the native pair NVE path.
It changes observation and benchmark configuration; it does not change the
Hamiltonian, integrator, halo admission, migration policy, neighbor policy or
pair ownership rule.

The historical [B12 evidence](superpowers/specs/2026-11-29-b12-mpi-local-halos-design.md)
and [PR #68](https://github.com/ricardoleal20/modena/pull/68) remain unchanged.
The B12 strong-scaling medians were 3.073 ms/step on two ranks and 5.851 on four
for 3,072 atoms. Those measurements used an Apple M3 Pro, Open MPI 5.0.10, and
concurrent reference workloads. They establish an observed slowdown, not its
phase attribution. New measurements must have their own output directory and
must not replace the historical table or be presented as a rerun on that host.

## Build and configure

Use Rust 1.90 or newer and a system MPI runtime **with development headers**.
For example, on Debian/Ubuntu install `libopenmpi-dev openmpi-bin`; with
Homebrew install `open-mpi`. The lockfile and dependency versions are unchanged.

```bash
cargo build --locked --release -p modena-core --features mpi --example mpi_local_scaling
export RAYON_NUM_THREADS=1

# Historical command: same FCC state, 20 warmup steps, default grid [2,1,1].
mpiexec -n 2 target/release/examples/mpi_local_scaling 12 8 8 200

# Same atom count, alternate four-rank decompositions.
mpiexec -n 4 target/release/examples/mpi_local_scaling 12 8 8 200 \
  --grid 2 2 1 --warmup 20 --profile --format json
mpiexec -n 4 target/release/examples/mpi_local_scaling 12 8 8 200 \
  --grid 4 1 1 --warmup 20 --profile --format json
mpiexec -n 4 target/release/examples/mpi_local_scaling 12 8 8 200 \
  --grid 2 1 2 --warmup 20 --profile --format json

# Weak scaling: 1,536 atoms per rank, matching B12's larger FCC box.
mpiexec -n 4 target/release/examples/mpi_local_scaling 12 16 8 200 \
  --grid 2 2 1 --profile --format json
```

Syntax:

```text
mpi_local_scaling NX NY NZ STEPS [--grid RX RY RZ] [--warmup N] [--profile] [--format csv|json]
```

Without `--grid`, one rank uses `[1,1,1]`, two use `[2,1,1]`, and four use
`[2,2,1]`. Other rank counts require an explicit grid. All positive grid
components must multiply to the MPI communicator size. Each FCC replication
count must be positive and divisible by its grid dimension. The production
halo guard checks cutoff plus skin, including its boundary-roundoff margin.
Invalid or inconsistent rank arguments are rejected collectively before the
warmup loop. Zero measured steps, duplicate flags and overflow are rejected.
Zero warmup steps are allowed. `--help` prints the syntax.

The fixed physics remains FCC argon with lattice constant 1.6796, LJ sigma and
epsilon 1, mass 1, cutoff 2.5, skin 0.35 and timestep 0.002. The original ID-based
velocities and coordinate offset are retained. Changing the decomposition
preserves the global initial state, up to coordinate floating-point roundoff.
The actual Rayon worker count is reported and must agree across ranks.

## Timing contract

`MpiLocalNve::step()` and `MpiPairWorkspace::evaluate()` retain their existing
signatures and do not read the profiling clock. The new `step_profiled()` and
`evaluate_profiled()` return `(existing_result, MpiPhaseTimings)`. The same
implementation and communication order serve both paths. No profiling
barriers or extra MPI collectives are inserted inside either path.

Durations in the Rust API are **rank-local seconds**. The benchmark accumulates
them across measured steps, then reports **microseconds per step**, with minimum,
mean and maximum of the accumulated rank values. Init and warmup are excluded.
Reporting collectives and output formatting happen after the outer timer stops.
The single pre-loop barrier is retained.

| Exclusive phase | Timed operation |
| --- | --- |
| `halo_forward_mpi` | Blocking halo count, position and integer-identity exchanges |
| `halo_reverse_mpi` | Blocking reverse-force exchanges |
| `migration_mpi` | All MPI calls inside migration: count exchange, validation guards, any-migration reduction and typed payloads |
| `reductions_mpi` | Other validation and mechanical-observable MPI reductions |
| `migration_local` | Inclusive migration duration minus its MPI calls: classification, packing, unpacking, sorting and owned-state reconstruction |
| `neighbor_rebuild` | Neighbor-list call that actually rebuilt, including its rebuild decision |
| `neighbor_check` | Neighbor-list call that reused the list without rebuilding |
| `forces` | Pair-force, potential-energy and virial accumulation kernel only |
| `halo_local` | Halo filtering, buffers, packing, local-view refresh/zeroing, force copy and reverse accumulation |
| `integration` | Velocity-Verlet drift and kick loops |
| `other` | Remaining local validation, bookkeeping and unclassified timer overhead |

The eleven phases sum to `step_total` within floating-point rounding. The outer
`wall_us_per_step` also includes return/accounting and loop overhead outside
those profiled calls. The existing `us_per_step` is the **maximum outer elapsed
time across ranks**, divided by the number of measured steps. It is not a sum
of phase maxima, nor the average of per-step maxima. A phase maximum can come
from a different rank than another phase maximum; do not add them as a critical
path estimate. JSON retains each rank's phase totals and local counters so the
slow rank can be inspected directly.

Two additional **derived subtotals** are reported:

- `communication_total = halo_forward_mpi + halo_reverse_mpi + migration_mpi + reductions_mpi`.
- `migration_total = migration_local + migration_mpi`.

These subtotals overlap in `migration_mpi`; they are not extra exclusive phases
and must not be added to each other or to the eleven-phase budget.

Blocking MPI duration includes waiting for other ranks, MPI-internal work and
receive allocation where performed by the MPI wrapper. It is not pure network
latency. For example, force imbalance can appear as longer reverse-exchange or
reduction time on another rank. Even a step with no migrating atoms still
executes migration-control collectives and can have nonzero `migration_mpi`.
Timer overhead is part of the profiled run: compare paired unprofiled runs to
estimate its observed effect; do not subtract an assumed constant.

## Output and physical controls

The first nine CSV columns preserve their original names, order and meanings;
configuration and per-phase min/mean/max columns are appended. Parsers that
require exactly nine columns must accept the extension or use JSON. Without
`--profile`, CSV phase fields are empty and JSON `profile` is `null`, rather
than fabricated zero measurements. JSON schema version 1 includes each rank's
profile, the aggregates, box replication/grid, fixed physical settings, thread
count, warmup and measured lengths.

The benchmark retains the original exact mass assertion and energy-change
measurement, additionally checks global atom count, finiteness of energy drift
and the final step index, and records energy, virial, mass and momentum.
Energy change is measured from the **end of warmup**. It is a diagnostic; a small
drift alone does not establish force correctness. The independent serial force
and trajectory regressions remain the physical acceptance tests.

`wire_bytes`, `halo_records` and `rank_rebuilds` sum the original local counters
over measured steps and ranks. `migrations` sums `migrated_atoms` over measured
steps **once**: this field is already globally reduced by the integrator.
Bytes preserve B12's scope: outgoing halo counts, forward and reverse records,
and outgoing migration records; not MPI framing, migration count collectives,
or other reductions. No new bytes are imputed from timings.

## Reproducible campaign

The standard-library runner builds the release executable with `--locked`,
keeps raw output, compiler/MPI/host metadata, source and executable hashes, exact
commands, all repeats and failure status in a **new** directory. It alternates
profiled/unprofiled runs and interleaves cases. It validates reported settings,
physical diagnostics, timing budgets and rank aggregation before producing
medians. A profile/unprofile comparison preserves exact counter semantics.

```bash
python3 bench/mpi_local_profile.py \
  --output target/mpi-profile-2026-12-01 \
  --repeats 3 --warmup 20 --steps 200 --threads 1

# Explicit strong/weak cases and Open MPI process placement.
# Use available physical cores; avoid oversubscription for performance claims.
python3 bench/mpi_local_profile.py \
  --output target/mpi-profile-pinned \
  --case 12,8,8/2,1,1 --case 12,8,8/2,2,1 \
  --case 12,8,8/4,1,1 --case 12,16,8/2,2,1 \
  --mpi-arg=--map-by --mpi-arg=core \
  --mpi-arg=--bind-to --mpi-arg=core \
  --repeats 3 --warmup 20 --steps 200 --threads 1
```

Keep the same compiler, binary, host, process placement and available cores for
paired comparisons. Record concurrent activity. Oversubscription is acceptable
for correctness smoke tests but its timings are not evidence of scaling on a
dedicated host. Strong scaling keeps the FCC replicas fixed; weak scaling must
state both replicas and atoms per rank. A geometry comparison at fixed rank
count isolates a different question from adding ranks. The runner's median
profile/unprofiled time ratio is descriptive and may fall below 1 under runtime
noise; it is not a speedup claim.

## Regression commands

```bash
cargo test --locked -p modena-core --features mpi --lib mpi_profile::tests
cargo test --locked -p modena-core --features mpi --example mpi_local_scaling
python3 -m unittest discover -s bench/tests -p test_mpi_local_profile.py -v

mkdir -p target/mpi-profile-tests
cargo test --locked -p modena-core --features mpi \
  --test mpi_decomp --test mpi_halo_workspace --test mpi_local_nve \
  --test mpi_profiling --no-run --message-format=json \
  > target/mpi-profile-tests/artifacts.jsonl
```

Select test executables from Cargo's output, not a stale wildcard in `target`:

```bash
python3 - <<'PY'
import json
import os
from pathlib import Path
import subprocess

messages = [json.loads(line) for line in
            Path('target/mpi-profile-tests/artifacts.jsonl').read_text().splitlines()]
env = {**os.environ, 'RAYON_NUM_THREADS': '1'}
for name in ('mpi_decomp', 'mpi_halo_workspace', 'mpi_local_nve', 'mpi_profiling'):
    binaries = {row['executable'] for row in messages
                if row.get('reason') == 'compiler-artifact'
                and row['target']['name'] == name
                and row['profile']['test'] and 'mpi' in row['features']
                and row.get('executable')}
    assert len(binaries) == 1, (name, binaries)
    binary = binaries.pop()
    for ranks in (2, 4):
        subprocess.run(['mpiexec', '-n', str(ranks), binary,
                        '--test-threads=1', '--nocapture'],
                       env=env, check=True, timeout=180)
PY
```

For limited-slot Open MPI CI runners, add `--oversubscribe`; this is already
configured in the MPI CI job. Do not use that setting as a performance default.
A plain single-process `cargo test` skips multirank cases and does not count as
MPI verification. The new single-test executable checks all three orientations
for two ranks and all six four-rank grids, compares profiled and normal paths
with a serial oracle, and exercises cache reuse, rebuilding, rank/periodic
crossings, empty ranks, typed IDs through `u64::MAX`, errors and recovery.
The three original MPI regression files and their physical tolerances are
unchanged. CI runs all four executables with both rank counts.
