# Experimental ART-MTS in MODENA

Experimental CPU implementation based on Ricardo M. Leal Lopez,
*ART-MTS: Adaptive Time-Scale Selection under Trajectory and Energy
Constraints*, manuscript dated December 2, 2026, §§2–4. The prototype started
from MODENA v0.2.0 (`70a3579`). Build this branch to use the experimental
`modena art-mts` subcommand. It has its own adaptive clock in
`modena_core::art_mts` and its own input schema. The fixed-step
`modena run` and Workbench workflows are unchanged.

## Use the implementation

From the repository root with Rust 1.90.0 and a new trace name, run

```sh
cargo run --locked --release -p modena-cli -- art-mts -i examples/art_mts/f64.toml --trace f64.csv
python3 -B bench/art_mts/audit.py f64.csv --config examples/art_mts/f64.toml
```

The second command uses Python 3.11+ and only the standard library.
[The exercises](../../examples/art_mts/README.md) explain the CLI fields,
profiling, deliberate failures, and a molecular extension.

## Numerical contract

The model has two active coordinates of unit mass, with a harmonic fast
part and a slow potential
`λ₁ q₁⁴/4 + λ₂ q₂⁴/4 + γ q₁² q₂²/2`. Frequencies are positive and
coefficients nonnegative. Units are dimensionless. The embedding puts
one particle at (32 + q₁, 32 + q₂, 32) in a cube of edge 64. The drift
is checked **before** periodic wrapping. Leaving [16,48] is a physical
error. The input rounding from storage is included in the first bound.

* The outer impulse map uses slow half kicks bracketing n native
  `VelocityVerlet` fast steps. For n = 1 it calls native full VV.
  Forces at outer endpoints are full, whereas the inner cache is fast-only.
  The implementation checks ωh/n < 2 with outward rounding. Counts are
  powers of two up to 1024. This linear stability condition alone cannot
  establish stability of the coupled nonlinear system.
* One tick is 2^-14. Only acceptance advances the integer clock. Search
  ranks stable menu pairs by cost/h, then larger h and smaller n. It tries
  unused stable terminal remainders in increasing n after the menu, even
  if the remainder is longer than an ordinary menu duration. Fixed runs
  shorten only the final step. A run can end as Completed, Limit or
  Exhausted. Only Completed is a valid terminal comparison.
* A step may have partially mutated the engine before returning Err.
  `transactional_trial` saves System and NeighborList in full and the
  Integrator checkpoint before speculative integration. A rejection or
  error restores all three. A failed restore is fatal. Work counters
  include rejected trials. Raw fixed runs never reuse a failed state.
  Panics, arbitrary provider-owned state and external I/O are outside this
  contract. The checked provider is deterministic and stateless.
* In the paper's weighted norm, the local D and common energy bound E
  must pass D ≤ εz h/(T A_T) and E ≤ B_E h/T. The code uses the
  component-energy rectangle, spectral global growth rate, local residual,
  interval impulse replay and actual stored endpoint correction. E covers
  local errors in H, E₁ and E₂ against exact continuation. Only H is
  conserved by the coupled dynamics. Interval primitives use binary64
  with outward rounding, Taylor bounds for trigonometric functions and
  a rational upper bound for exp. Invalid enclosures cannot accept.
  These are experimental implementations of the bounds in §§2–3. This
  study supplies numerical checks and does not establish a formal proof
  of the floating-point implementation.
* `interval` screens by a lower bound on the nonnegative residual terms
  and the fast defect. It caches enclosures of the harmonic map defect
  and rotations per pair. Ambiguous candidates receive the full bound.
  A trajectory bound already too large can skip the engine trial.
  `estimate` defers candidates by a floating-point heuristic, then
  revisits them before declaring exhaustion. It can change selection.
  `exhaustive` attempts stable candidates in cost order without the
  two filters. Every accepted adaptive endpoint requires both interval
  checks. Path equality is tested on the benchmark trajectories.
  Early limits and physical failures can make two searches end differently.
* `examined = proposals + skipped` and `proposals = accepted + rejected`.
  The proposal limit counts executed trials. Screened candidates and
  local interval calculations are counted separately. `fast_calls` and
  `slow_calls` count evaluations including initialization, with one
  contribution to each for a full call. They do not measure elapsed time.

## Reproduce and interpret

Use Bash on a CPU host without custom fast-math flags. The script selects
Rust 1.90.0 through rustup by default and one Rayon thread. All output
directories below must be new. Run each command independently.

```sh
bash bench/art_mts/run.sh results/first 9
bash bench/art_mts/run.sh results/replay 9 results/first/costs.json
RAYON_NUM_THREADS=1 cargo test --locked --workspace --no-fail-fast
```

1. The runner tests the core, CLI, molecular example and independent
   auditor. It builds the release binaries with Cargo.lock. The extended
   workspace command is optional. The SPME calibration fixtures require
   one Rayon thread.
2. Calibration uses two development systems, F=6 and 10, γ=0.25, with
   λ=(0.125,0.25) and its reversal. At h=1/512, each observation averages
   four runs of 64 checked fixed steps. After warm-up, 11 blocks per system
   give 22 values per n. The rounded median in ns ranks the menu.
   This is a local protocol, independent of the original timing data.
   Supplying a previous `costs.json` skips calibration. Empty costs in
   the CLI or API use the deterministic proxy 2 for n=1 and n+3 otherwise.
3. Evaluation uses F=4,16,64, q=(0.5,0.25), p=0, ω=(1,F), γ=0.5, λ=0,
   T=1/8, εz=1/256 and B_E=1/4. The main menu spans powers of two
   h=2^-4 through 2^-10 and n=1,2,4,8,16. The extended menu adds durations
   down to 2^-14. A fixed pair h=1/128, n=8 is transferred unchanged.
4. The four tuned baselines are fixed native VV or impulse MTS, with and
   without interval checks. They use the fastest eligible median of
   three batches on the extended grid for each test problem. They have
   retrospective access to the test problem. Eligibility requires completion
   and sampled trajectory and total-energy errors within the linearly
   allocated budgets. Only checked variants also enforce the local bounds.
   Each method samples its own endpoints. The grid scan time, references
   and calibration are outside the trajectory time. Frozen ART costs do
   not freeze the timing-based fixed-grid winners.
5. Methods rotate order. A warm-up sets a batch size targeting 0.5 ms,
   capped at 512 trajectories. Timings include initialization, stepping,
   selected checks and in-memory history. Profiling is a separate pass.
   RK4 uses 16 and 32 substeps per tick, with a refinement check below
   1e-9. The Python auditor independently uses a 50-digit Taylor recurrence
   at degree 20 and degree 28 with halved step. It checks each local
   defect, three local energy errors, allocated allowances, cumulative
   trajectory and total-energy drift. Refinement differences must stay
   within 1e-6 of the tested allowances. It rejects malformed, incomplete
   and inconclusive checked traces. Missing terminal data are NaN. If
   there are no accepted steps, sampled errors are also NaN.
6. Four longer runs use T=6.5, εz=1/32, B_E=1/4, h from 2^-3 through
   2^-10 and the calibrated costs. This is a subset of the manuscript's
   experiments. For periodic dimers the separate example uses an empirical
   step-doubling estimate only. No claim extends these bounds to arbitrary
   molecular potentials, thermostats, constraints, MPI, GPU or restart.

## Evidence files

| File | What it records |
| --- | --- |
| environment.txt, tests.log, build.log | Host, toolchain, repetitions and checks |
| calibration.csv, costs.json | Development observations and frozen ranking table |
| grid.csv, reference.csv | Fixed-grid observations, scan cost, RK4 and path comparisons |
| runs.csv, summary.csv | Per-batch times in ms per trajectory and medians with min/max |
| trace.csv, trace-audit.csv | Accepted states of the first repetition and independent checks |
| profiles.csv | Separate instrumented runs in ns, including a wall timer |
| exercises/ | TOML, CLI JSON, traces, checks and summary for eight cases |
| diatomic.csv, diatomic-reference.log | Periodic work, sampled defects and RK4 agreement |

A reduction in inner steps need not reduce runtime. Compare completed
runs with comparable accuracy, and state which checks and tuning
costs were included. Fully unchecked trajectories can violate the budgets.

## Reusing accepted pairs and the v1.1.0 reference

The default selector remains unchanged. With the CLI on an adaptive run,
use one of these invocations, or store `reuse = true` under `[search]` for
the second mode. Each trace filename must be new.

```sh
cargo build --locked --release -p modena-cli
./target/release/modena art-mts -i examples/art_mts/f64-reference.toml --validated-filters --trace ordered.csv
./target/release/modena art-mts -i examples/art_mts/f64-reference.toml --reuse --trace warm.csv
```

The source for the two optional rejection tests and the 25 inputs is
[art-mts-method v1.1.0](https://github.com/ricardoleal20/art-mts-method/tree/f71aa66b96045ef0cdd1e2275fa3ee198bf312c0)
by Ricardo M. Leal Lopez. See the upstream `experiments/validated_screen.py`
and `experiments/screened_selector.py`. The [MIT notice](../../crates/modena-core/examples/art_mts/LICENSE-art-mts-method)
accompanies this adaptation.

* `--validated-filters` enables both opt-in rejection tests. The global
  test uses H₀ − B_E and the nonnegative quartic envelope to bound the
  splitting contribution below by C h³. A duration is excluded for all n
  only if C h² exceeds the trajectory rate. The test applies to remainders
  at their actual duration. The pretrial energy test rejects if
  2 max(H(x) − τ,0) d_floor² > τ², with τ = B_E h/T. An inconclusive
  test defers to the regular checks. Use `screen = "interval"` to retain
  the validated cost ordering. The estimate screen already reorders pairs.
* MODENA continues to use the v2 Rust interval certificate described above.
  Its direct harmonic defect and endpoint-anchored E differ from the Python
  engine's minimum over two fast bounds and multiple energy bounds. The
  Rust energy filter uses the pre-map upper d already included in its final
  D as a lower bound on that implemented D. The proof specific to this
  certificate is in `filters.rs`. The filter does not bound the actual error
  from below. The MODENA box embedding also changes rounding. Expect small
  differences in stored states and possibly different accepted steps.
* `--reuse` adds a MODENA scheduling experiment to both tests. Per solve,
  remember indices of the last and cheapest accepted menu pairs. When
  they differ, the existing estimator can favor the cheaper pair if it
  fits and predicts sufficient margin. Otherwise try the last pair if
  it fits. At most one pair is promoted. Every 16 accepted steps reopen
  the ranked menu. These choices are experimental additions to v1.1.0.
  A promoted pair must pass fresh interval, stability, rounding, trajectory
  and energy checks. Only the pair choice is reused. Cached harmonic
  constants remain state independent. Do not reuse previous forces, states
  or certificates as acceptance evidence. A failed hint falls through
  to the remaining ordinary menu without duplicate trials. Limits, physical
  errors and rollback failures retain their existing semantics.
  The accepted path, smallest cost and completion are not guaranteed to
  match the strict selector. Shortcuts are rejected for fixed and
  exhaustive policies. The Rust API exposes `Options::{reuse, global_screen,
  pretrial_energy}` independently for ablations. Set all three to true
  for CLI-equivalent reuse.

### Paired benchmark

```sh
bash bench/art_mts/reuse.sh comparison 60
# Optional Linux affinity on a CPU available to the process
ART_MTS_CPU=3 bash bench/art_mts/reuse.sh pinned 60
```

The script builds and tests the opt-in code, times six arms and verifies
the CLI against the F64 Rust traces. Python 3.11+ with only the standard
library is sufficient. The committed inputs are sufficient for offline
runs after Cargo dependencies have been acquired. With a local unmodified
checkout of the source tag, verify their provenance using

```sh
python3 -I -B bench/art_mts/extract_reference110.py ../art-mts-method --check
```

[reference110.json](../../crates/modena-core/examples/art_mts/reference110.json) includes the original per-problem menu, limits, costs,
initial states, reference boxes, and interval witnesses. The driver keeps
dyadic budgets exact. The 1/50000 budgets are rounded down by stepping
to the predecessor of the nearest binary64 number. Two fixed controls
and four adaptive policies all use the same Rust engine and local tests.

| Arm | Selection |
|---|---|
| interval | Cost order, original Rust interval screening |
| filtered | Cost order with both v1.1.0 rejection tests |
| reuse_only | History hints with original interval screening |
| reuse | History hints and both v1.1.0 tests |
| mts_tuned | Fastest completed checked split pair in the case menu, n > 1 |
| fixed_archive | Fixed pair from the upstream interval experiment, possibly n = 1 |

The grid in `grid.csv` records nine batch times per completed split pair.
Its tuning cost is excluded. For timed comparisons a warm-up chooses a
batch targeting 0.5 ms, capped at 128 trajectories. Rows in `runs.csv`
report microseconds per integration, including setup and accepted states
in memory. Each block of six repetitions rotates a Williams design to
balance position and carry-over. `comparison.csv` gives ratios of medians
and 95% exploratory percentile intervals from 4,000 paired whole-block
resamples, conditional on the fixed pair selected. Partial blocks and
fewer than 12 repetitions yield no interval. Incomplete comparisons are
excluded. There is no multiple-comparison adjustment.

`audit.csv` checks all recorded endpoints against independent Taylor
integration and checks terminal weighted error against the archived boxes
using rational arithmetic. The two filter comparisons require identical
accepted paths, including both local bounds, for these cases. The history
comparisons allow trajectory changes. The auditor reports discrepancies
with the upstream interval endpoints and separate archived plain-screen
sweep traces. See `summary.csv` for solver work and `trace.csv` for
the first audited path per arm. Each timed batch checks its final run
against this path outside the timer. These tests support the sampled
claims only. They do not extend certification to general molecular dynamics.
