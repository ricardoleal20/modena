# ART-MTS exercises

These runs use two coupled quartic oscillators of unit mass in dimensionless
units. They use a dedicated adaptive clock and energy/trajectory bounds for
that model. The usual `modena run` command is unchanged. Run from the repository
root with a fresh output directory.

```sh
cargo build --release --locked -p modena-cli
mkdir -p results
./target/release/modena art-mts -i examples/art_mts/f64.toml --trace results/f64.csv
./target/release/modena art-mts -i examples/art_mts/fixed.toml --trace results/fixed.csv
./target/release/modena art-mts -i examples/art_mts/binding.toml --trace results/binding.csv
```

## 1. Check the fast-mode resolution

Use the first two runs above. Compare the terminal clock and the energy
drift before comparing work. The adaptive case can change the inner count
at fixed outer time. This script reads the actual resolution blocks.

```sh
python3 - <<'PY'
import csv
from itertools import groupby

for name in ("f64", "fixed"):
    with open(f"results/{name}.csv") as handle:
        rows = list(csv.DictReader(handle))
    assert sum(int(r["h_ticks"]) for r in rows) == int(rows[-1]["tick"]) == 2048
    blocks = [(int(n), len(list(g))) for n, g in groupby(rows, key=lambda r: r["n"])]
    print(name, "outer steps", len(rows), "inner steps", sum(int(r["n"]) for r in rows))
    print("blocks (inner count, length)", blocks)
    print("largest sampled |ΔH|", max(float(r["abs_delta_h"]) for r in rows))
PY
```

An inner-step count is a work metric. Time the full trajectory separately
to include search and verification. To exercise native velocity Verlet, copy
`fixed.toml` and set `inner = 1`, `ticks = 2` and `max_steps = 1024`.
For either fixed case, `certified = false` runs the conventional baseline
without the bound checks. A baseline can complete while exceeding the budgets.

## 2. Make the energy test bind

In the binding example the self-interaction terms are nonzero and the
energy allowance is small. Inspect `rejected` in the summary. The trace
contains accepted endpoints only. In a copy of the TOML, set
`energy = 0.25` and compare `rejected`, `accepted`, and
`max_abs_energy_drift`. Changing the energy allowance also changes the
propagation factor.

## 3. Examine a failed selection

The following example deliberately exits with a nonzero status.

```sh
./target/release/modena art-mts -i examples/art_mts/exhausted.toml
```

With a single transferred pair the run should report `exhausted` at tick
zero with unchanged initial state. In a copy of `fixed.toml` set
`max_steps = 1` to see how `limit` differs. The prefix then ends at tick 16.
Always check the status before comparing terminal errors.

## Configuration and output

- `[system]` contains `omega`, `lambda`, `gamma`, `q` and `p`. All except
  `gamma` are two-element arrays. Frequencies must be positive and quartic
  coefficients nonnegative. Diagnostics use the original initial
  positions. The first interval check includes any embedding roundoff.
- `[budget]` sets `horizon_ticks`, positive absolute `trajectory` and
  `energy` budgets, and positive `max_steps` and `max_proposals` limits.
  A tick is exactly 2^-14. The step limit counts accepted steps. The
  proposal limit counts numerical trials, including rejected ones.
- `[search]` for `policy = "adaptive"` requires the distinct outer durations
  in `outer_ticks`, distinct powers of two in `inner`, and a `screen` of
  `"estimate"`, `"interval"` or `"exhaustive"`. A candidate still needs
  the interval checks after passing an estimate. To freeze the ranking
  from calibration, supply `costs` as positive integer pairs of inner
  count and cost in a common unit, one per inner count. For instance,
  `inner = [1, 2]` can use `costs = [[1, 100], [2, 115]]`. These illustrative
  numbers are arbitrary. Omitting costs uses the core's deterministic proxy.
- The optional `[search]` boolean `reuse` defaults to `false`. Set it to
  `true` or supply `--reuse` to enable both filters and prioritize a
  previously accepted pair. Use `--validated-filters` alone with reuse disabled
  to enable both filters in the existing search order. Both switches
  require an adaptive search with `"estimate"` or `"interval"`.
- With `policy = "fixed"`, replace the adaptive fields by one outer duration
  `ticks`, a single `inner` count and an explicit boolean `certified`.
- Unknown fields are errors. The CLI accepts up to 64 KiB of TOML, 4,096
  menu pairs and a `max_steps` setting up to 1,000,000. These bounds help
  limit in-memory traces. They do not bound CPU time.
- Each run prints one JSON object on stdout. It records the input,
  reached time, last state, maximum absolute observed energy drift and work
  counters. The `certificates` counter measures interval local calculations.
  The `examined` counter covers menu candidates considered. The `proposals`
  counter covers executed trials. Diagnostics go to stderr. Only a completed
  run has a successful exit code. Invalid inputs do not produce a summary.
- The JSON `search` object records the input settings. Top-level booleans
  `reuse`, `global_screen` and `pretrial_energy` reflect the effective
  options after the command line is applied. Keep the summary with the
  trace because the CSV method identifies the underlying search.
- Add `--profile` for diagnostic `phases_ns` timers. They cover filtering,
  local bounds, numerical trials and the transaction wrapper. They exclude
  setup and bookkeeping and perturb timing, so leave them off for speed runs.
- The optional `--trace` path is relative to the working directory. Its
  parent must exist and the file must be new. Each CSV row contains one
  accepted endpoint, its tick, outer and inner resolution, state, local
  bounds D and E, energy and absolute drift. Unchecked runs leave D and E
  empty. These local bounds and the observed global drift are different
  quantities. Use `tick` to align traces, since their row counts can differ.

Run the CLI regression suite with
`cargo test --locked -p modena-cli --test art_mts`.

## 4. Follow the slow mode over a longer horizon

Run `period.toml` with the CLI for F=8, T=6.5 and a trajectory budget of
1/32. Compare the accepted inner counts and the largest energy drift with
the case where both entries of `lambda` are 0.125. The complete runner
performs both experiments and the F=4 and F=16 variants with the same
calibrated table. It stores each generated TOML next to its JSON and CSV.

## 5. Move to periodic dimers

```sh
cargo run --locked --release -p modena-core --example art_mts_diatomic
```

Look at rejected trials and force calls for both step-doubling variants.
The second tries the last accepted pair first. Compare both against
fixed r-RESPA and Verlet at 128 ticks. The oscillator bounds do not apply
to these periodic molecules. The example checks the actual endpoints
against a refined RK4 reference, force caches and total momentum.

## 6. Separate rejection filters from reuse

Run these commands after the three initial exercises. Compare the accepted
CSV records byte for byte, then inspect the JSON work counters.

```sh
for name in f64 binding; do
    ./target/release/modena art-mts -i "examples/art_mts/$name.toml" \
        --validated-filters --trace "results/$name-filters.csv"
    cmp "results/$name.csv" "results/$name-filters.csv"
    ./target/release/modena art-mts -i "examples/art_mts/$name.toml" \
        --reuse --trace "results/$name-reuse.csv"
done
```

The [ART-MTS v1.1.0 reference](https://github.com/ricardoleal20/art-mts-method/blob/v1.1.0/experiments/README.md#test-the-two-experimental-rejection-filters)
offers two independent rejection tests. MODENA's `--validated-filters`
enables both for its interval certificate. The implementation uses its own
fast defect bound. It preserves the order of survivors within the chosen
search. Use `screen = "interval"` for cost order. The default examples use
`"estimate"`, which can already defer candidates.

- On F64, inspect `global_durations` for the number of distinct outer
  durations excluded across all inner counts. The energy test can be
  bypassed entirely when the budgets rule out any energy exclusion.
- On the binding case, compare `pretrial_checks` and `pretrial_reject` with
  `proposals` and `rejected`. A pretrial exclusion avoids a numerical trial,
  so it does not consume the proposal limit. With tight limits, this can
  change whether a run completes.

`--reuse` adds a MODENA scheduling experiment to those filters. The solver
remembers the last accepted pair and the cheapest previously accepted pair.
If the cheaper choice fits and its estimated defect is small enough,
it gets priority. Otherwise the solver tries the last pair if it fits.
Both need fresh interval and endpoint checks. A failed bound or rejected
trial returns to the remaining menu. A physical error aborts. The solver
starts from the ranked menu every 16 accepted steps. Compare
`reuse_hits` with `reuse_attempts`, then inspect `examined`, `inner_steps`
and `max_abs_energy_drift`. A smaller search can require more inner work
and change the accepted endpoints. Measure elapsed times independently.

## Run and audit the full experiment

```sh
bash bench/art_mts/run.sh results/experiment 9
bash bench/art_mts/run.sh results/replay 9 results/experiment/costs.json
```

The runner requires Bash, Rust 1.90 and Python 3.11+ with the standard
library. A deliberate nonzero CLI exit in the exhaustion exercise is
checked and handled. See [method and output guide](../../docs/research/ART_MTS_EXPERIMENT.md).

## Reproduce the v1.1.0 comparison

`f64-reference.toml` contains the upstream F64 costs and uses interval
ordering. The quick switch can be used without editing this input.

```sh
cargo run --locked --release -p modena-cli -- art-mts -i examples/art_mts/f64-reference.toml --reuse
bash bench/art_mts/reuse.sh comparison 60
```

The [paired benchmark](../../docs/research/ART_MTS_EXPERIMENT.md#paired-benchmark)
runs all 25 archived cases, including tuned and archived fixed controls.
