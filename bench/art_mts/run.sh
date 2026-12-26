#!/usr/bin/env bash
# Usage from repository root: bash bench/art_mts/run.sh NEW_DIR [REPS] [COSTS_JSON]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
out="${1:-art-mts-results}"
reps="${2:-9}"
if (( $# > 3 )) || ! [[ $reps =~ ^([3-9]|[1-9][0-9]|10[01])$ ]]; then
  echo 'Expected a new output directory, 3..101 repetitions and optional costs.json' >&2
  exit 2
fi
costs=()
if (( $# == 3 )); then
  [[ -f "$3" ]] || { echo 'Cost table not found' >&2; exit 2; }
  costs+=("$3")
fi
export RAYON_NUM_THREADS=1 RUSTUP_TOOLCHAIN="${RUSTUP_TOOLCHAIN:-1.90.0}"
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
python3 -B -c 'import tomllib' || { echo 'Use Python 3.11 or newer' >&2; exit 2; }
mkdir -p -- "$(dirname "$out")"
mkdir -- "$out" || { echo 'Use a new output directory' >&2; exit 2; }
{
  if test -e .git && command -v git >/dev/null; then
    git rev-parse HEAD
    git diff --quiet HEAD || echo 'Tracked files differ from HEAD'
  else
    echo 'Source archive'
  fi
  rustc --version --verbose
  cargo --version
  python3 -V
  uname -srm
  grep -m1 'model name' /proc/cpuinfo 2>/dev/null || true
  printf 'RAYON_NUM_THREADS=%s\nrepetitions=%s\n' "$RAYON_NUM_THREADS" "$reps"
} > "$out/environment.txt"
{
  cargo test --locked -p modena-core --lib art_mts
  cargo test --locked -p modena-core --example art_mts_diatomic
  cargo test --locked -p modena-cli --test art_mts
  python3 -B -m unittest discover -s bench/art_mts -v
} 2>&1 | tee "$out/tests.log"
{
  cargo build --release --locked -p modena-core --example art_mts_bench --example art_mts_diatomic
  cargo build --release --locked -p modena-cli
} 2>&1 | tee "$out/build.log"
bin="${CARGO_TARGET_DIR:-target}/release"
"$bin/examples/art_mts_bench" "$reps" "$out" "${costs[@]}" 2>&1 | tee "$out/benchmark.log"
"$bin/examples/art_mts_diatomic" > "$out/diatomic.csv" 2> "$out/diatomic-reference.log"
python3 -B bench/art_mts/exercises.py "$bin/modena" "$out" 2>&1 | tee "$out/exercises.log"
printf 'Completed. See %s/summary.csv, trace-audit.csv, exercises/summary.csv and diatomic.csv\n' "$out"
