#!/usr/bin/env bash
# Run from the repository root with Bash, Rust 1.90 and Python 3.11+.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../.."
out="${1:-art-mts-reuse-results}"
reps="${2:-60}"
if (( $# > 2 )) || ! [[ $reps =~ ^([3-9]|[1-9][0-9]|1[01][0-9]|120)$ ]]; then
  echo "Usage: bash bench/art_mts/reuse.sh NEW_DIR [3..120]" >&2
  exit 2
fi
export RUSTUP_TOOLCHAIN="${RUSTUP_TOOLCHAIN:-1.90.0}" RAYON_NUM_THREADS=1
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
python3 -B -c 'import tomllib' || { echo 'Requires Python 3.11+' >&2; exit 2; }
pin=()
if [[ -n "${ART_MTS_CPU:-}" ]]; then
  [[ "$ART_MTS_CPU" =~ ^[0-9]+$ ]] || exit 2
  pin=(taskset -c "$ART_MTS_CPU")
  "${pin[@]}" true
fi
mkdir -p -- "$(dirname "$out")"
mkdir -- "$out" || { echo 'Use an unused destination' >&2; exit 2; }
{
  if test -e .git && command -v git >/dev/null; then
    git rev-parse HEAD
    git diff --quiet HEAD || echo 'Tracked files differ from HEAD'
  else
    echo 'Source archive'
  fi
  rustc -Vv
  cargo -V
  python3 -V
  uname -srm
  grep -m1 'model name' /proc/cpuinfo 2>/dev/null || true
  printf 'RAYON_NUM_THREADS=1\nrepetitions=%s\ncpu_affinity=%s\n' "$reps" "${ART_MTS_CPU:-default}"
} > "$out/environment.txt"
{
  cargo test --locked -p modena-core --lib art_mts
  cargo test --locked -p modena-cli --test art_mts
  python3 -B -m unittest discover -s bench/art_mts -v
  cargo build --locked --release -p modena-core --example art_mts_reuse
  cargo build --locked --release -p modena-cli
} 2>&1 | tee "$out/test-build.log"
bin="${CARGO_TARGET_DIR:-target}/release"
"${pin[@]}" "$bin/examples/art_mts_reuse" "$out" "$reps" | tee "$out/bench.log"
for name in interval filtered reuse; do
  flags=()
  if [[ "$name" == filtered ]]; then flags=(--validated-filters); fi
  if [[ "$name" == reuse ]]; then flags=(--reuse); fi
  "$bin/modena" art-mts -i examples/art_mts/f64-reference.toml "${flags[@]}" \
    --trace "$out/f64-$name.csv" > "$out/f64-$name.json"
done
python3 -B bench/art_mts/check_cli_reuse.py "$out"
python3 -B bench/art_mts/audit_reuse.py "$out" --output "$out/audit.csv" 2>&1 | tee "$out/audit.log"
python3 -B bench/art_mts/compare_reuse.py "$out" | tee "$out/comparison.log"
