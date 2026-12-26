"""Export the archived inputs and witnesses of art-mts-method v1.1.0, offline.

From the MODENA root, with an unmodified copy of the external tag at ../method:

    python3 -I -B bench/art_mts/extract_reference110.py ../method
    python3 -I -B bench/art_mts/extract_reference110.py ../method --check

Only Python's standard library and the tag's own fixture readers are needed.
Like experiments/compare_filters.py, use compare_intervals.problems for all
three sets. Never invoke a solver, rerun calibration or choose a pair by a
new timing. The archived fixed pairs are hindsight controls. Witness counters
belong to Python experiments, with different accounting from MODENA proposals.
The sweep step traces come from the older plain screen, separately from the
interval verification and factorial runs. The independent Taylor boxes are
copied verbatim. Positions precede momenta in the upstream state and box.

The composite SHA-256 covers sorted relative POSIX paths, a NUL after each
path and the raw SHA-256 of its file content. It works with a Git archive too.
"""

import argparse
import gzip
import json
import sys
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

OUTPUT = (Path(__file__).resolve().parents[2] / "crates/modena-core/examples/art_mts/reference110.json")
COMMIT = "f71aa66b96045ef0cdd1e2275fa3ee198bf312c0"
INPUT_SHA256 = "69d1a10c6e7fb700b5d36ba54d4b2f586a663b45d56e671f0c7c30d945c0f4b3"
TICKS = 1 << 14
PATTERNS = (
    "LICENSE", "data/previous-records.zip", "experiments/*.py", "experiments/protocol.json",
    "experiments/results/factorial.json", "experiments/results/intervals/verification.json",
    "experiments/results/fixed-grid.json", "experiments/results/audit-F*.json",
    "experiments/results/*/preparation.json", "experiments/results/*/references/*-audit.json",
    "experiments/results/traces-screen/F*-art_mts.jsonl.gz",
)


def verify_inputs(root):
    digest = sha256()
    for path in sorted(p for pattern in PATTERNS for p in root.glob(pattern)):
        name = path.relative_to(root).as_posix().encode()
        data = path.read_bytes()
        digest.update(name + b"\0" + sha256(data).digest())
        if "audit" in path.name and path.suffix == ".json":
            audit = json.loads(data)
            if audit["status"] != "PASS" or not audit["diameter_target_met"]:
                raise ValueError(f"unverified reference box in {path}")
    if digest.hexdigest() != INPUT_SHA256:
        raise ValueError(f"expected the original inputs of art-mts-method v1.1.0 ({COMMIT})")


def ticks(value):
    t = TICKS * Fraction(value)
    if t.denominator != 1 or not 0 <= t <= 1 << 40:
        raise ValueError(f"time not representable in MODENA ticks: {value}")
    return t.numerator


def binary64(value):
    x = Fraction(value)
    if float(x) != x:
        raise ValueError(f"inexact binary64 input: {value}")
    return float(x)


def pair(values):
    h, n = values
    return {"ticks": ticks(h), "inner": n}


def sweep_trace(path, case):
    rows = []
    time = 0
    state = case["q"] + case["p"]
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        for line in stream:
            row = json.loads(line)
            if not row["accepted"]:
                continue
            if ticks(row["time"]) != time or list(map(binary64, row["source"])) != state:
                raise ValueError(f"discontinuous trace in {path}")
            state = list(map(binary64, row["trial"]))
            step = pair((row["h"], row["n"]))
            rows.append(dict(start_ticks=time, **step, q=state[:2], p=state[2:]))
            time += step["ticks"]
    witness = case["witness"]
    if (time != case["horizon_ticks"] or len(rows) != witness["accepted"]
            or state != witness["q"] + witness["p"]):
        raise ValueError(f"trace/interval endpoint mismatch in {path}")
    return rows


def extract_case(name, problem, saved, factorial):
    fixture, design = problem["fixture"], problem["design"]
    fid = fixture["id"]
    outer = list(map(ticks, design["durations"]))
    inner = design["inner_counts"]
    costs = design["historical_costs_ns"]
    if (set(costs) != set(map(str, inner)) or any(c <= 0 for c in costs.values())
            or any(n < 1 or n > 1024 or n & (n - 1) for n in inner)
            or any(t == 0 or t % n for t in outer for n in inner)):
        raise ValueError(f"{fid}: unsupported menu or cost table")
    grid = saved["fixed_grid"]
    fixed = grid["fastest_interval"]
    for h, n in [problem["fastest"], fixed]:
        if (grid["mismatches_vs_exact"]
                or problem["grid"][Fraction(h), n]["status"] != "completed"):
            raise ValueError(f"{fid}: inconsistent fixed-grid witnesses")
    arm = saved["arms"]["art_interval"]
    counts = arm["counts"]
    filtered = factorial["filtered"]["counts"]
    if (not arm["verified"] or arm["status"] != "completed"
            or Fraction(arm["time"]) != Fraction(fixture["T"])
            or counts["accepted"] != filtered["accepted"]
            or counts["attempts"] != factorial["baseline"]["counts"]["attempts"]):
        raise ValueError(f"{fid}: inconsistent interval witnesses")
    x = list(map(binary64, fixture["state"]))
    y = list(map(binary64, arm["state"]))
    if len(x) != 4 or len(y) != 4 or any((32.0 + q) - 32.0 != q for q in x[:2]):
        raise ValueError(f"{fid}: incompatible initial state")
    return {
        "id": fid, "set": name,
        "omega": list(map(binary64, fixture["omega"])),
        "lambda": list(map(binary64, fixture["lam"])),
        "gamma": binary64(fixture["gamma"]), "q": x[:2], "p": x[2:],
        "horizon_ticks": ticks(fixture["T"]),
        "trajectory": fixture["eps_z"], "energy": fixture["B_E"],
        "outer_ticks": outer, "inner": inner, "costs": [[n, costs[str(n)]] for n in inner],
        "initial": pair(design["initial_action"]),
        "max_accepted_steps": design["max_accepted_steps"], "max_attempts": design["max_attempts"],
        "fixed_exact": pair(problem["fastest"]), "fixed_interval": pair(fixed),
        "witness": {
            "accepted": counts["accepted"], "attempts": counts["attempts"],
            "filtered_attempts": filtered["attempts"], "q": y[:2], "p": y[2:],
            "accepted_sha256": factorial["accepted_sha256"],
        },
        "reference_box": problem["box"],
    }


def extract(root):
    verify_inputs(root)
    sys.dont_write_bytecode = True
    sys.path.insert(0, str(root / "experiments"))
    import compare_intervals as ci

    verification = (ci.OUT / "verification.json").read_bytes()
    history = json.loads(verification)
    study = json.loads((ci.RESULTS / "factorial.json").read_bytes())
    if not study["complete"] or study["archive_sha256"] != sha256(verification).hexdigest():
        raise ValueError("factorial and verification archives do not match")
    cases, traces = [], {}
    for name in ci.SETS:
        saved = {p["problem"]: p for p in history[name]["problems"]}
        group, = [g for g in study["groups"] if g["set"] == name and g["certifier"] == "interval"]
        factorial = {p["problem"]: p for p in group["problems"]}
        for problem in ci.problems(name):
            fid = problem["fixture"]["id"]
            case = extract_case(name, problem, saved.pop(fid), factorial.pop(fid))
            cases.append(case)
            if name == "sweep":
                path = ci.RESULTS / "traces-screen" / f"{fid}-art_mts.jsonl.gz"
                traces[fid] = sweep_trace(path, case)
        if saved or factorial:
            raise ValueError(f"incomplete {name} extraction")
    if len(cases) != 25 or len({c["id"] for c in cases}) != 25:
        raise ValueError("expected 25 distinct cases")
    return {
        "source": {
            "repository": "https://github.com/ricardoleal20/art-mts-method",
            "tag": "v1.1.0", "commit": COMMIT, "input_sha256": INPUT_SHA256,
            "license": (root / "LICENSE").read_text(encoding="utf-8"),
            "cases": "experiments/compare_intervals.py problems(), historical_costs_ns as [n, ns]",
            "fixed_exact": "fastest completed exact pair from archived grid",
            "fixed_interval": "results/intervals/verification.json fixed_grid.fastest_interval",
            "witness": "results/intervals/verification.json art_interval. Filtered attempts and accepted_sha256 from results/factorial.json interval group.",
            "reference_box": "Archived independent Taylor endpoint intervals in q1,q2,p1,p2 order",
            "sweep_traces": "experiments/results/traces-screen/F*-art_mts.jsonl.gz accepted trials, plain screen. q and p are endpoint values.",
        },
        "ticks_per_unit": TICKS, "cases": cases, "sweep_traces": traces,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="external art-mts-method v1.1.0 source directory")
    parser.add_argument("--check", action="store_true", help="compare bytes without writing")
    args = parser.parse_args()
    data = extract(args.root.resolve())
    encoded = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
    if args.check:
        if OUTPUT.read_bytes() != encoded:
            parser.error(f"{OUTPUT} differs from extracted data")
    else:
        OUTPUT.write_bytes(encoded)
    print(f"{OUTPUT.name}: {len(data['cases'])} cases, sha256 {sha256(encoded).hexdigest()}")


if __name__ == "__main__":
    main()
