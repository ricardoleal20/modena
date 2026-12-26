#!/usr/bin/env python3
"""Check the 25-case MODENA experiment, including every accepted prefix.

    python3 -B bench/art_mts/audit_reuse.py DIR [--output NEW.csv] [--cases F4 F64]

DIR contains summary.csv and trace.csv from the Rust driver. A new output
file is opened only after validation. The default CSV destination is stdout.

The Taylor checks in audit.py are numerical cross-checks. The terminal test
uses exact rational arithmetic and the archived independent Taylor box for
each completed run. It bounds weighted distance to any point of that box.
A prefix is checked against its own elapsed share of the full budgets. No
terminal distance is reported for an incomplete integration.

Python counts are archived witnesses, not required MODENA decisions. The
three plain-screen sweep traces allow comparisons of (h,n) at step starts
and state distances at common endpoints. Other cases have only an archived
interval endpoint. The optional filters must preserve every stored step,
including binary64 D and E, with or without reuse.
"""

import argparse
import csv
import json
import math
import sys
from collections import Counter
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path
from types import SimpleNamespace

import audit

REFERENCE = (Path(__file__).resolve().parents[2] / "crates/modena-core/examples/art_mts/reference110.json")
METHODS = ("interval", "filtered", "reuse_only", "reuse", "mts_tuned", "fixed_archive")
SUMMARY = {"case", "method", "status", "reached_ticks", "accepted", "inner_steps"}
RATIOS = ("D_ratio", "H_ratio", "E1_ratio", "E2_ratio", "D_budget_spectral",
          "E_budget", "global_z_ratio", "global_H_ratio", "refinement_ratio")


def rows(path, required):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if not required.issubset(fields) or len(set(fields)) != len(fields):
            raise ValueError(f"{path}: missing or duplicate columns")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"{path}:{reader.line_num}: malformed CSV row")
            yield (row["case"], row["method"]), row


def load(directory, cases):
    expected = {(case["id"], method) for case in cases for method in METHODS}
    summary, traces = {}, {key: [] for key in expected}
    for key, row in rows(directory / "summary.csv", SUMMARY):
        if key not in expected or key in summary:
            raise ValueError(f"unexpected or duplicate summary row {key}")
        summary[key] = row
    if expected - summary.keys():
        raise ValueError(f"missing summary rows: {sorted(expected - summary.keys())}")
    for key, row in rows(directory / "trace.csv", audit.REQUIRED | {"case"}):
        if key not in expected:
            raise ValueError(f"unexpected trace row {key}")
        traces[key].append(row)
    return summary, traces


def budget(value):
    """Mirror the Rust driver: keep exact dyadics, step down for 1/50000."""
    exact = Fraction(value)
    rounded = float(exact)
    if rounded != exact:
        rounded = math.nextafter(rounded, -math.inf)
    if not 0 < rounded <= exact:
        raise ValueError(f"invalid budget conversion: {value}")
    return rounded


def settings(case):
    b = dict(horizon_ticks=case["horizon_ticks"], trajectory=budget(case["trajectory"]),
             energy=budget(case["energy"]))
    args = SimpleNamespace(lambda1=case["lambda"][0], lambda2=case["lambda"][1], energy=b["energy"])
    return audit.settings(audit.binary64(case["omega"][1]), args, dict(system=case, budget=b))


def signature(row, steps, case):
    """Validate coverage before sharing any Taylor work, including empty groups."""
    status, horizon = row["status"], case["horizon_ticks"]
    tick = int(steps[-1]["tick"]) if steps else 0
    if (status not in ("Completed", "Exhausted", "Limit")
            or (status == "Completed") != (tick == horizon)
            or tick != int(row["reached_ticks"]) or len(steps) != int(row["accepted"])
            or sum(int(s["n"]) for s in steps) != int(row["inner_steps"])):
        raise ValueError("summary does not describe trace coverage")
    if {"proposals", "examined", "skipped", "rejected", "invalid_bounds"} <= row.keys():
        if (int(row["examined"]) != int(row["proposals"]) + int(row["skipped"])
                or int(row["proposals"]) != len(steps) + int(row["rejected"])
                or int(row["invalid_bounds"]) != 0):
            raise ValueError("inconsistent proposal counters or invalid bounds")
    fixed = None
    if row["method"] == "fixed_archive":
        pair = case["fixed_interval"]
        fixed = pair["ticks"], pair["inner"]
    if {"fixed_ticks", "fixed_inner"} <= row.keys():
        declared = int(row["fixed_ticks"]), int(row["fixed_inner"])
        if row["method"] == "mts_tuned":
            fixed = declared
            if (fixed[0] not in case["outer_ticks"] or fixed[1] not in case["inner"]
                    or fixed[1] == 1):
                raise ValueError("invalid fixed MTS choice")
        elif declared != (fixed or (0, 0)):
            raise ValueError("incorrect fixed-pair label")
    result = []
    for s in steps:
        if audit.binary64(s["frequency"]) != case["omega"][1]:
            raise ValueError("wrong frequency")
        t, h, n = (int(s[k]) for k in ("tick", "h_ticks", "n"))
        if n not in case["inner"] or (h not in case["outer_ticks"] and t != horizon):
            raise ValueError(f"step outside menu at tick {t}")
        if fixed and (h, n) != (min(fixed[0], horizon - (t - h)), fixed[1]):
            raise ValueError(f"wrong fixed step at tick {t}")
        # hex preserves the sign of zero. audit.ratios checks finiteness.
        result.append((t, h, n, *(float(s[k]).hex() for k in (*audit.FIELDS, "D", "E"))))
    return status, tuple(result)


def upper_root(square):
    """Ceiling of sqrt(square) to 20 decimal places, including CSV formatting."""
    scaled = square * 10**40
    n = math.isqrt(scaled.numerator // scaled.denominator)
    return f"{Decimal(n + (n*n < scaled)).scaleb(-20):.20f}"


def state(row):
    return tuple(audit.binary64(row[k]) for k in audit.FIELDS)


def archived_state(record):
    return tuple(map(audit.binary64, record["q"] + record["p"]))


def terminal(case, model, trajectory, y):
    box = case["reference_box"]
    if len(box) != 4:
        raise ValueError("missing reference component")
    upper = Fraction()
    for interval, value, weight in zip(box, y, (*model.omega, 1, 1)):
        lo, hi = Fraction(interval["lo"]), Fraction(interval["hi"])
        if lo > hi:
            raise ValueError("reversed reference interval")
        gap = max(abs(Fraction(value) - edge) for edge in (lo, hi))
        upper += (Fraction(weight) * gap) ** 2
    limit = Fraction(trajectory) ** 2
    if upper > limit:
        raise ValueError("terminal box exceeds the trajectory budget")
    return dict(box_error_upper=upper_root(upper), box_ratio_upper=upper_root(upper / limit),
                python_witness_distance=f"{model.norm(y, archived_state(case['witness'])):.12e}")


def compare_sweep(steps, archived, model):
    """Count missing or differing proposals at accepted starts in the common prefix."""
    stop = int(steps[-1]["tick"]) if steps else 0
    actual = {(int(s["tick"]) - int(s["h_ticks"])): (int(s["h_ticks"]), int(s["n"]))
              for s in steps}
    expected = {s["start_ticks"]: (s["ticks"], s["inner"])
                for s in archived if s["start_ticks"] < stop}
    by_tick = {s["start_ticks"] + s["ticks"]: archived_state(s) for s in archived}
    gaps = [model.norm(state(s), by_tick[int(s["tick"])])
            for s in steps if int(s["tick"]) in by_tick]
    return dict(sweep_pair_differences=sum(actual.get(t) != expected.get(t)
                                           for t in actual.keys() | expected.keys()),
                sweep_common_ticks=len(gaps),
                sweep_max_distance=f"{max(gaps):.12e}" if gaps else "")


def audit_case(case, summary, traces, sweep):
    model, x, horizon, trajectory, energy = settings(case)
    fid, witness = case["id"], case["witness"]
    checked, signatures = {}, {}
    audit.Model.flow.cache_clear()
    for method in METHODS:
        key = fid, method
        signatures[method] = signature(summary[key], traces[key], case)
    for a, b in [("interval", "filtered"), ("reuse_only", "reuse")]:
        if signatures[a] != signatures[b]:
            raise ValueError(f"{a} and {b} status, steps, states or bounds differ")
    for method in METHODS:
        key = fid, method
        row, steps = summary[key], traces[key]
        status, path = signatures[method]
        complete = status == "Completed"
        result = dict(case=fid, method=method, status=status, horizon_ticks=horizon,
                      reached_ticks=row["reached_ticks"], endpoints=len(steps),
                      inner_steps=row["inner_steps"], python_accepted=witness["accepted"],
                      python_attempts=witness["attempts"],
                      python_filtered_attempts=witness["filtered_attempts"],
                      accepted_minus_python=len(steps)-witness["accepted"] if complete else "",
                      box_error_upper="", box_ratio_upper="", python_witness_distance="",
                      sweep_pair_differences="", sweep_common_ticks="", sweep_max_distance="")
        try:
            if path not in checked:
                maxima = audit.ratios(model, x, steps, horizon, trajectory, energy,
                                      require_complete=complete)
                checked[path] = {k: f"{maxima[k]:.12e}" if steps else "" for k in RATIOS}
            result.update(checked[path])
            if complete:
                result.update(terminal(case, model, trajectory, state(steps[-1])))
            if sweep:
                result.update(compare_sweep(steps, sweep, model))
        except (ArithmeticError, ValueError) as error:
            raise ValueError(f"{method}: {error}") from error
        yield result


def verify(directory, selected=None):
    data = json.loads(REFERENCE.read_bytes())
    cases = data["cases"]
    if (len({case["id"] for case in cases}) != 25 or len(cases) != 25
            or data["ticks_per_unit"] * audit.TICK != 1):
        raise ValueError("invalid case set or time grid")
    if selected:
        cases = [case for case in cases if case["id"] in selected]
        if len(cases) != len(selected):
            raise ValueError("unknown or duplicate case ID")
    summary, traces = load(directory, cases)
    results = []
    for case in cases:
        fid = case["id"]
        try:
            results.extend(audit_case(case, summary, traces, data["sweep_traces"].get(fid)))
        except (ArithmeticError, ValueError) as error:
            raise ValueError(f"{fid}: {error}") from error
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--output", type=Path, help="new CSV path, default stdout")
    parser.add_argument("--cases", nargs="+", help="exact IDs for a subset run, default all 25")
    args = parser.parse_args()
    try:
        with localcontext() as ctx:
            ctx.prec = 50
            results = verify(args.directory, args.cases)
        stream = args.output.open("x", newline="") if args.output else sys.stdout
        try:
            writer = csv.DictWriter(stream, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
        finally:
            if args.output:
                stream.close()
    except (OSError, ArithmeticError, ValueError, KeyError, TypeError, csv.Error) as error:
        parser.error(str(error))
    counts = Counter(row["status"] for row in results)
    print(f"Checked {len(results)} runs, {sum(r['endpoints'] for r in results)} accepted endpoints, "
          f"{counts['Completed']} terminal boxes, {counts['Exhausted']} exhausted, "
          f"{counts['Limit']} limited.", file=sys.stderr)


if __name__ == "__main__":
    main()
