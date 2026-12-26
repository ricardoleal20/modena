"""Check an art_mts_reuse run and write per-case comparisons to DIR/comparison.csv.

Use python3 -B bench/art_mts/compare_reuse.py DIR. Each observation is the
driver's per-integration time, already divided by its batch size. A Williams
block is six consecutive repetitions of six arms, i.e. 36 runs.csv records.
Intervals are paired percentile intervals for ratios of medians, conditional
on the selected fixed pairs. They are exploratory, with no multiplicity
adjustment. Partial blocks or fewer than two blocks give point estimates only.
"""

import argparse
import csv
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median, quantiles

ARMS = ("interval", "filtered", "reuse_only", "reuse", "mts_tuned", "fixed_archive")
OFFSETS = (0, 1, 5, 2, 4, 3)
PAIRS = (("reuse", "mts_tuned"), ("reuse", "fixed_archive"),
         ("filtered", "mts_tuned"), ("reuse", "filtered"))
SEED = 20261225
DRAWS = 4000
COUNTS = """reached_ticks accepted inner_steps fixed_ticks fixed_inner examined proposals
            skipped rejected certificates invalid_bounds global_durations pretrial_checks
            pretrial_reject reuse_attempts reuse_hits fast_calls slow_calls""".split()


def check(condition, message):
    if not condition:
        raise ValueError(message)


def records(path, fields):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream, strict=True)
        check(reader.fieldnames == fields, f"{path}: unexpected columns")
        for row in reader:
            check(None not in row and all(row.values()), f"{path}:{reader.line_num}: malformed row")
            yield row


def validate_arm(row, fixture):
    name = row["method"]
    where = f"{row['case']}/{name}"
    c = {field: int(row[field]) for field in COUNTS}
    horizon = fixture["horizon_ticks"]
    check(row["status"] in ("Completed", "Exhausted", "Limit")
          and c["reached_ticks"] <= horizon
          and (row["status"] == "Completed") == (c["reached_ticks"] == horizon),
          f"{where}: inconsistent status or horizon")
    check(min(c.values()) >= 0 and c["invalid_bounds"] == 0
          and c["accepted"] <= min(fixture["max_accepted_steps"], c["inner_steps"], c["reached_ticks"])
          and c["examined"] == c["proposals"] + c["skipped"]
          and c["proposals"] == c["accepted"] + c["rejected"] <= fixture["max_attempts"]
          and c["reuse_hits"] <= min(c["reuse_attempts"], c["accepted"])
          and c["pretrial_reject"] <= min(c["pretrial_checks"], c["skipped"]),
          f"{where}: inconsistent work counters")
    drift = float(row["max_energy_drift"])
    if c["accepted"]:
        check(math.isfinite(drift) and drift >= 0, f"{where}: invalid energy drift")
    else:
        check(c["reached_ticks"] == 0 and math.isnan(drift), f"{where}: invalid empty prefix")
    ticks, n = c["fixed_ticks"], c["fixed_inner"]
    if name == "fixed_archive":
        check(fixture["fixed_interval"] == {"ticks": ticks, "inner": n},
              f"{where}: wrong archived pair")
    elif name == "mts_tuned":
        check(n > 1 and n in fixture["inner"] and ticks in fixture["outer_ticks"],
              f"{where}: expected a split MTS pair from this menu")
    else:
        check(ticks == n == 0, f"{where}: adaptive method cannot have a fixed pair")


def load(directory, fixtures):
    index = {c["id"]: i for i, c in enumerate(fixtures)}
    summary = defaultdict(dict)
    fields = ["case", "method", "status", *COUNTS, "max_energy_drift", "median_us"]
    for row in records(directory / "summary.csv", fields):
        case, arm = row["case"], row["method"]
        check(case in index and arm in ARMS and arm not in summary[case],
              f"{case}/{arm}: unknown or duplicate summary")
        validate_arm(row, fixtures[index[case]])
        summary[case][arm] = row
    check(summary, "empty summary")
    times = defaultdict(dict)
    batches = {}
    for row in records(directory / "runs.csv", ["case", "method", "rep", "order", "batch", "us"]):
        case, arm = row["case"], row["method"]
        rep, order, batch = (int(row[k]) for k in ("rep", "order", "batch"))
        us = float(row["us"])
        key = (case, arm)
        check(case in summary and arm in summary[case] and 0 <= rep < 120
              and rep not in times[key] and 0 <= order < len(ARMS)
              and ARMS[(OFFSETS[order] + rep + index[case]) % len(ARMS)] == arm,
              f"{key}: unknown, duplicate or misordered observation at repetition {rep}")
        check(math.isfinite(us) and us > 0 and 1 <= batch <= 128
              and batches.setdefault(key, batch) == batch, f"{key}: invalid duration or batch")
        times[key][rep] = us
    reps = max((len(samples) for samples in times.values()), default=0)
    check(3 <= reps <= 120, "expected 3 to 120 repetitions")
    data = {}
    for case, arms in summary.items():
        check(set(arms) == set(ARMS), f"{case}: missing method summary")
        data[case] = {}
        for arm, row in arms.items():
            values = times[case, arm]
            check(values.keys() == set(range(reps)), f"{case}/{arm}: unpaired repetitions")
            samples = [values[i] for i in range(reps)]
            # The driver rounds both the raw times and their median to nine decimals.
            check(math.isclose(median(samples), float(row["median_us"]), rel_tol=1e-14,
                               abs_tol=1.1e-9), f"{case}/{arm}: median disagrees with runs.csv")
            data[case][arm] = samples
    return summary, data, reps


def bootstrap(samples, pairs, reps, seed):
    blocks, remainder = divmod(reps, len(OFFSETS))
    if blocks < 2 or remainder or not pairs:
        return {}
    rng = random.Random(seed)
    ratios = {pair: [] for pair in pairs}
    arms = {arm for pair in pairs for arm in pair}
    for _ in range(DRAWS):
        # Draw the same whole blocks for every arm in this replicate.
        starts = [len(OFFSETS) * rng.randrange(blocks) for _ in range(blocks)]
        selected = [start + j for start in starts for j in range(len(OFFSETS))]
        med = {a: median(samples[a][i] for i in selected) for a in arms}
        for a, b in pairs:
            ratios[a, b].append(med[a] / med[b])
    intervals = {}
    for pair, distribution in ratios.items():
        cuts = quantiles(distribution, n=40, method="inclusive")
        intervals[pair] = cuts[0], cuts[-1]
    return intervals


def compare(case, arms, samples, reps, seed):
    complete = {a for a in ARMS if arms[a]["status"] == "Completed"}
    pairs = [(a, b) for a, b in PAIRS if a in complete and b in complete]
    intervals = bootstrap(samples, pairs, reps, seed)
    result = dict(case=case, repetitions=reps, full_blocks=reps // len(OFFSETS),
                  bootstrap_draws=DRAWS if intervals else 0, seed=seed)
    for a in ARMS:
        result[a + "_status"] = arms[a]["status"]
        result[a + "_median_us"] = median(samples[a])
    for a, b in PAIRS:
        key = a + "_over_" + b
        lo, hi = intervals.get((a, b), (math.nan, math.nan))
        ratio = math.nan
        verdict = "incomplete"
        if (a, b) in pairs:
            ratio = result[a + "_median_us"] / result[b + "_median_us"]
            verdict = "faster" if hi < 1 else "slower" if lo > 1 else "inconclusive"
        result[key] = ratio
        result[key + "_ci95_low"] = lo
        result[key + "_ci95_high"] = hi
        result[key + "_verdict"] = verdict
    return result


def report(rows):
    print("case  reuse/mts_tuned  95% paired block interval  verdict")
    for row in rows:
        key = "reuse_over_mts_tuned"
        print(f"{row['case']:<14} {row[key]:.5f}  "
              f"[{row[key + '_ci95_low']:.5f}, {row[key + '_ci95_high']:.5f}]  "
              f"{row[key + '_verdict']}")
    for a, b in PAIRS:
        key = a + "_over_" + b
        counts = Counter(r[key + "_verdict"] for r in rows)
        print(f"{a}/{b}  point < 1: {sum(r[key] < 1 for r in rows)}  "
              + "  ".join(f"{k}: {counts[k]}" for k in
                          ("faster", "slower", "inconclusive", "incomplete")))
    common = [r for r in rows if all(r[a + "_status"] == "Completed" for a in ARMS)]
    print(f"Descriptive sum of medians in us, {len(common)}/{len(rows)} cases complete in all arms")
    for arm in ARMS:
        total = math.fsum(r[arm + "_median_us"] for r in common) if common else math.nan
        print(f"{arm:<14} {total:.6f}")


def main(directory):
    fixtures_path = Path(__file__).resolve().parents[2] / "crates/modena-core/examples/art_mts/reference110.json"
    fixtures = json.loads(fixtures_path.read_text("utf-8"))["cases"]
    summary, data, reps = load(directory, fixtures)
    rows = [compare(c["id"], summary[c["id"]], data[c["id"]], reps, SEED + i)
            for i, c in enumerate(fixtures) if c["id"] in summary]
    with (directory / "comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    report(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, metavar="DIR")
    try:
        main(parser.parse_args().directory)
    except (OSError, ValueError, csv.Error) as error:
        parser.error(str(error))
