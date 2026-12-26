"""Execute the CLI fixtures and independently verify sweep and trajectory files."""
import csv
import json
import math
import statistics
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXAMPLES = HERE.parents[1] / "examples" / "art_mts"


def read(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def check(condition, context):
    if not condition:
        raise ValueError(context)


def audit(path, config=None):
    output = path.with_name(path.stem + "-audit.csv")
    args = [sys.executable, "-B", str(HERE / "audit.py"), str(path), "--output", str(output)]
    if config:
        args.extend(["--config", str(config)])
    subprocess.run(args, check=True)
    return read(output)


def verify_sweep(directory):
    groups = defaultdict(list)
    for row in read(directory / "runs.csv"):
        groups[(row["frequency"], row["method"])].append(row)
    reported = read(directory / "summary.csv")
    check(len(groups) == len(reported) == 33, "expected 3 frequencies x 11 methods")
    expected = {}
    for result in reported:
        key = result["frequency"], result["method"]
        rows = groups.pop(key)
        check(sorted(int(r["rep"]) for r in rows) == list(range(int(result["repetitions"]))), key)
        times = [float(r["ms"]) for r in rows]
        for field, value in [("min_ms", min(times)), ("max_ms", max(times)),
                             ("median_ms", statistics.median(times))]:
            check(value > 0 and math.isclose(value, float(result[field]), abs_tol=1.1e-9), key)
        for r in rows:
            check(all(r[k] == result[k] for k in r if k not in ("rep", "ms")), key)
            check(int(r["examined"]) == int(r["proposals"]) + int(r["skipped"]), key)
            check(int(r["proposals"]) == int(r["accepted"]) + int(r["rejected"]), key)
        if key == ("64", "mts_cert_transferred"):
            check(result["status"] == "Exhausted" and result["reached_ticks"] == "0"
                  and all(math.isnan(float(result[k])) for k in ("terminal_error", "max_sample_error",
                          "max_energy_drift", "max_trajectory_ratio", "max_energy_ratio")), key)
            continue
        check(result["status"] == "Completed" and result["reached_ticks"] == "2048", key)
        within = all(0 <= float(result[k]) <= 1 for k in ("max_trajectory_ratio", "max_energy_ratio"))
        check(within == (key != ("64", "mts_raw_transferred")), key)
        if "_raw_" not in key[1]:
            expected[key] = int(result["accepted"])
    audited = audit(directory / "trace.csv")
    check({(r["frequency"], r["method"]): int(r["endpoints"]) for r in audited} == expected,
          "missing checked traces")
    print(f"Sweep verified, {len(reported)} rows, {sum(expected.values())} checked endpoints")


def run_case(binary, root, name, source, exhausted=False):
    config = root / (name + ".toml")
    with config.open("x") as file:
        file.write(source)
    trace = root / (name + ".csv")
    with (root / (name + ".json")).open("x") as out:
        run = subprocess.run([binary, "art-mts", "-i", config, "--trace", trace, "--profile"],
                             stdout=out)
    result = json.loads((root / (name + ".json")).read_text())
    steps = read(trace)
    check(len(steps) == result["accepted"], name)
    check(sum(int(r["n"]) for r in steps) == result["inner_steps"], name)
    check(sum(int(r["h_ticks"]) for r in steps) == result["reached_ticks"], name)
    if exhausted:
        check(run.returncode > 0 and result["status"] == "exhausted" and not steps
              and result["initial"] == result["last"], name)
    else:
        check(run.returncode == 0 and result["status"] == "completed"
              and result["reached_ticks"] == result["budget"]["horizon_ticks"], name)
        checked = audit(trace, config)
        check(len(checked) == 1 and int(checked[0]["endpoints"]) == len(steps), name)
    if name == "binding":
        check(result["rejected"] > 0, name)
    print(name, result["status"], result["accepted"], result["inner_steps"], flush=True)
    return result


def main(binary, root):
    verify_sweep(root)
    cases = root / "exercises"
    cases.mkdir()
    table = json.loads((root / "costs.json").read_text())
    results = {}
    for name in ("f64", "fixed", "binding", "exhausted"):
        source = (EXAMPLES / f"{name}.toml").read_text()
        results[name] = run_case(binary, cases, name, source, name == "exhausted")
    template = (EXAMPLES / "period.toml").read_text()
    for f, quartic in [(4, False), (8, False), (16, False), (8, True)]:
        name = f"period-f{f}" + ("-quartic" if quartic else "")
        source = template.replace("omega = [1.0, 8.0]", f"omega = [1.0, {f}.0]")
        if quartic:
            source = source.replace("lambda = [0.0, 0.0]", "lambda = [0.125, 0.125]")
        source += f"\ncosts = {json.dumps(table)}\n"
        r = run_case(binary, cases, name, source)
        check(r["system"]["omega"][1] == f and r["system"]["lambda"] == [0.125 * quartic] * 2,
              name)
        results[name] = r
    keys = ("status", "reached_ticks", "accepted", "inner_steps", "examined", "certificates",
            "rejected", "max_abs_energy_drift", "propagation_factor")
    with (cases / "summary.csv").open("x", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(["case", *keys])
        for name, result in results.items():
            writer.writerow([name, *(result[k] for k in keys)])


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
