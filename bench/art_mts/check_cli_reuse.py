"""Check the CLI switches against the F64 paths measured by the Rust driver."""
import csv
import json
import sys
from pathlib import Path


def read(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def endpoint(row):
    return (*(int(row[k]) for k in ("tick", "h_ticks", "n")),
            *(float(row[k]).hex() for k in ("q1", "q2", "p1", "p2", "D", "E")))


def check(root):
    driver = read(root / "trace.csv")
    counts = {row["method"]: row for row in read(root / "summary.csv") if row["case"] == "F64"}
    for arm in ("interval", "filtered", "reuse"):
        path = root / f"f64-{arm}"
        cli = json.loads(path.with_suffix(".json").read_text())
        if cli["status"] != "completed" or cli["reuse"] != (arm == "reuse"):
            raise ValueError(f"{arm}: wrong CLI mode or status")
        for key in ("global_screen", "pretrial_energy"):
            if cli[key] != (arm != "interval"):
                raise ValueError(f"{arm}: wrong {key} flag")
        for key in ("accepted", "inner_steps", "examined", "proposals", "certificates",
                    "global_durations", "pretrial_checks", "pretrial_reject",
                    "reuse_attempts", "reuse_hits"):
            if int(counts[arm][key]) != cli[key]:
                raise ValueError(f"{arm}: {key} differs from driver")
        expected = [endpoint(r) for r in driver if (r["case"], r["method"]) == ("F64", arm)]
        actual = [endpoint(r) for r in read(path.with_suffix(".csv"))]
        if not expected or actual != expected:
            raise ValueError(f"{arm}: CLI endpoints differ from driver")
    print("F64 CLI and benchmark decisions, endpoints, bounds and counters agree.")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
