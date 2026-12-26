#!/usr/bin/env python3
"""Numerical cross-check of ART-MTS stored endpoints (Python 3.11+, stdlib).

Use the benchmark sweep defaults or supply the same TOML as the CLI.
Read binary64 round-trip CSV strings, compute the full flow with a 50-digit
Taylor recurrence independently of the impulse solver and its interval code.
Compare a degree-20 run with a degree-28 run using half the Taylor step.
This tests the reported bounds at sampled endpoints; it is not a proof.

python3 bench/art_mts/audit.py results/trace.csv --output results/audit.csv
python3 bench/art_mts/audit.py binding.csv --config examples/art_mts/binding.toml
"""

import argparse
import csv
import math
import sys
import tomllib
from dataclasses import dataclass
from decimal import Decimal as D, localcontext
from functools import lru_cache
from pathlib import Path

TICK = D(1) / 16384
FIELDS = ("q1", "q2", "p1", "p2")
REQUIRED = {"frequency", "method", "tick", "h_ticks", "n", "D", "E", *FIELDS}


def binary64(value):
    """Recover the stored binary number without treating its printout as exact."""
    x = float(value)
    if not math.isfinite(x):
        raise ValueError(f"nonfinite value {value!r}")
    return D.from_float(x)


@dataclass(frozen=True)
class Model:
    omega: tuple
    lam: tuple
    gamma: D

    def norm(self, x, y):
        return sum(
            (self.omega[i] * (x[i] - y[i])) ** 2 + (x[i + 2] - y[i + 2]) ** 2
            for i in range(2)
        ).sqrt()

    def energies(self, x):
        parts = [
            ((self.omega[i] * x[i]) ** 2 + x[i + 2] ** 2) / 2
            + self.lam[i] * x[i] ** 4 / 4
            for i in range(2)
        ]
        return (sum(parts) + self.gamma * (x[0] * x[1]) ** 2 / 2, *parts)

    def propagation(self, x, horizon, energy):
        """Recompute exp(nu_2 T) by an explicit 2x2 spectral norm (§3.1)."""
        h, *parts = self.energies(x)
        cap = h + energy
        width = []
        for i, w in enumerate(self.omega):
            alpha = 2 * self.gamma * cap / (w * self.omega[1 - i] ** 2)
            ci = min(cap, (alpha * horizon).exp() * (parts[i] + energy))
            width.append((4 * ci / (w**2 + (w**4 + 4 * self.lam[i] * ci).sqrt())).sqrt())
        x1, x2 = width
        w1, w2 = self.omega
        cross = 2 * self.gamma * x1 * x2
        a = (3 * self.lam[0] * x1**2 + self.gamma * x2**2) / w1
        b = cross / w1
        c = cross / w2
        d = (3 * self.lam[1] * x2**2 + self.gamma * x1**2) / w2
        # Largest eigenvalue of A A^T, with A = W^-1 M.
        u, v, z = a*a + b*b, c*c + d*d, a*c + b*d
        largest = (u + v + ((u - v)**2 + 4*z*z).sqrt()) / 2
        return (largest.sqrt() * horizon / 2).exp()

    def taylor(self, x, dt, degree):
        """Compute q(t), p(t) from q'' = -q (omega^2 + lambda q^2 + gamma q_other^2)."""
        # Series use normalized time t/dt. Products are Cauchy convolutions.
        q = [[x[i], dt*x[i + 2]] for i in range(2)]
        potential = [[], []]
        for k in range(degree - 1):
            squares = [sum(a[j] * a[k-j] for j in range(k+1)) for a in q]
            for i, a in enumerate(q):
                g = self.lam[i]*squares[i] + self.gamma*squares[1-i]
                potential[i].append(g + self.omega[i]**2 if k == 0 else g)
                acc = -sum(a[j] * potential[i][k-j] for j in range(k+1))
                a.append(dt * dt * acc / ((k+1)*(k+2)))
        return (sum(q[0]), sum(q[1]),
                *(sum(j*v for j, v in enumerate(a)) / dt for a in q))

    @lru_cache(maxsize=8192)
    def flow(self, x, ticks, refined):
        dt = TICK * ticks
        # Keep the linear phase small. Very stiff nonlinear cases can fail
        # the independent convergence check below and are then inconclusive.
        count = max(1, math.ceil(4 * max(self.omega) * dt)) * (2 if refined else 1)
        if count > 65536:
            raise ValueError("reference flow exceeds Taylor substep limit")
        for _ in range(count):
            x = self.taylor(x, dt / count, 28 if refined else 20)
        return x


def settings(frequency, args, config):
    system, budget = config.get("system", {}), config.get("budget", {})
    omega = tuple(map(binary64, system.get("omega", [1, frequency])))
    lam = tuple(map(binary64, system.get("lambda", [args.lambda1, args.lambda2])))
    model = Model(omega, lam, binary64(system.get("gamma", 0.5)))
    # Start at the supplied binary64 state. The local D must cover
    # any error introduced by storing the input in the simulation box.
    q = tuple(map(binary64, system.get("q", [0.5, 0.25])))
    start = (*q, *map(binary64, system.get("p", [0, 0])))
    ticks = int(budget.get("horizon_ticks", 2048))
    trajectory = binary64(budget.get("trajectory", 1 / 256))
    energy = binary64(budget.get("energy", args.energy))
    if (len(omega) != 2 or omega[1] != frequency or len(lam) != 2
            or len(q) != 2 or len(start) != 4
            or min(*omega, ticks, trajectory, energy) <= 0 or min(*lam, model.gamma) < 0):
        raise ValueError("invalid model, budget, or frequency mismatch")
    return model, start, ticks, trajectory, energy


def ratios(model, initial, steps, horizon, trajectory, energy, *, require_complete=True):
    """Audit local defects from each stored input and global error from z0."""
    factor = model.propagation(initial, TICK * horizon, energy)
    stored = reference = coarse = initial
    previous = 0
    maxima = {}
    initial_h = model.energies(initial)[0]
    for row in steps:
        tick, length, n = (int(row[key]) for key in ("tick", "h_ticks", "n"))
        if not (previous < tick == previous + length <= horizon):
            raise ValueError(f"broken tick sequence at {tick}")
        if n < 1 or n > 1024 or n & (n-1) or max(model.omega)*length*TICK >= 2*n:
            raise ValueError(f"invalid or unstable pair at tick {tick}")
        y = tuple(binary64(row[key]) for key in FIELDS)
        d, e = binary64(row["D"]), binary64(row["E"])
        if min(d, e) <= 0:
            raise ValueError(f"invalid bound at tick {tick}")

        local = model.flow(stored, length, True)
        local_lo = model.flow(stored, length, False)
        reference = model.flow(reference, length, True)
        coarse = model.flow(coarse, length, False)
        ly, ll, ll_lo = map(model.energies, (y, local, local_lo))
        global_z, global_h = trajectory * tick / horizon, energy * tick / horizon
        checks = {
            "D_ratio": model.norm(y, local) / d,
            "H_ratio": abs(ly[0] - ll[0]) / e,
            "E1_ratio": abs(ly[1] - ll[1]) / e,
            "E2_ratio": abs(ly[2] - ll[2]) / e,
            "D_budget_spectral": d * factor * horizon / (trajectory * length),
            "E_budget": e * horizon / (energy * length),
            "global_z_ratio": model.norm(y, reference) / global_z,
            "global_H_ratio": abs(ly[0] - initial_h) / global_h,
        }
        # Fail if refinement differs by > 1 ppm of any tested allowance.
        gap = max(model.norm(local, local_lo) / d,
                  max(abs(a-b) for a, b in zip(ll, ll_lo)) / e,
                  model.norm(reference, coarse) / global_z)
        if gap > D("1e-6"):
            raise ValueError(f"reference refinement inconclusive at tick {tick}, ratio {gap}")
        for name, value in checks.items():
            if value > 1:
                raise ValueError(f"{name}={value} exceeds 1 at tick {tick}")
        checks["refinement_ratio"] = gap
        for name, value in checks.items():
            maxima[name] = max(maxima.get(name, D(0)), value)
        previous, stored = tick, y
    if require_complete and previous != horizon:
        raise ValueError(f"incomplete trace ending at {previous}/{horizon}")
    return maxima


def audit(args):
    config = tomllib.loads(args.config.read_text()) if args.config else {}
    groups = {}
    with args.trace.open(newline="") as file:
        reader = csv.DictReader(file)
        if not REQUIRED.issubset(reader.fieldnames or ()) or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError("missing or duplicated trace columns")
        for row in reader:
            if None in row or None in row.values() or not row["method"]:
                raise ValueError(f"malformed CSV row {reader.line_num}")
            if not args.method or row["method"] in args.method:
                groups.setdefault((binary64(row["frequency"]), row["method"]), []).append(row)
    results = []
    for (frequency, name), steps in groups.items():
        # Fully raw traces are out of scope. Missing bounds in certified
        # methods, mixed traces, and requested raw methods are errors.
        raw = all(row[key].lower() in ("", "nan") for row in steps for key in ("D", "E"))
        if raw and not args.method and not name.startswith("art_mts") and "cert" not in name:
            continue
        model, x, horizon, trajectory, energy = settings(frequency, args, config)
        try:
            maxima = ratios(model, x, steps, horizon, trajectory, energy)
        except (ValueError, ArithmeticError) as error:
            raise ValueError(f"F={frequency}, {name}: {error}") from error
        results.append({"frequency": frequency, "method": name, "endpoints": len(steps),
                        **{key: f"{value:.12e}" for key, value in maxima.items()}})
    missing = set(args.method) - {r["method"] for r in results}
    if missing or not results:
        raise ValueError(f"no auditable endpoints for {sorted(missing) or 'input'}")
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("trace", type=Path)
    parser.add_argument("--config", type=Path, help="CLI TOML, overrides sweep defaults")
    parser.add_argument("--method", action="append", default=[], help="require method, repeatable")
    parser.add_argument("--lambda1", type=float, default=0.)
    parser.add_argument("--lambda2", type=float, default=0.)
    parser.add_argument("--energy", type=float, default=0.25)
    parser.add_argument("--output", type=Path, help="new CSV file, defaults to stdout")
    args = parser.parse_args()
    try:
        with localcontext() as ctx:
            ctx.prec = 50
            rows = audit(args)
        file = args.output.open("x", newline="") if args.output else sys.stdout
        try:
            writer = csv.DictWriter(file, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        finally:
            if args.output:
                file.close()
    except (OSError, ArithmeticError, ValueError, TypeError, csv.Error) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
