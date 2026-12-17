#!/usr/bin/env python3
"""Rational certificates for smooth intervals and native prefixes.

To regenerate trial multipliers add --fit (requires SciPy). Neither
correctness nor verification of the saved witnesses depends on an LP solver.
"""
import argparse
import csv
from fractions import Fraction as F
from itertools import product
from math import ceil, floor
from pathlib import Path

from growth import price
from verify_complexity import DATA, compare, rows

Q = F(3, 2)
R = 1/Q
GRID = 10**18
SCALE = 10**15
LABELS = ("h,mode,blocks,goal,terms,imbalance_up_x1e15,twos_out_x1e15,"
          "constant_up,at_1e12_up_x1e15,at_1e15_up_x1e15")


def constraints(row, base, peaks, mode, blocks):
    """Every row has the form sum_j c[j]*Y[j] <= s*n + t."""
    h = int(row["h"])
    beta, charge = price(row)
    q0 = int(base["q"])
    assert h >= 4 and row["mode"] == "stack_fixed"
    assert int(row["base_q"]) == q0
    c0 = F(int(base["interval_error_xq"]), q0)
    p = h+1
    last = blocks*p
    B = [F(0)]
    for j in range(p):
        B.append(B[-1]+peaks[j])
    if mode == "interval":
        error = charge+3+2*sum(B[1:p])
        step = h
        rate = beta*R**h
        extra = error+2*beta
    else:
        assert mode in ("positive", "negative")
        error = charge+3+B[p]+2*B[p-1]+2*B[p-2]
        step = p
        rate = beta*R**p/2
        extra = error+beta

    def scaled(terms, k, slope, intercept):
        a = dict(terms)
        for j in range(1, k+1):
            a[j] = a.get(j, 0)+slope/3
        return a, slope, intercept

    # Baseline inequalities in triangular order, positive then negative.
    out = []
    for k in range(last+1):
        for sign in (1, -1):
            out.append(scaled({k: F(sign)}, k, F(1, q0), Q**k*(c0+F(2, q0))))
    if mode != "interval":
        # Bound the digit sum in the annulus from n[k+1] to S(n[k+1]).
        u = R/(2*q0)
        for k in range(last):
            for sign in (1, -1):
                out.append(scaled({k:F(sign), k+1:-sign*R-u}, k+1, u,
                                  Q**k*(c0+1+F(1, q0))))
    for k in range(last-step+1):
        for a, b, c in product((1, -1), repeat=3):
            if mode == "interval":
                terms = {k: F(a), k+1: b*R}
                terms.update({k+j:c*R**j for j in range(2, h+1)})
            else:
                terms = {k: F(a), k+1: (b-a)*R, k+2: (c-b)*R**2,
                         k+p: -c*R**p-rate}
            out.append(scaled(terms, k+step, rate, Q**k*extra))
    return out, last


def fit(system, last, sign, scale, goal):
    # Only hints. Residuals of every coefficient are corrected exactly below.
    import numpy as np
    from scipy.optimize import linprog
    rows = np.zeros((len(system), last+1))
    target = np.zeros(last+1)
    target[0] = sign
    rhs = []
    for i, (row, s, b) in enumerate(system):
        for j, a in row.items():
            rows[i, j] = float(a)
        rhs.append(float((s+(b/goal if goal else 0))*scale))
    n = 2*(last+1)
    # The early baseline rows alone guarantee feasibility.
    configs = [("highs-ds", 1e-10), ("highs-ipm", 1e-9), ("highs", 1e-7)]
    for method, tol in configs:
        result = linprog(-target, rows, rhs, method=method,
                         bounds=[(None, None)]*(last+1),
                         options={"dual_feasibility_tolerance":tol,
                                  "primal_feasibility_tolerance":tol})
        if result.success:
            raw = -result.ineqlin.marginals
            assert len(raw) >= n
            return [(j, round(r*GRID)) for j, r in enumerate(raw) if r*GRID >= 0.5]
    raise ValueError(result.message)


def certify(system, last, sign, weights):
    residual = [F(sign)]+[F(0)]*last
    rate, cost = F(0), F(0)

    def use(index, weight):
        nonlocal rate, cost
        assert 0 <= index < len(system) and weight >= 0
        row, slope, additive = system[index]
        for j, a in row.items():
            residual[j] -= weight*a
        rate += weight*slope
        cost += weight*additive

    for idx, value in weights:
        use(idx, F(value, GRID))
    # Remove one residual at a time in descending order. All new rows
    # have support only at the index being removed or earlier.
    for j in range(last, -1, -1):
        if residual[j]:
            index = 2*j+int(residual[j] < 0)
            use(index, residual[j]/system[index][0][j])
        assert residual[j] == 0
    assert not any(residual) and rate > 0 and cost > 0
    return rate, cost


def inputs():
    bases = {int(x["h"]):x for x in rows(DATA/"slope_summary.csv")}
    peaks = {0:1}
    for x in rows(DATA/"tile_bounds.csv"):
        peaks[int(x["h"])] = int(x["max_excess"])
    if (DATA/"observed.csv").exists():
        for x in rows(DATA/"observed.csv"):
            v = int(x["peak"])
            assert peaks.setdefault(int(x["N"]), v) == v
    for j in range(1, 40):
        peaks.setdefault(j, 2*peaks[j-1])
    for x in rows(DATA/"fixed_summary.csv"):
        if x["mode"] == "stack_fixed":
            yield x, bases[int(x["base_h"])], peaks


def cases(h):
    for mode in ("positive", "negative", "interval"):
        for blocks in (1, 2, 3):
            # A finite length prioritizes multipliers with lower end costs.
            for goal in ([0, 10**12] if blocks == 2 else [0]):
                yield mode, blocks, goal


def run(fitting, write):
    path = DATA/"tower_weights.csv"
    if fitting:
        loaded = None
    else:
        loaded = iter(rows(path))
    all_weights, result = [], []
    for row, base, peaks in inputs():
        h = int(row["h"])
        for mode, blocks, goal in cases(h):
            sign = -1 if mode == "negative" else 1
            system, last = constraints(row, base, peaks, mode, blocks)
            if fitting:
                weights = fit(system, last, sign, int(row["q"]), goal)
            else:
                data = next(loaded)
                assert (int(data["h"]), data["mode"], int(data["blocks"]), int(data["goal"])) == (h, mode, blocks, goal)
                weights = [tuple(map(int, w.split(":"))) for w in data["weights"].split()]
            assert weights and all(weights[j][0]<weights[j+1][0] for j in range(len(weights)-1))
            all_weights.append((h, mode, blocks, goal, " ".join(f"{i}:{v}" for i,v in weights)))
            rate, cost = certify(system, last, sign, weights)
            bound = ceil(SCALE*(1+rate)/2) if sign > 0 else floor(SCALE*(1-rate)/2)
            summary = [h, mode, blocks, goal, len(weights), ceil(rate*SCALE), bound, ceil(cost)]
            summary.extend(ceil(SCALE*(rate+cost/n)) for n in (10**12, 10**15))
            result.append(summary)
            print(f"h={h} {mode} blocks={blocks} goal={goal} bound {bound}/{SCALE}, additive {ceil(cost)}")
    if loaded is not None:
        assert next(loaded, None) is None
    if fitting or not write:
        compare(path, "h,mode,blocks,goal,weights", all_weights, write)
    compare(DATA/"tower.csv", LABELS, result, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--fit", action="store_true")
    args = cli.parse_args()
    run(args.fit, args.write)
