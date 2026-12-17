#!/usr/bin/env python3
"""Compute two one-sided prefix bounds from each completed fixed-cost stack."""
import argparse
from fractions import Fraction as F
from math import ceil, floor

from verify_complexity import DATA, compare, rows

Q = F(3, 2)
SCALE = 10**15
GRID = 10**21


def branches(x, h, beta):
    a = Q-x/2
    assert 1 < a <= Q
    for d in (-x, F(0), x):
        numerator = beta*(1+d)+2*abs(d)
        denominator = a**h*(3+d)+2*a**(h-2)*(a+1)*max(F(0), d)
        yield numerator/denominator


def envelope(h, q, beta):
    assert h >= 4 and q >= 240
    # Initial consequence of |D(n)| / n <= 1/q on the prescribed word.
    x = F(5, q)
    for step in range(1, 60):
        values = list(branches(x, h, beta))
        upper = max(values)
        y = F(ceil(upper*GRID), GRID)
        if y >= x:
            assert x == y and upper <= x
            break
        x = y
    else:
        raise ValueError("Iteration has not reached a fixed grid point")
    # If beta is at least 27 the maximum is at d=0 for every 1<a<=3/2.
    if beta >= 27:
        assert values[1] == upper and 3*x*(Q-x/2)**h >= beta
    c = upper*((Q-x/2)/Q)**2
    assert 0 < c < upper <= x < F(1, 20) and c*F(5, 8) < 1
    return step, max(i-1 for i, v in enumerate(values) if v == upper), x, c


def run(write):
    output = []
    for row in rows(DATA/"fixed_summary.csv"):
        if row["mode"] != "stack_fixed":
            continue
        h, q, toll, longest = (int(row[k]) for k in ("h", "q", "toll", "longest"))
        beta = max(F(j*toll//q, j) for j in range(1, longest+2))
        rounds, branch, x, c = envelope(h, q, beta)
        lo = floor(SCALE*(1-x)/2)
        hi = ceil(SCALE*(1+c)/2)
        assert lo >= int(row["refined_lo_x1e15"]) and hi <= int(row["refined_hi_x1e15"])
        output.append((h, q, beta.numerator, beta.denominator, rounds, branch,
                       ceil(x*GRID), ceil(c*GRID), lo, hi))
        print(f"stack {h}, beta={beta}, branch {branch}, twos in [{lo},{hi}] / {SCALE}")
    assert output
    compare(DATA/"prefix_envelope.csv",
            "h,q,beta_num,beta_den,rounds,branch,lower_abs_x1e21,positive_x1e21,"
            "twos_lower_x1e15,twos_upper_x1e15", output, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    run(cli.parse_args().write)
