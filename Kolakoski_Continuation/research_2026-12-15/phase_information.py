#!/usr/bin/env python3
"""Disjoint pairs, binary information bounds and an exact phase-gap threshold."""
from fractions import Fraction as F
from itertools import product
from math import ceil

from verify_complexity import DATA, compare, log_bounds, rows
from verify_returns import expand
import argparse

Q = F(3, 2)
SCALE = 10**15
LABELS = ("stack_h,interval_q,m,energy_up_x1e15,entropy_up_x1e18,"
          "phase_up_x1e15,weighted_phase_up_x1e15")


def counts(s):
    first = second = total = 0
    for a in (1, 2):
        for p in product((1, 2), repeat=s):
            w = tuple(expand((a,), p)[0])
            total += len(w)
            used = set()
            for i in range(len(w)-2):
                if w[i:i+3] == (2, 1, 2):
                    assert used.isdisjoint((i, i+2))
                    used.update((i, i+2))
                    second += 1
            for i in range(len(w)-1):
                if w[i:i+2] == (2, 2) and used.isdisjoint((i, i+1)):
                    used.update((i, i+1))
                    first += 1
            assert len(used) <= len(w)
    return first, second, total


def pair_constant():
    assert counts(1) == (1, 0, 6)
    assert counts(5) == (25, 50, 486)
    k = F(90681718, 10**6)
    v = F(486*5-25*6, 50)
    assert v == F(228, 5)
    assert k > 12+v and (k-12-v)**2 > 4*6*v
    assert k/(4*log_bounds(F(2))[0]*18) < F(181703, 10**5)
    return k


def thresholds(source, k):
    m = int(source["m"])
    a = F(int(source["energy_up_x1e15"]), SCALE)
    c = int(source["seed2_lower"])/Q**m
    # In seed-2 descendants of height at least 30 the small, independently
    # replayed bound suffices for the fourth and higher terms.
    low = next(r for r in rows(DATA/"phase_certificate.csv") if r["m"] == "30")
    base = next(r for r in rows(DATA/"slope_summary.csv") if r["h"] == "12")
    assert int(base["q"]) == 240 and m >= 120
    d = int(low["minimum_seed2"])
    cap = (F(1, 240)+F(int(base["max_charge"]), 240*d))/3
    assert cap < F(1, 680)
    # All heights >=30 have at least d sites for seed 2 by monotonicity.
    err = 1/F(3**(m-30))
    info = (F(1, 2)+cap**2/(12*(1-cap**2)))*a/9+err
    unit = info/(c*log_bounds(F(2))[0])
    bound = k*unit/4
    weighted = F(2430, 150)*unit
    assert 0 < weighted < bound < F(63, 100)*F(int(source["phase_up_x1e15"]), SCALE)
    s = [int(source["h"]), int(source["scalar_q"]), m, int(a*SCALE),
         ceil(info*10**18), ceil(bound*SCALE), ceil(weighted*SCALE)]
    print(f"m={m}: gaps under nonergodicity <= {s[5]}/1e15, weighted <= {s[6]}/1e15")
    return s


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    k = pair_constant()
    result = [thresholds(r, k) for r in rows(DATA/"finite_energy.csv")]
    compare(DATA/"phase_information.csv", LABELS, result, args.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
