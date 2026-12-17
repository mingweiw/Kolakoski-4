#!/usr/bin/env python3
"""Rational growth bounds from consecutive-row certificates, see growth.md."""
import argparse
from fractions import Fraction as F
from math import ceil, floor

from verify_complexity import DATA, SCALE, compare, rows

Q = F(3, 2)


def price(row):
    q, toll, last, maximum = (int(row[k]) for k in ("q", "toll", "longest", "max_charge"))
    assert q >= 1 and toll >= 1 and last >= 1
    b = F(toll, q)
    beta = max(F(floor(k*b), k) for k in range(1, last+2))
    error = F(maximum, q)+(b-beta)*last
    assert all(floor(k*b) <= k*beta <= k*b for k in range(1, last+2))
    return beta, error


def roots(h, beta, q):
    def above(sign, tick):
        z = Q+F(sign*tick, SCALE)
        return F(2*tick, SCALE)*sum(z**i for i in range(h+1)) >= beta

    roots = []
    for sign in (-1, 1):
        lo, hi = 0, ceil(F(SCALE, 2*q))
        assert Q-F(hi, SCALE) > F(149, 100) and 2*h*hi < SCALE
        assert not above(sign, lo) and above(sign, hi)
        while hi-lo > 1:
            mid = (lo+hi)//2
            if above(sign, mid):
                hi = mid
            else:
                lo = mid
        assert above(sign, hi) and not above(sign, hi-1)
        roots.append(Q+F(sign*hi, SCALE))
    return roots


def coefficients(h, z):
    c = [F(2)]
    for _ in range(h):
        c.append(z*c[-1]-1)   # descending order (c[h], c[h-1], ..., c[0])
    assert c[0] == 2 and all(c[k] == z*c[k-1]-1 for k in range(1, h+1))
    assert z*c[h]-3 == (2*z-3)*sum(z**i for i in range(h+1))
    return c


def constants(row, base, seed):
    h, q = (int(row[k]) for k in ("h", "q"))
    beta, error = price(row)
    lower, upper = roots(h, beta, q)
    j0, q0 = (int(base[k]) for k in ("h", "q"))
    a, b = Q-F(1, 2*q0), Q+F(1, 2*q0)
    charge = F(int(base["max_charge"]), 2*q0)
    assert q >= q0 and j0 <= h and a <= lower < Q < upper <= b
    lo = {0: 1}
    hi = {0: 1}
    stop = min(h, max(seed))
    for j in range(1, stop+1):
        lo[j], hi[j] = seed[j]
    H = j0+h
    for j in range(stop+1, H+1):
        lo[j] = ceil(a*lo[j-1]-charge)
        hi[j] = floor(b*hi[j-1]+charge)
        assert 1 <= lo[j] <= hi[j]

    def envelope(z):
        c = coefficients(h, z)
        A = sum(u/(b if u >= 0 else a)**k for k, u in enumerate(c))
        B = sum(u/(a if u >= 0 else b)**k for k, u in enumerate(c))
        D = charge/(a-1)*sum(abs(u) for u in c)
        assert 0 < A <= B and D >= 0
        return A, B, D

    A, B, D = envelope(lower)
    first = (A*lo[H]-2*D-error/(lower-1))/B
    assert first > 0
    A, B, D = envelope(upper)
    last = (B*hi[H]+2*D+error/(upper-1))/A
    low = min([first/lower**H]+[lo[i]/lower**i for i in range(H+1)])
    high = max([last/upper**H]+[hi[i]/upper**i for i in range(H+1)])
    denom = 10**6
    l, u = floor(low*denom), ceil(high*denom)
    assert 0 < l <= denom <= u
    # The integer root endpoints and prefactors are rounded outwards.
    assert (lower*SCALE).denominator == (upper*SCALE).denominator == 1
    result = [h, q, beta.numerator, beta.denominator, ceil(error), int(lower*SCALE),
              int(upper*SCALE), H, lo[H], hi[H], l, u]
    print(f"h={h}, beta={beta}, error<={ceil(error)}, roots bracketed by "
          f"{result[5]} and {result[6]} over {SCALE}, "
          f"length prefactors {l} and {u} over {denom}")
    return result


def run(data, write):
    prior = {int(r["h"]): r for r in rows(data/"slope_summary.csv")}
    seed = {int(r["m"]): (int(r["minimum_seed2"]), int(r["maximum_length"]))
            for r in rows(data/"phase_certificate.csv")}
    records = [constants(r, prior[int(r["base_h"])], seed) for r in rows(data/"fixed_summary.csv")
               if r["mode"] == "stack_fixed"]
    assert records
    headers = ("h,q,beta_num,beta_den,error_ceil,lower_x1e15,upper_x1e15,anchor,"
               "anchor_min_bound,anchor_max_bound,prefactor_lo_x1e6,prefactor_hi_x1e6")
    compare(data/"growth.csv", headers, records, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(DATA, parser.parse_args().write)
