#!/usr/bin/env python3
"""Outward rational bounds for two sampling laws on all finite tiles."""
import argparse
from fractions import Fraction as F
from itertools import product
from math import isqrt
from verify_complexity import DATA, compare, extend, rows

S = 10**12


def ceil(x):
    return -(-x.numerator//x.denominator)


def direct(stop):
    a = [F(1)]
    second = [F(1)]
    overlap = [F(1)]
    for h in range(1, stop+1):
        sums = {}
        for bits in product((1, 2), repeat=h):
            word = bytes(bits[:1])
            for c in bits[1:]+(1,):
                word = extend(word, c)
            l = len(word)
            if l not in sums:
                sums[l] = [0, 0]
            sums[l][0] += 1
            sums[l][1] += (2*sum(word)-3*l)**2
        assert sum(l*n for l, (n, _) in sums.items()) == 3**h
        a.append(sum(F(v, l) for l, (_, v) in sums.items())/3**h)
        second.append(F(2**h, 9**h)*sum(n*l*l for l, (n, _) in sums.items()))
        overlap.append(sum(n*min(F(1, 2**h), F(l, 3**h)) for l, (n, _) in sums.items()))
    return a, second, overlap


def report(check, write):
    a, second, overlap = direct(check)
    u = [F(1)]
    l = [F(1)]
    for r in rows(DATA/"phase_certificate.csv"):
        h = int(r["m"])
        assert h == len(u)
        y = int(r["rounded"])
        scale = int(r["scale"])*3**h
        # Rounding was done once per integer length in [1,maximum].
        u.append(F(y, scale))
        l.append(F(y-int(r["maximum_length"]), scale))
        assert 0 < l[h] <= u[h] <= l[h-1]
        if h <= check:
            assert l[h] <= a[h] <= u[h]
    n = max(int(p.stem[7:]) for p in DATA.glob("moments[0-9]*.csv"))
    assert check < len(u) and n == len(u)
    lines = []
    prev2, prev_overlap = F(1), S
    for row in rows(DATA/f"moments{n}.csv"):
        h = int(row["h"])
        assert h == len(lines)+1
        f2 = F((1 << h)*int(row["canonical_squares"]), 9**h)
        assert f2 >= prev2
        prev2 = f2
        x = (f2-1)*S*S/4
        s = isqrt(x.numerator//x.denominator)
        if s*s < x:
            s += 1
        ol = max(0, S-s)
        assert ol <= prev_overlap
        prev_overlap = ol
        if h <= check:
            assert f2 == second[h]
            assert F(ol, S) <= overlap[h] <= overlap[h-1]
        # Include height zero in the entropy up to height h.
        lo, hi = sum(l[:h]), sum(u[:h])
        kl_lo, kl_hi = lo/18, hi*F(49, 864)
        assert 0 < kl_lo <= kl_hi
        lines.append((h, int(S*lo), ceil(S*hi), int(S*kl_lo), ceil(S*kl_hi),
                      ceil(S*f2), ol, int(S/(4*f2))))
    assert len(lines) == n
    labels = ("h,sumA_lower_x1e12,sumA_upper_x1e12,KL_lower_x1e12,KL_upper_x1e12,"
              "second_upper_x1e12,overlap_lower_x1e12,prob_ge_half_lower_x1e12")
    compare(DATA/"regular.csv", labels, lines, write)
    print(f"Sampling and entropy bounds through height {n}, literal comparison through {check}")
    print("Last row (outward at scale 10^12)", *lines[-1])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--direct", type=int, default=10)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    report(args.direct, args.write)
