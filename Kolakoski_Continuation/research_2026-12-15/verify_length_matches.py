#!/usr/bin/env python3
"""Exact length marginals and rational enclosures for forward match scores."""
import argparse
import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction as F
from math import factorial, isqrt

from verify_complexity import DATA, compare, direct_counts, log_bounds, rows

UNIT = 10**12
BITS = 10**29
L2, H2 = log_bounds(F(2))
LQ, HQ = log_bounds(F(3, 2))
G_LO, G_HI = 1+L2/HQ, 1+H2/LQ


def ceil(x):
    return -((-x.numerator)//x.denominator)


def power(n):
    """Integer endpoints around n^gamma multiplied by BITS.

    Reduce ln(n) by powers of two before the atanh expansion.
    Reduce gamma*ln(n) by a second power of two before exponentiating.
    """
    if n == 1:
        return BITS, BITS
    j = n.bit_length()-1
    m = F(n, 2**j)
    a, b = log_bounds(m) if m > 1 else (0, 0)
    a, b = (a+j*L2)*G_LO, (b+j*H2)*G_HI
    k = int(a/H2)
    x, y = int((a-k*H2)*BITS), ceil((b-k*L2)*BITS)
    assert 0 <= x <= y <= BITS
    # Horner expansion through order 32. For 0 <= z <= 1 the
    # omitted tail is at most 2/33!.
    low = high = BITS
    for j in range(32, 0, -1):
        low = BITS+x*low//(j*BITS)
        high = BITS-(-y*high//(j*BITS))
    high += ceil(F(2*BITS, factorial(33)))
    assert low <= high <= low+100
    return low << k, high << k


def complexity(limit):
    metadata = list(rows(DATA/"strong_levels.csv"))
    strong = Counter({0: 1})
    with gzip.open(DATA/"strong_hist.csv.gz", "rt") as stream:
        rd = csv.reader(stream)
        assert next(rd) == ["j", "length", "words"]
        for j, l, count in rd:
            j, l, count = int(j), int(l), int(count)
            if l > limit:
                # Each generation is sorted. Its minimum increases.
                if int(metadata[j]["minimum"]) > limit:
                    break
                continue
            strong[l] += count
        else:
            raise AssertionError("short strong-word histogram")
    p = [1, 2]
    for n in range(limit-1):
        p.append(2*p[-1]-p[-2]+strong[n])
    for r in rows(DATA/"complexity.csv"):
        l = int(r["n"])
        if l <= limit:
            assert p[l] == int(r["smooth"])
    for l, (words, _, count) in enumerate(direct_counts(min(24, limit))):
        assert p[l] == words and strong[l] == count
    return p


def bracket(lo, hi, scale):
    a, b = lo*UNIT//scale, -(-hi*UNIT//scale)
    assert a <= b <= a+2
    return a, b


def main(write):
    hist = defaultdict(Counter)
    directional = defaultdict(lambda: [0, 0])
    summary = {int(r["N"]): r for r in rows(DATA/"raw_summary.csv")}
    cap = max(int(r["cap"]) for r in summary.values())
    p = complexity(cap)
    powers = [None]+[power(l) for l in range(1, cap+1)]
    for r in rows(DATA/"raw_pairs.csv"):
        n, rev, l, h, count = map(int, r.values())
        hist[n, rev][l] += count
        # Four more guard digits for directional scores.
        t = l*6**h*(UNIT*10**4)**2
        v = isqrt(t)
        directional[n, rev][0] += v*count
        directional[n, rev][1] += (v+(v*v != t))*count
    # Strict exponential margins in both coverage estimates.
    assert F(1001, 1000)**64 < 2
    assert F(66, 64)**32*64 < F(4, 3)**32
    assert F(17, 16)**16*16 < F(4, 3)**16
    out = []
    for n, s in sorted(summary.items()):
        m = 2*3**n
        limit = 3**n//2**n
        assert int(s["cap"]) == limit
        matches = hist[n, 0]
        assert matches == hist[n, 1] and sum(matches.values()) == m*(m-1)
        num = lo = hi = mixlo = mixhi = 0
        equal = 0
        for l in range(limit, 0, -1):
            count = matches[l]
            equal += count
            size = m-l+1
            assert (equal+size)*p[l] >= size*size
            a, b = powers[l]
            lo += count*a
            hi += count*b
            num += count*p[l]
            z = count*p[l]**2*BITS**2
            mixlo += z//b
            mixhi += -(-z//a)
        forward = bracket(*directional[n, 0], m*m*UNIT*10**4)
        backward = bracket(*directional[n, 1], m*m*UNIT*10**4)
        avg = [sum(x) for x in zip(directional[n, 0], directional[n, 1])]
        mean = bracket(*avg, 2*m*m*UNIT*10**4)
        assert int(s["score_low_x1e12"]) <= mean[0] <= mean[1] <= int(s["score_high_x1e12"])
        g = bracket(lo, hi, BITS*m*m)
        pure = bracket(num, num, m*m)
        mix = bracket(mixlo, mixhi, BITS*m*m)
        out.append((n, m, limit, p[limit], num, *pure, *g, *mix, *forward, *backward))
        print(f"N={n}: P {pure[0]/UNIT:.9f}, length^gamma {g[0]/UNIT:.9f}, "
              f"P^2/length^gamma {mix[0]/UNIT:.9f}")
    labels = ",".join(f"{w}_{side}_x1e12" for w in
                      ("P", "gamma", "PR", "forward", "reverse") for side in ("lo", "hi"))
    compare(DATA/"length_matches.csv", "N,sites,cap,P_cap,P_numerator,"+labels, out, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
