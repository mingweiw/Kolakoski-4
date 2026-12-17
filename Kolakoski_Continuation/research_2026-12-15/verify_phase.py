#!/usr/bin/env python3
"""Verify phase-gap certificates. No third-party packages are needed."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"


def read(path):
    with path.open() as f:
        yield from csv.reader(f)


def certificate(direct):
    rows = list(read(DATA / "phase_certificate.csv"))
    bounds = list(read(DATA / "tile_bounds.csv"))[1:]
    margin = peak = 1
    for i, vals in enumerate(bounds, 1):
        j, length, height_peak, height_margin = map(int, vals)
        assert i == j and 1 <= height_peak <= length <= 2**j
        assert height_margin == margin+peak and height_peak <= height_margin
        margin, peak = height_margin, height_peak
        if i > 1:
            assert int(bounds[i-2][1]) <= length <= 2*int(bounds[i-2][1])
    previous = Fraction(1)
    for i, row in enumerate(rows[1:], start=1):
        m, n, mass, scale, rounded, low, high = map(int, row)
        assert (m, n, mass, scale) == (i, 2**i, 3**i, 2**30)
        assert 1 <= low <= high <= 2**m
        assert int(bounds[m-1][1]) == high
        upper = Fraction(rounded, scale*mass)
        assert 0 < upper <= previous
        previous = upper
        if m <= direct:
            lengths, square, peak = [], Counter(), 0
            for a in (1, 2):
                for phases in product((1, 2), repeat=m-1):
                    w, _ = expand((a,), phases+(1,))
                    peak = max(peak, abs(w.count(2)-w.count(1)))
                    square[len(w)] += (w.count(2)-w.count(1))**2
                    if a == 2:
                        lengths.append(len(w))
            assert (min(lengths), max(lengths)) == (low, high)
            assert int(bounds[m-1][2]) == peak
            assert sum((scale*value+l-1)//l for l, value in square.items()) == rounded
        gap_bound = upper*Fraction(95*33*high, 32*17*low)
        if m == 26:
            assert gap_bound < Fraction(75, 10**7)
            print(f"m = 26, exact upper bound under nonergodicity {gap_bound}")
        if m == 30:
            assert gap_bound < Fraction(14576, 10**10)
            assert upper*Fraction(95,32*low)*Fraction(3,2)**m < Fraction(36632,10**11)
    assert len(rows) >= 27
    print(f"m = {m}, upper bound under nonergodicity {float(gap_bound):.12g}")
    tail = upper*Fraction(95,32*low)*Fraction(3,2)**m
    print(f"m = {m}, after the remote-phase comparison {float(tail):.12g}")


def pattern_counts():
    for s, pattern, expected in [(1, (2, 2), 1), (5, (2, 1, 2), 50)]:
        count = total = 0
        for a in (1, 2):
            for p in product((1, 2), repeat=s):
                w, _ = expand((a,), p)
                total += len(w)
                seen = set()
                for i in range(len(w)):
                    if w[i:i+len(pattern)] == pattern:
                        assert not seen.intersection({i, i+len(pattern)-1})
                        seen.update({i, i+len(pattern)-1})
                        count += 1
        assert count == expected and total == 2*3**s
    # 6+(sqrt(6)+sqrt(243/5))^2 < 95
    assert 4*6*Fraction(243, 5) < (95-12-Fraction(243, 5))**2


def literal_power(h, steps, scale):
    bits = list(product((1, 2), repeat=h-1))
    keys = {p: i for i, p in enumerate(bits)}
    edges = [[] for p in bits]
    for i, p in enumerate(bits):
        for a in (1, 2):
            _, q = expand((a,), p+(1,))
            j, sign = keys[q[:-1]], 3-2*q[-1]
            edges[i].append((j, sign))
            edges[j].append((i, sign))
    assert all(len(e) == 4 for e in edges)

    def truncate(s):
        return s//4 if s >= 0 else -((-s)//4)

    worst = 0
    for i in range(len(bits)):
        x = [0]*len(bits)
        x[i] = scale
        for _ in range(steps):
            x = [truncate(sum(s*x[j] for j, s in es)) for es in edges]
        worst = max(worst, sum(map(abs, x)))
    return worst


def lower_bounds(direct):
    lower = {}
    for i, row in enumerate(list(read(DATA / "phase_powers.csv"))[1:], start=2):
        h, t, scale, largest, error = map(int, row)
        assert (h, scale, error) == (i, 2**58, t*2**(h-1)) and 0 <= largest <= scale
        if h <= direct:
            assert literal_power(h, t, scale) == largest
        # Find the largest j/10000 certified by exact integer comparison.
        left, right = 0, 10000
        while left+1 < right:
            mid = (left+right)//2
            if (largest+error)*10000**t <= scale*(10000-mid)**t:
                left = mid
            else:
                right = mid
        lower[h] = Fraction(left, 10000)
    print(f"rigorous minimum lower bound over 2..{max(lower)} is {min(lower.values())}")
    return lower


def compare(lower):
    for i, row in enumerate(list(read(DATA / "phase_numeric.csv"))[1:], start=2):
        h, n, num, den = map(int, row[:4])
        assert h == i and n == 2**(h-1) and 0 < num <= den
        assert abs(num/den - float(row[4])) < 1e-11 and float(row[5]) < 1e-5
        assert lower.get(h, 0) <= Fraction(num, den)
    print(f"numerical Rayleigh table consistent through h = {h}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--literal", type=int, default=12, help="last height for literal tile enumeration")
    parser.add_argument("--power", type=int, default=8, help="last height for literal matrix powers")
    args = parser.parse_args()
    pattern_counts()
    certificate(args.literal)
    compare(lower_bounds(args.power))
