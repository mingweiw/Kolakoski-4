#!/usr/bin/env python3
"""Reconstruct both trit strings directly, check cap identities and the other censuses."""
import argparse
import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path

from verify import table, size

DATA = Path(__file__).resolve().parent / "data"


def trits(letter, n):
    # Use the actual self-run equation separately for the two conventions.
    if letter == "W":
        row = bytearray([2, 2])
        phase = 2
        run = 1
    else:
        row = bytearray([1, 2, 2])
        phase = 1
        run = 2
    while len(row) < n:
        row.extend([1+((phase-1+run) & 1)]*row[run])
        run += 1
    t = bytearray()
    for a in row:
        t.extend((1, 2) if a == 2 else (0,))
        if len(t) >= n:
            break
    return row[:n], t


def literal(letter, stop):
    n = size(stop)
    w, t = trits(letter, n)
    parents = []
    start = 0
    for x in range(n):
        parents.append(start)
        start += t[x] != 1
        assert w[x] == 1+((parents[-1]+(letter == "W")) & 1)
    codes = list(w)
    pos = list(range(n))
    for h in range(1, stop+1):
        width = size(h)
        for x in range(n):
            codes[x] += size(h-1)*t[pos[x]]
            pos[x] = parents[pos[x]]
        hist = Counter()
        distinct = []
        N = h
        for end in range(width, n+1, width):
            c = Counter(codes[end-width:end])
            hist.update(c.values())
            distinct.append(len(c))
            if end == size(N):
                yield (letter, N, h), (min(distinct), distinct.index(min(distinct)),
                                        max(distinct), sum(2*d < width for d in distinct),
                                        [i*hist[i] for i in range(1, max(hist)+1)])
                N += 1


def check(path, depth, pilot):
    aligned = table(DATA/"aligned.csv")
    full = table(DATA/"global.csv")
    found = {}
    values = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            name = r.pop("word")
            hist = list(map(int, r.pop("site_histogram").split()))
            N, h, n, b, d, c, low, argmin, high, half = map(int, r.values())
            key = name, N, h
            assert key not in found and name in ("K", "W")
            assert 1 <= h <= N and n == size(N) == b*size(h)
            assert 1 <= low <= high <= size(h) and 0 <= argmin < b
            assert 0 <= half <= b and (half == 0) == (2*low >= size(h))
            assert (half == b) == (2*high < size(h))
            assert (b-1)*low + high <= d <= (b-1)*high + low
            assert sum(hist) == n and hist[-1] > 0
            assert all(v >= 0 and v % i == 0 for i, v in enumerate(hist, 1))
            for cap, result in [(1, d), (2, c)]:
                assert sum(min(i, cap)*(v//i) for i, v in enumerate(hist, 1)) == result
            found[key] = low, argmin, high, half, hist
            values[key] = d, c
            if name == "W" and N >= 2:
                if h == N:
                    assert d == full[N]["distinct"]
                    assert hist == [i*v for i, v in enumerate(full[N]["histogram"]) if i]
                if h == N//2:
                    a = aligned[N]
                    assert hist == a["site_histogram"]
                    assert (low, argmin, high) == (a["min_distinct"], a["worst_index"], a["max_distinct"])
            if name == "K":
                w, w2 = values["W", N, h]
                # Changing one site per block changes each capped count by at most one.
                assert abs(d-w) <= b and abs(c-w2) <= b
            if h < N:
                prev = found[name, N-1, h]
                assert low <= prev[0] and high >= prev[2] and half >= prev[3]
                assert (low == prev[0]) == (argmin == prev[1])
                if low < prev[0]:
                    assert argmin >= b//3
                assert len(hist) >= len(prev[-1])
                assert all(a >= z for a, z in zip(hist, prev[-1]))
    last = max(k[1] for k in found)
    if not pilot:
        assert last == 25
    want = {(name, N, h) for name in ("W", "K") for N in range(1, last+1)
            for h in range(1, N+1)}
    assert found.keys() == want
    for name in ("W", "K"):
        for key, row in literal(name, min(depth, last)):
            assert found[key] == row, (key, row, found[key])
        for N in sorted({min(last, x) for x in (8, 12, 16, 20, 21, 22, 23, 24, 25)}):
            a = sum(Fraction(1, h) for h in range(1, N+1))
            cols = [[Fraction(values[name, N, h][j], size(N)) for h in range(1, N+1)]
                    for j in (0, 1)]
            scores = [sum(v/h for h, v in enumerate(col, 1)) for col in cols]
            print(name, f"N={N}, minimum mean {float(min(cols[0])):.10f},",
                  f"harmonic total {float(scores[0]):.10f},",
                  "normalized credit", *(f"{float(s/a):.10f}" for s in scores))
        if not pilot:
            for c in (0, 1):
                print(name, "N=25", f"cap={c+1}", "all heights", "minimum mean", min(
                    (Fraction(values[name, last, h][c], size(last)), h)
                    for h in range(1, last+1)))
    print(f"{len(found)} histograms checked. Direct digit and trit reconstruction to {min(depth, last)}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--path", type=Path, default=DATA/"harmonic.csv")
    parser.add_argument("--pilot", action="store_true", help="test a full triangle through any N")
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    check(args.path, 11 if args.extended else 8, args.pilot)
