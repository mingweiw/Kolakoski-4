#!/usr/bin/env python3
"""Check the paired count tables, two-step power calculations and bounds."""
import argparse
import csv
from collections import Counter
from itertools import product
from pathlib import Path

from verify_observations import word_and_integral
from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
GRID = 100000


def paired(direct, path):
    rows = {}
    with path.open() as f:
        for r in csv.DictReader(f):
            n, sites, h, tiles, missing, lo, ilo, hi, ihi = map(int, r.values())
            assert 1 <= h <= n and 0 <= missing < 2**h
            assert 0 <= ilo < 2**h and 0 <= ihi < 2**h and (lo == 0) == bool(missing)
            assert 0 <= lo <= hi and lo*2**h <= tiles <= hi*(2**h-missing)
            assert (n, h) not in rows
            rows[n, h] = (sites, tiles, missing, lo, ilo, hi, ihi)
    with (DATA / "global.csv").open() as f:
        prefix = {int(r["N"]): r for r in csv.DictReader(f)}
    last = max(n for n, _ in rows)
    assert len(rows) == last*(last+1)//2-1
    direct = min(last, direct)
    w, integral = word_and_integral(2*3**direct)
    for n in range(2, last+1):
        sites = 2*3**n-int(prefix[n]["tail"])
        assert rows[n, n][1] == int(prefix[n]["complete_driver"])
        prev = sites
        for h in range(1, n+1):
            length, tiles, missing, lo, ilo, hi, ihi = rows[n, h]
            assert length == sites and tiles <= prev <= 2*tiles
            if h != n:
                later = rows[n, h+1]
                assert lo >= 3*later[3] and hi <= 3*later[5]
            if n <= direct:
                assert integral[tiles] == prev
                counts = [0]*2**h
                for i in range(tiles):
                    key = w[i]-1
                    index = i
                    for j in range(1, h):
                        key += (1-index%2) << j
                        index = integral[index]
                    counts[key] += 1
                assert (missing, lo, ilo, hi, ihi) == (
                    counts.count(0), min(counts), counts.index(min(counts)),
                    max(counts), counts.index(max(counts)))
            prev = tiles
    print(f"paired counts consistent through N = {last}, literal through N = {direct}")
    return rows, last


def literal_power(h, steps, coeff, scale):
    # Use tuple keys in lexicographic order instead of C++ bit encodings.
    phases = list(product((1, 2), repeat=h))
    idx = {p: i for i, p in enumerate(phases)}
    n = len(idx)
    edges = [Counter() for _ in range(n)]
    hits = [0]*n
    for p in product((1, 2), repeat=h+2):
        top, _ = expand((p[0],), p[1:3])
        colors = p[3:]+(1,)
        tiles = []
        total = 0
        for a in top:
            key = idx[(a,)+colors[:-1]]
            sign = 3-2*colors[-1]
            lower, colors = expand((a,), colors)
            tiles.append((key, sign, len(lower)))
            total += len(lower)
        for i, sign, _ in tiles:
            hits[i] += 1
            for j, s, size in tiles:
                edges[i][j] += sign*s*(coeff*size//(9*total))
    assert all(x == 9 for x in hits)
    totals = [0]*n
    for i in range(n):
        x = [0]*n
        x[i] = scale
        for _ in range(steps):
            y = [sum(v*x[j] for j, v in e.items()) for e in edges]
            x = [s//coeff if s >= 0 else -((-s)//coeff) for s in y]
        for j, v in enumerate(x):
            totals[j] += abs(v)
    return max(totals)


def canonical(direct):
    result = {}
    with (DATA / "weighted_powers.csv").open() as f:
        for expected, row in enumerate(csv.DictReader(f), 1):
            h, t, coeff, scale, y, err = map(int, row.values())
            assert h == expected and coeff == 2**30 and scale == 2**32
            assert err == t*(2**h+36*(scale//coeff)) and 0 <= y < scale
            if h <= direct:
                assert literal_power(h, t, coeff, scale) == y
            lo, hi = 0, GRID
            while lo+1 < hi:
                mid = (lo+hi)//2
                if (y+err)*GRID**t <= scale*(GRID-mid)**t:
                    lo = mid
                else:
                    hi = mid
            assert lo > 0
            result[h] = lo
    print(f"minimum canonical bound over h = 1..{h} is {min(result.values())}/{GRID}")
    return result


def check(direct, power, path, write):
    paired_rows, last = paired(direct, path)
    lower = canonical(power)
    lines = ["N,h,canonical_x100000,pair_min_h_plus_two,pair_max_h,bound_x100000"]
    bounds = {}
    for n in range(3, last+1):
        for h, value in lower.items():
            if h+2 > n:
                continue
            lo, hi = paired_rows[n, h+2][3], paired_rows[n, h][5]
            assert 9*lo <= hi
            empirical = value*9*lo//hi
            bounds[n, h] = empirical
            lines.append(",".join(map(str, (n, h, value, lo, hi, empirical))))
    target = DATA / "weighted_bounds.csv"
    output = "\n".join(lines)+"\n"
    if write:
        target.write_text(output)
    else:
        assert target.read_text() == output
    for mode in ("canonical", "classical"):
        with (DATA / f"weighted_{mode}.csv").open() as f:
            for expected, row in enumerate(csv.DictReader(f), 1):
                h, n, active = (int(row[k]) for k in ("h", "dimension", "active"))
                assert h == expected and n == active == 2**h
                trial = float(row["estimated_gap"])
                assert 0 <= trial <= 1 and float(row["residual"]) < 1e-6
                if h in lower:
                    lower_bound = lower[h] if mode == "canonical" else bounds[24, h]
                    assert trial >= lower_bound/GRID
    for n in sorted({24, last}):
        print(f"N = {n}, minimum empirical bound is "
              f"{min(bounds[n, h] for h in lower)}/{GRID}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=10)
    parser.add_argument("--power", type=int, default=5)
    parser.add_argument("--input", type=Path, default=DATA / "paired.csv")
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    check(opts.direct, opts.power, opts.input, opts.write)
