#!/usr/bin/env python3
"""Check exact prefix and uniform-cut length moments and trit collisions."""
import argparse
import csv
from itertools import product
from math import isqrt
from pathlib import Path

from verify_observations import word_and_integral
from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
SCALE = 10**12
HEADER = ("N,h,B_actual_up_x1e12,B_canonical_up_x1e12,trit_collision_up_x1e12,"
          "cut_collision_up_x1e12,inverse_cost_down_x1e12")


def rows(name):
    with (DATA / name).open() as stream:
        yield from csv.DictReader(stream)


def rounded(x, y):
    return (x*SCALE+y-1)//y


def literal(h, t, mass, word, integral):
    lengths = [0]*(1 << h)
    # Fix the last color to one and expand independently of actual cuts.
    for p in product((1, 2), repeat=h):
        value = sum((a-1) << j for j, a in enumerate(p))
        lengths[value] = len(expand(p[:1], p[1:]+(1,))[0])
    assert sum(lengths) == 3**h
    count = [0]*(1 << h)
    prev = 0
    squares = 0
    for i in range(t):
        key = word[i]-1
        left, right = i, i+1
        for j in range(1, h+1):
            if j < h:
                key += (1-left%2) << j
            left, right = integral[left], integral[right]
        assert prev == left and right-left == lengths[key]
        prev = right
        count[key] += 1
        squares += (right-left)**2
    assert prev == mass
    return (min(count), max(count), squares,
            sum(c*c*l for c, l in zip(count, lengths)), sum(l*l for l in lengths),
            sum((c*l)**2 for c, l in zip(count, lengths)))


def check(direct):
    g = {int(r["N"]): r for r in rows("global.csv")}
    cuts = {(int(r["N"]), int(r["h"])): r for r in rows("paired.csv")}
    lens = {int(r["N"]): r for r in rows("lengths.csv")}
    cert = {int(r["m"]): r for r in rows("phase_certificate.csv")}
    lines = [HEADER]
    canonical = {0: 1}
    files = sorted(DATA.glob("moments[0-9]*.csv"), key=lambda p: int(p.stem[7:]))
    assert files
    for path in files:
        n = int(path.stem[7:])
        mass = 2*3**n-int(g[n]["tail"])
        if n <= direct:
            w, integral = word_and_integral(2*3**n)
        prev = 0
        ratios = []
        for r in rows(path):
            nn, h, m, t, lo, hi, a, b, c, e = map(int, r.values())
            assert m == mass and n == nn and h == prev+1 <= n
            ref = cuts[n, h]
            assert [m, t, lo, hi] == [int(ref[k]) for k in
                                     ("sites", "tiles", "min_count", "max_count")]
            mm = m*m
            u = 3**h
            longest = int(lens[h]["max_length"]) if h >= 2 else 2
            assert mm <= t*a <= t*m*longest and lo*c <= a <= hi*c
            assert m*lo <= b <= m*hi and mm <= u*b
            assert c*(1 << h) >= u*u and c <= longest*u
            assert mm <= (1 << h)*e and lo*a <= e <= hi*a
            assert a*a <= c*e and b <= e <= longest*b
            # Projection onto shorter trits can only reduce the second moment.
            if prev:
                assert last_b <= 3*b
            last_b = b
            assert canonical.setdefault(h, c) == c
            # Twice the sum of squares at h minus nine times the one at h-1
            # equals the sum of squared imbalances over the h-1 pairs.
            z = 2*c-9*canonical[h-1]
            assert z >= 1 and z%2 == 1
            if prev in cert:
                y = cert[prev]
                rounded_sum, scale = int(y["rounded"]), int(y["scale"])
                maximum = int(y["maximum_length"])
                assert rounded_sum-maximum <= z*scale <= rounded_sum*maximum
            if n <= direct:
                assert (lo, hi, a, b, c, e) == literal(h, t, m, w, integral)
            if h == n:
                assert a == int(lens[h]["sum_squares"])
                assert b <= 2*int(g[n]["collision_numerator"])
            rad = [rounded(t*a, mm), rounded(c*(1 << h), u*u), rounded(u*b, mm),
                   rounded((1 << h)*e, mm), isqrt((SCALE*mm)**2 // (6**h*b*e))]
            lines.append(",".join(map(str, [n, h]+rad)))
            ratios.append(rad)
            prev = h
        assert prev == n
        print(f"N={n}: maximum actual B <= {max(q[0] for q in ratios)}/{SCALE}, "
              f"top B (uniform cuts) <= {rad[1]}/{SCALE}, "
              f"exp(trit entropy deficit) <= {rad[2]}/{SCALE}")
        print(f"sum of inverse costs for h > N/2 is at least "
              f"{sum(v[4] for v in ratios[n//2:])}/{SCALE}")
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--direct", type=int, default=10, choices=range(0, 15))
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = check(args.direct)
    target = DATA / "moment_summary.csv"
    if args.write:
        target.write_text(result)
    else:
        assert target.read_text() == result
