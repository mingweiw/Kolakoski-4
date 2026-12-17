#!/usr/bin/env python3
"""Exact expanded endpoints for the two geometric sequences of lengths."""
import argparse
from fractions import Fraction as F
from pathlib import Path
from subprocess import run

from early_cuts import Sums
from verify_complexity import DATA, compare, rows
from verify_coverage import integers
from verify_billion import POINTS

CAP = 1 << 53
RAW = "x,Sx,h,t,start,image,phase"
CHANGES = ("base,exponent,n,end_sum,available,largest_at,numerator,denominator,"
           "max_up_1e15,max_first8_up_1e15")
SCALE = 10**15


def upper(r):
    return -((-r.numerator*SCALE)//r.denominator)


def seeds(base):
    x = 1 if base == 2 else 2
    while x <= CAP:
        yield x
        x *= base


def generated(table, direct):
    f = {}
    previous = last = 0
    prior = None
    literal = Sums()
    for x, y, h, t, start, image, phase in table:
        assert 0 < x <= CAP and h == 30 and not t%32768
        assert start <= x and start <= image <= 2*start and image <= y
        assert x-start <= y-image <= 2*(x-start)
        assert x-previous <= y-last <= 2*(x-previous)
        assert 0 <= phase < 4 << h and not phase%2
        assert (phase>>1)&1 == 1-t%2 and phase>>(h+1) == 1-start%2
        if prior:
            a, b, c, d = prior
            if a == t:
                assert (b, c, d) == (start, image, phase)
            else:
                assert a < t and previous < start and last < image
        if x <= direct:
            assert literal(x) == y
        assert x not in f
        f[x] = y
        previous, last, prior = x, y, (t, start, image, phase)
    closure = set()
    for base in (2, 3):
        for n in seeds(base):
            while n <= CAP and n not in closure:
                closure.add(n)
                n = f[n]
    assert set(f) == closure
    return f


def changes(f):
    for base in (2, 3):
        for i, n in enumerate(seeds(base)):
            x, y = n, base*n
            diffs = []
            while y <= CAP:
                assert x < y and x in f and y in f
                diffs.append(abs(F(f[y], y)-F(f[x], x)))
                x, y = f[x], f[y]
            if diffs:
                a = max(diffs)
                yield (base, i, n, 2*f[n]-3*n, len(diffs), diffs.index(a),
                       a.numerator, a.denominator, upper(a), upper(max(diffs[:8])))


def checks(f):
    for r in rows(DATA/"prefix.csv"):
        x = int(r["end"])
        if x <= CAP:
            assert 2*f[x]-3*x == int(r["end_sum"])
    hits = 0
    for r in rows(DATA/"dyadic.csv"):
        n = int(r["n"])
        assert n == 1 << int(r["N"]) and f[n] == int(r["total"])
        x = n
        for _ in range(int(r["height"])):
            if x > CAP:
                break
            x = f[x]
        else:
            assert x == int(r["sites"])
            hits += 1
    print("independent dyadic endpoints", hits)


def compare_cuts(table, paths):
    expected = {}
    for _, _, h, t, start, image, phase in table:
        expected[h, t] = (start, phase % (2 << h))
        expected[h+1, t] = (image, phase)
    for path in paths:
        for h, t, y, p in integers(path, POINTS):
            if (h, t) in expected:
                assert expected.pop((h, t)) == (y, p)
            if not expected:
                break
    assert not expected


def replay(table, binary, depth):
    lines = ["x,h,t,start,image,phase"]
    lines.extend(",".join(map(str, (x, *rest))) for x, _, *rest in table)
    job = run([str(binary.resolve()), str(depth), "16"], text=True, check=True,
              input="\n".join(lines)+"\n", capture_output=True)
    assert job.stdout.splitlines() == ["x,Sx"]+[f"{x},{y}" for x, y, *_ in table]
    print(job.stderr.strip())


def main(args):
    path = DATA/"scale_orbits.csv"
    table = list(integers(args.raw or path, RAW))
    f = generated(table, 30_000_000 if args.extended else 2_000_000)
    checks(f)
    if args.cuts:
        compare_cuts(table, args.cuts)
    if args.bin:
        replay(table, args.bin, args.depth)
    output = list(changes(f))
    assert len(output) == 53+32
    if args.raw:
        compare(path, RAW, table, args.write)
    compare(DATA/"scale_changes.csv", CHANGES, output, args.write)
    print("distinct input lengths", len(f), "comparisons", sum(v[4] for v in output))
    print("last dyadic", output[52], "last triadic", output[-1])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path)
    cli.add_argument("--cuts", type=Path, nargs=2)
    cli.add_argument("--bin", type=Path)
    cli.add_argument("--depth", type=int, default=21)
    cli.add_argument("--extended", action="store_true")
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args())
