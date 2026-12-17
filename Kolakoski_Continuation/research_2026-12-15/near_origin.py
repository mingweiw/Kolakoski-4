#!/usr/bin/env python3
"""Certify return-distance bounds around the start of the prescribed word."""
import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from early_cuts import Sums
from frontier import STARTS
from prefix_repeats import proof
from verify_complexity import DATA, compare, rows
from verify_coverage import integers

LO, HI = F(14999, 10000), F(15001, 10000)
LITERAL = 2*3**11
SIZE = 256
LEVELS = (20, 21, 32, 33)
LABELS = ("H,d,begin,from_end,k,ratio_lower,anchors")
CHECKS = ("H,d,begin,t,u,upper_end,left_limit,first_cut_lower,needed_cut")


def records(path, s):
    by_level = defaultdict(list)
    for h, *r in integers(path, STARTS):
        by_level[h].append(r)
    for h, table in sorted(by_level.items()):
        assert h in LEVELS
        settings, = (r for r in rows(DATA/"global.csv") if int(r["N"]) == h)
        end = int(settings["sites"])
        assert end == 2*3**h
        total = int(settings["complete_driver"])+bool(int(settings["tail"]))
        assert len(table) >= SIZE
        keys = [s.key(t, h) for t in range(SIZE+1)]
        phases = {k//2 for k, _ in keys[:SIZE]}
        pos = defaultdict(list)
        lengths = {}
        prev, last = -1, 0
        for p, k, x, width, left, copy in table:
            assert prev < p < total and last <= x < end
            assert width > 0 and left in ((1, 2) if p else (0,))
            if p < SIZE:
                assert prev+1 == p and (k, x) == keys[p]
                assert x+width == keys[p+1][1]
                assert left == (s.letters[p-1] if p else 0)
                lengths[k] = width
            assert k//2 in phases and width == lengths.setdefault(k, width)
            assert (k >> 1 & 1) == 1-p%2
            # The first two entering colors also give S(p) modulo two.
            if p and p == prev+1:
                assert x == last and left == 1+(prior_key & 1)
                assert ((prior_key ^ k) >> 2 & 1) == 2-left
            assert copy == len(pos[k])+1
            pos[k].append(x)
            prev, last, prior_key = p, x+width, k
        assert [r[0] for r in table[:SIZE]] == list(range(SIZE))
        lower = []
        for k, x in keys[:SIZE]:
            i = bisect_right(pos[k], x)
            assert i and pos[k][i-1] == x
            lower.append(pos[k][i] if i < len(pos[k]) else end)
        yield h, lower


def solve(s, h, lower, depth):
    """Maximize k for each beginning t and keep the successive records."""
    # A directed edge t -> u covers every y in (R^h(t),R^h(u)].
    # Check S^depth(P^h(t+1)) against y using the stronger P iterate.
    lo = [s.cascade(i+1, h, -1) for i in range(SIZE)]
    hi = [s.cascade(i, h, 1) for i in range(SIZE+1)]
    top = [s.cascade(x, depth, -1) if x >= LITERAL else 0 for x in lo]
    edges = defaultdict(dict)
    for i in range(1, SIZE):
        if hi[i] < LITERAL or top[i] == 0:
            continue
        # Scan from far to near so the largest certified k never decreases.
        k, num, den = 0, 1, 1
        for j in range(min(SIZE, bisect_right(hi, top[i]-6)-1), i, -1):
            while (hi[j]+3)*num*HI.numerator <= lower[i]*den*HI.denominator:
                k += 1
                num *= HI.numerator
                den *= HI.denominator
            if k > 0:
                edges[i][j] = k

    best = 0
    for t in range(1, SIZE):
        finish = s(t)+1
        if finish > SIZE:
            break
        # Values are (guaranteed exponent, path). Ties prefer short paths.
        paths = {t: (200, [t])}
        for i in range(t, finish):
            if i not in paths:
                continue
            k, path = paths[i]
            for j, bound in edges[i].items():
                if j > finish:
                    continue
                m = min(k, bound)
                if j not in paths or (m, -len(path)-1) > (paths[j][0], -len(paths[j][1])):
                    paths[j] = m, path+[j]
        if finish not in paths:
            continue
        k, path = paths[finish]
        if k <= best:
            continue
        best = k
        factor = LO**k-1
        data = (h, depth, t, hi[t]+1, k, factor.numerator//factor.denominator, " ".join(map(str, path)))
        checks = []
        for i, j in zip(path, path[1:]):
            need = (hi[j]+3)*HI**k
            wanted = -(-need.numerator//need.denominator)
            assert i < j and lower[i] >= wanted and hi[j]+6 <= top[i]
            assert lo[i] >= LITERAL and hi[i] >= LITERAL
            assert s.cascade(i+1, h+depth, -1) == top[i]
            checks.append((h, depth, t, i, j, hi[j], top[i], lower[i], wanted))
        yield data, checks


def small(s, lower):
    # Same 25-step conclusion with the small slope certificate alone.
    ref, = (r for r in rows(DATA/"slope_summary.csv") if int(r["h"]) == 12)
    assert int(ref["q"]) == 240 and int(ref["interval_error_xq"]) == 23971
    assert 224*(LITERAL+23971) <= 240*LITERAL
    lo, hi = F(671, 448), F(673, 448)
    assert (lo**25-1)//1 == 24327
    assert s(72)+1 == 109 and s.cascade(72, 21, 1) == 375551
    for t, u, cut in ((72, 79, 12171878943), (79, 109, 19830134767)):
        assert lower[t] == cut
        x, z = s.cascade(t+1, 21, -1), s.cascade(u, 21, 1)
        assert x >= LITERAL and s(x)-1 >= z+6
        assert (z+3)*hi**25 <= cut
        # Without a slope search: S(x)-1 <= 5x/3 and
        # S(x)+1 <= (5/3)(x+3)-3 by the no-triple rule.
        assert (z+6)*F(5, 3)**20 <= cut
    assert (F(4, 3)**20-1)*(375552-3) >= 314*375552


def run(args):
    if args.raw:
        assert args.write
        existing = []
        # Keep both the medium and large examples when adding a new pair.
        file = DATA/"early_hits.csv"
        if file.exists():
            existing = [r for r in integers(file, STARTS) if r[0] not in (args.height-1, args.height)]
        for h in (args.height-1, args.height):
            existing.extend(integers(Path(f"{args.raw}{h}.starts"), STARTS))
        compare(file, STARTS, sorted(existing), True)
    proof(DATA, [])
    s = Sums()
    output, evidence = [], []
    for h, lower in records(DATA/"early_hits.csv", s):
        if h == 21:
            small(s, lower)
        for d in range(1, 5):
            for row, witnesses in solve(s, h, lower, d):
                output.append(row)
                evidence.extend(witnesses)
    assert output
    compare(DATA/"early_bounds.csv", LABELS, output, args.write)
    compare(DATA/"early_checks.csv", CHECKS, evidence, args.write)
    for d in range(1, 5):
        best = max((r for r in output if r[1] == d), key=lambda r: (r[5], -r[3]))
        print(f"d={d} H={best[0]}, y>={best[3]}, shifts >= {best[5]} y, chain {best[-1]}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, help="stem passed to wide_counts")
    cli.add_argument("--height", type=int, default=33, choices=(21, 33))
    cli.add_argument("--write", action="store_true")
    run(cli.parse_args())
