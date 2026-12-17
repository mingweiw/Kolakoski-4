#!/usr/bin/env python3
"""Bounds and attained minima for shift / endpoint over all early repetitions."""
import argparse
from bisect import bisect_right
from collections import defaultdict
from fractions import Fraction as F
from typing import NamedTuple

from early_cuts import Sums
from frontier import STARTS
from near_origin import LO, HI, LITERAL
from prefix_repeats import proof
from repeat_at import Returns
from return_rigidity import classify
from verify_complexity import DATA, compare
from verify_coverage import integers

CASES = "d,h,t,length,start,end,driver,shift_lower,exact,k"
RECORDS = "d,from_end,through_end,lower_numerator,lower_denominator,exact,h,t,length,start,end,shift"
BY_LENGTH = RECORDS.replace("from_end,through_end", "from_length,through_length")


class Entry(NamedTuple):
    ratio: F
    uncertain: bool
    h: int
    t: int
    size: int
    a: int
    b: int
    z: int


def read_extra(table, s):
    # Beyond the full return table, save first visits or the excluded end.
    extra = defaultdict(list)
    for h, p, k, x, *_ in integers(DATA/"early_hits.csv", STARTS):
        if h >= len(table.levels):
            extra[h].append((p, k, x))
    # Do not jump over an unmeasured height.
    current = len(table.levels)
    while current in extra:
        current += 1
    return {h: extra[h] for h in range(len(table.levels), current)}


def lower(s, table, extra, h, t, size):
    if h < len(table.levels):
        x, p, z, r, w = table.levels[h][2][t]
        assert x == s.cascade(t, h)
        return (p, z) if size else (r, w)
    key, pos = s.key(t, h)
    for p, k, x in extra[h]:
        if p > t and (k == key if size else k//2 == key//2):
            return p, x-pos
    return 0, 2*3**h-pos


def steps(s, b, z):
    k, value = 0, b
    while True:
        nxt = s(value)+1 if value < LITERAL else (value*HI)//1+1
        if nxt > b+z:
            return k
        k, value = k+1, nxt


def enumerate_cases(s, allowed, table):
    extra = read_extra(table, s)
    last = len(table.levels)-1+len(extra)
    result, cases = defaultdict(list), []
    # Denote R(x)=S(x)+1. Any tail endpoint T=R^h(t+l)
    # for h>last is at least R^(last+1)(1).
    first = s.cascade(1, last+1, 1)
    s.generate(LITERAL)
    factor = LO
    x = s(first) if first < LITERAL else 0
    for i in range(first, LITERAL):
        if (x+1)*factor.denominator < factor.numerator*i:
            factor = F(x+1, i)
        x += s.letters[i]
    assert factor > 1
    for d, terminals in sorted(allowed.items()):
        tail = None
        for t, size in terminals:
            a, b, k = t, t+size, 0
            for h in range(last+1):
                if h:
                    a, b = max(0, s(a)-1), s(b)+1
                if a == b or s.cascade(a, d) > b:
                    continue
                p, z = lower(s, table, extra, h, t, size)
                assert z > 0 and (not p or p > t)
                # Test the largest interval against the ordinary query.
                if b-a <= table.cap and a <= table.ratio*(b-a):
                    ans = table.query(a, b-a)
                    assert (ans.height, ans.driver, ans.length) == (h, t, size)
                    assert p and (ans.shift, ans.later) == (z, p)
                k = max(k, steps(s, b, z))
                cases.append((d, h, t, size, a, b, p, z, int(p != 0), k))
                result[d].append(Entry(F(z, b), not p, h, t, size, a, b, z))
            assert k and s.cascade(a, d) <= b
            tail = k if tail is None else min(tail, k)
        # Rational comparison gives a convenient integer plateau for the tail.
        bound = int(factor**tail-1)
        result[d].append(Entry(F(bound), True, -1, 0, 0, 0, 0, 0))
        print(f"d={d}, through h={last}, later h give k>={tail}, shift/end>={bound:,}")
    return result, cases


def intervals(batches, by_length=False):
    records = []
    for d, batch in sorted(batches.items()):
        # A duration with through_end=0 means the entire half-line.
        # Entry order puts an attainable minimum before an equal lower bound.
        start = 1
        if by_length:
            batch = [e._replace(ratio=F(e.z, e.b-e.a)) if e.b else e for e in batch]
        for entry in sorted(batch):
            value, uncertain, h, t, size, a, b, z = entry
            upper = b-a if by_length else b
            if upper and upper < start:
                continue
            details = (h, t, size, a, b, z) if not uncertain else ("",)*6
            records.append((d, start, upper, value.numerator, value.denominator,
                            int(not uncertain), *details))
            if not upper:
                break
            start = upper+1
        assert not records[-1][2]
    return records


def literal(s, records, through, by_length=False):
    if not through:
        return
    checks = 0
    for d in range(1, 5):
        subset = [r for r in records if r[0] == d and r[1] <= through]
        exact = [r for r in subset if r[5]]
        assert len(exact) == len(subset)
        # All ratios <= M with endpoints y<=through have the later endpoint
        # <= (1+M)*through, so a finite brute-force scan suffices.
        m = max(F(r[3], r[4]) for r in exact)
        stop = int(((5 if by_length else 1)+m)*through)+1
        s.generate(stop)
        w = bytes(s.letters[:stop])
        previous = [r[1] for r in subset]
        best = None
        for item in range(through, 0, -1):
            # For n=y-a, the condition implies floor(a/3) <= n.
            for a in range(3*item+3 if by_length else item):
                y = a+item if by_length else item
                if s.cascade(a, d) > y:
                    break
                p = w.find(w[a:y], a+1)
                checks += 1
                if p != -1:
                    rate = F(p-a, item)
                    best = rate if best is None else min(rate, best)
            row = subset[bisect_right(previous, item)-1]
            target = F(row[3], row[4])
            assert best is None or best >= target
            if row[2] <= through:
                assert best == target
    quantity = "lengths" if by_length else "endpoints"
    print(f"Literal comparisons for {checks:,} word searches at {quantity} through {through}.")


def run(args):
    proof(DATA, [])
    s = Sums()
    allowed = classify(s, False)
    batches, cases = enumerate_cases(s, allowed, Returns())
    records = intervals(batches)
    literal(s, records, args.direct)
    lengths = intervals(batches, True)
    literal(s, lengths, args.direct, True)
    compare(DATA/"return_cases.csv", CASES, cases, args.write)
    compare(DATA/"return_records.csv", RECORDS, records, args.write)
    compare(DATA/"return_by_length.csv", BY_LENGTH, lengths, args.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--direct", type=int, default=120)
    run(cli.parse_args())
