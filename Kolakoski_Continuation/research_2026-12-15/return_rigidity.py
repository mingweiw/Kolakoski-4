#!/usr/bin/env python3
"""Enumerate the short terminal intervals in the bounded-return alternative."""
import argparse
from bisect import bisect_left, bisect_right
from collections import defaultdict

from early_cuts import Sums
from frontier import STARTS
from near_origin import HI, LO, LITERAL
from prefix_repeats import proof
from verify_complexity import DATA, compare
from verify_coverage import integers

# A terminal interval [t,t+l] here is written as (t,l) and is right-open.
# l=0 means that just the phase of the gap is prescribed.
TARGETS = {1: ((8, 0), (9, 1), (10, 1)), 2: ((4, 0),),
           3: ((3, 1),), 4: ((1, 0),)}
TABLE = "d,t,length,possible,step,left,right,deficit,reduce_steps,test_start,test_length"
CHECKS = "H,d,t,length,key,endpoint,first_cut_lower,exact,k"
SUMMARY = "H,d,last_terminal_end,from_end,k,ratio_lower"


def step(s, a, b):
    return max(0, s(a)-1), s(b)+1


def reduce_to_test(s, d, t, length):
    a, b = t, t+length
    for i in range(15):
        for x, size in TARGETS[d]:
            if a <= x and x+size <= b:
                return i, x, size
        a, b = step(s, a, b)
    raise AssertionError((d, t, length))


def classify(s, write):
    output = []
    allowed = {}
    for d in range(1, 5):
        # At t>=30, S(t)-(t+1)>=9. First exclude these at d=1.
        # Hence all later lists can be restricted to that first list.
        cases = ([(0, 1)]+[(i, j) for i in range(1, 30) for j in (0, 1)]
                 if d == 1 else allowed[1])
        possible = []
        for t, length in cases:
            a, b = t, t+length
            for j in range(40):
                gap = s.cascade(a, d)-b
                if gap <= 0 or gap >= 3*(2**d+1):
                    break
                a, b = step(s, a, b)
            else:
                raise AssertionError((d, t, length, a, b))
            ok = gap <= 0
            if ok:
                possible.append((t, length))
            r = reduce_to_test(s, d, t, length) if ok else ("", "", "")
            output.append((d, t, length, int(ok), j, a, b, gap, *r))
        assert set(TARGETS[d]) <= set(possible)
        assert max(t for t, _ in possible) == [10, 4, 3, 1][d-1]
        allowed[d] = possible
    assert s(1)-1 == 1
    compare(DATA/"terminal_intervals.csv", TABLE, output, write)
    return allowed


def test_repetition(s, sums, a, y, z, d, allowed):
    t, u, p, q = a, y, a+z, y+z
    depth = 0
    while u-t > 1:
        def parent(i, j):
            return bisect_left(sums, i+2)-1, bisect_right(sums, j-2)
        t, u = parent(t, u)
        p, q = parent(p, q)
        assert t <= u and p-t == q-u and p > t and (p-t)%2 == 0
        depth += 1
    assert (t, u-t) in allowed[d]
    k, x = s.key(t, depth)
    other, lifted = s.key(p, depth)
    assert (k == other if u > t else k//2 == other//2)
    assert a <= x < y and lifted-x == z
    assert (t == 0 or s.cascade(t, depth, -1) <= a)
    assert y <= s.cascade(u, depth, 1)
    assert sums[a] <= y
    if sums[a] == y and a:
        assert s.cascade(a, d) <= y
    return depth


def direct(s, size, allowed):
    s.generate(size+1)
    v = bytes(s.letters[:size])
    sums = [0]
    for b in v:
        sums.append(sums[-1]+b)
    cases, deepest = 0, 0
    for d in range(1, 5):
        for a in range(len(v)):
            b = max(a+1, s.cascade(a, d))
            if b >= len(v):
                break
            prefix = v[a:b]
            p = a
            while (p := v.find(prefix, p+1)) != -1:
                y, z = b, p-a
                while True:
                    deepest = max(deepest, test_repetition(s, sums, a, y, z, d, allowed))
                    cases += 1
                    if y+z >= size or v[y+z] != v[y]:
                        break
                    y += 1
    print(f"Checked {cases} near-origin repetitions, deepest derivative {deepest}.")


def certificates(s, allowed, write):
    table = defaultdict(list)
    for h, p, key, x, width, left, copy in integers(DATA/"early_hits.csv", STARTS):
        table[h].append((p, key, x))
    tests, answers = [], []
    for h, hits in sorted(table.items()):
        end = 2*3**h
        for d, cases in allowed.items():
            level, maximum = 0, None
            for t, length in cases:
                key = s.key(t, h)[0]
                def right(k):
                    return k == key if length else k//2 == key//2
                m = next((x for p, k, x in hits if p > t and right(k)), end)
                bound = s.cascade(t+length, h, 1)
                j, z = 0, bound+3
                while True:
                    w = s(z) if z < LITERAL else z*HI.numerator//HI.denominator
                    if w > m:
                        break
                    z, j = w, j+1
                assert z <= m
                tests.append((h, d, t, length, key, bound, m, int(m < end), j))
                maximum = j if maximum is None else min(maximum, j)
                level = max(level, s.cascade(t+length, h-1, 1))
            factor = (LO**maximum-1)//1
            answers.append((h, d, level, max(LITERAL, level+1), maximum, factor))
            print(f"H={h} d={d} y>{level}: k>={maximum}, z/y>={factor} from {max(LITERAL,level+1)}")
    assert answers
    compare(DATA/"terminal_checks.csv", CHECKS, tests, write)
    compare(DATA/"terminal_bounds.csv", SUMMARY, answers, write)


def run(args):
    s = Sums()
    allowed = classify(s, args.write)
    direct(s, args.direct, allowed)
    proof(DATA, [])
    certificates(s, allowed, args.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=1600)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args())
