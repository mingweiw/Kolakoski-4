#!/usr/bin/env python3
"""Literal checks for the uniform group-element period laws."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F

from verify_group import build, sections
from verify_orbits import cycles


def increments(n):
    # Encode the successive doubling indicators first bit first.
    if n == 0:
        return {0: F(1)}
    ans = Counter()
    for x, p in increments(n-1).items():
        ans[2*x] += p/2
    for x, p in increments(max(0, n-2)).items():
        ans[4*x+1] += p/2
    return dict(ans)


def polynomial(n):
    f0, f1 = Counter({0: F(1)}), Counter({0: F(1), 1: F(1, 2)})
    for _ in range(2, n+1):
        f0, f1 = f1, f1 + Counter({i+1: v for i, v in f0.items()})
    return f1 if n else f0


def project(g, h):
    return bytes(y % (1 << h) for y in g[:1 << h])


def viable(g):
    return all(g[x] % 8 == x for x in range(8))


def after(x, y):
    return bytes(y[z] for z in x)


def test(p, q, h):
    G = build(h, p, q)
    size = len(G)
    by_vertex = [Counter() for _ in range(1 << h)]
    events = Counter()
    polys = Counter()
    cond = defaultdict(Counter)
    both = product_live = moment = 0
    for g, (a, b) in G.items():
        assert viable(g) == (g[0] % 2 == a % 2 == 0
                             and ((p+q)*a+(p-q)*b) % 4 == 0)
        x, y = sections(g)
        if g[0] % 2 == 0:
            both += viable(x) and viable(y)
        else:
            product_live += viable(after(x, y))
        # For each vertex store the entire doubling history at this depth.
        history = [0]
        old = [1]
        for j in range(1, h+1):
            length, periods = cycles(project(g, j))
            history = history+history
            for i, period in enumerate(length):
                prev = old[i % len(old)]
                assert period in (prev, 2*prev)
                history[i] += (period != prev) << (j-1)
            old = length
            fixed = periods.count(1)
            u = cond[g[0] % 2, a % (1 << (h//2)), b % (1 << (h//2))]
            u[j] += fixed
            u[-j] += 1
        # Independent direct truncation check of all lists at depth h.
        for i, row in enumerate(by_vertex):
            assert history[i].bit_count() == length[i].bit_length()-1
            row[history[i]] += 1
        for period in periods:
            polys[period.bit_length()-1] += 1
        events[min(periods)] += 1
        moment += fixed*fixed
    law = {i: size*v for i, v in increments(h).items()}
    assert all(dict(row) == law for row in by_vertex)
    assert polys == {i: size*v for i, v in polynomial(h).items()}
    assert 32*both == size and 8*product_live == size
    assert moment == (4*h-4)*size
    for (e, a, b), u in cond.items():
        alive = e == a % 2 == 0 and ((p+q)*a+(p-q)*b) % 4 == 0
        for j in range(3, h+1):
            assert u[j] == 8*alive*u[-j]
    print(f"{p},{q} depth {h}, {size} group elements, minimum frequencies {dict(events)}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    for p, q in [(1, 2), (2, 1), (3, 4), (2, 5)]:
        test(p, q, 5)
    if args.extended:
        test(1, 2, 6)
        test(4, 1, 6)
