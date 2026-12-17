#!/usr/bin/env python3
"""Generate the finite phase groups and check phase_group.md, including (7)."""
import argparse
from collections import Counter
from itertools import product


def decoder(h, a, p, q):
    # Bit zero is the entering color at the first integration.
    # Compute the output change of every color by literal lengths.
    out = []
    for address in range(1 << h):
        row = [a]
        result = address
        for i in range(h):
            first = (address >> i) & 1
            result ^= (len(row) % 2) << i
            if i+1 < h:
                row = [digit for j, run in enumerate(row)
                       for digit in [(p, q)[first ^ (j & 1)]] * run]
        out.append(result)
    assert len(set(out)) == len(out)
    return bytes(out)


def sections(g):
    return bytes(v >> 1 for v in g[::2]), bytes(v >> 1 for v in g[1::2])


def loop(h, a, b):
    # Coordinates in the asserted lattice at depth h, reduced modulo 2.
    # For odd h use the basis 2^m (1,1), 2^m (0,2).
    m = 1 << (h//2)
    assert a % m == b % m == 0
    a //= m
    b //= m
    if h % 2:
        assert (a-b) % 2 == 0
        b = (b-a)//2
    return a % 2, b % 2


def build(h, p, q):
    n = 1 << h
    one = bytes(range(n))
    edges = [(d, decoder(h, d, p, q)+bytes(256-n)) for d in (p, q)]
    todo = [one]
    values = {one: (0, 0)}
    loops = set()
    # Right Cayley graph. Representatives store the two label sums
    # of their actual positive words, not recursively inferred labels.
    for g in todo:
        a, b = values[g]
        sign = 1-2*(g[0] & 1)
        for digit, trans in edges:
            v = g.translate(trans)
            x, y = a+digit, b+digit*sign
            if v not in values:
                todo.append(v)
                values[v] = (x, y)
            s, t = values[v]
            loops.add(loop(h, x-s, y-t))
    # At least two different nonzero vectors span the two-bit quotient.
    assert len(loops-{(0, 0)}) >= 2
    return values


def check(last, p, q):
    levels = [None]
    s, d = p+q, p-q
    for h in range(1, last+1):
        G = build(h, p, q)
        levels.append(G)
        M = 1 << (h//2)
        assert len(G) == 1 << (((1 << h)+3*h+5)//6)
        assert {g[0] for g in G} == set(range(1 << h))
        assert len({(g[0] & 1, b % M) for g, (a, b) in G.items()}) == 2*M
        for g, (a, b) in G.items():
            assert (a-b) % 2 == 0
        if h == 1:
            continue
        N = 1 << ((h-1)//2)
        child = levels[h-1]
        actual = Counter()
        for g, (a, b) in G.items():
            x, y = sections(g)
            r, u = child[x]
            t, v = child[y]
            assert (x[0] & 1) == (y[0] & 1) == (a % 2)
            assert (u+v-s*(a % 2)) % N == 0
            assert (s*a-r-t) % N == (d*b-r+t) % N == 0
            assert (d*b-s*a+2*t) % M == 0
            if h >= 3:
                # Test the two-generation identity at the full precision.
                r0 = levels[h-2][sections(x)[0]][0]
                t0 = levels[h-2][sections(y)[0]][0]
                assert (s*s*a-2*(r0+t0)+s*d*(a % 2)) % M == 0
            actual[(x, y)] += 1
        allowed = {(x, y) for x, y in product(child, repeat=2)
                   if (x[0] & 1) == (y[0] & 1)
                   and (child[x][1]+child[y][1]-s*(x[0] & 1)) % N == 0}
        assert set(actual) == allowed and set(actual.values()) == {2}
    print(f"{p},{q} depth 1..{last} group orders", [len(x) for x in levels[1:]])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--extended", action="store_true")
    opt = args.parse_args()
    for p, q in [(1, 2), (2, 1), (2, 3), (5, 2), (1, 4)]:
        check(6, p, q)
    if opt.extended:
        for p, q in product(range(1, 9), repeat=2):
            if (p+q) % 2:
                check(5, p, q)
