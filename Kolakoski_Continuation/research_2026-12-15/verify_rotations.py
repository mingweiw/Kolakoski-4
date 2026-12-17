#!/usr/bin/env python3
"""Cross-check infinite orbit projections by finite cycles and explicit color lists."""
import argparse
from collections import Counter
from itertools import product

from canonical_cycle import actions
from verify_odd_circles import integrate, rows
from verify_orbits import cycles, power


def maximum(g, pairs):
    # A projected list survives iff some continuation has maximum
    # period three bits beyond the retained pairs.
    labels, sizes = cycles(g)
    target = 1 << (pairs+2)
    assert max(sizes) <= target
    mask = (1 << (2*pairs))-1
    m = {i & mask for i, t in enumerate(labels) if t == target}
    if m:
        assert sizes.count(target) == 2 and len(m) == 1 << pairs
        order, u = set(), min(m)
        while u not in order:
            order.add(u)
            u = g[u] & mask
        assert order == m
        for k in range(pairs):
            bits = {(v % (4**k), (v >> (2*k)) & 1) for v in m}
            assert len(bits) == 2**(k+1)
            for prefix in {a for a, _ in bits}:
                seen = {(v >> (2*k)) % 4 for v in m if v % (4**k) == prefix}
                assert seen in ({0, 3}, {1, 2})
    return m


def signed_pairs(limit, pairs):
    a, b = actions(2*pairs+3)
    moves = a, b, power(a, -1), power(b, -1)
    tested = 0
    for n in range(1, limit+1, 2):
        for w in product(range(4), repeat=n):
            g = list(range(len(a)))
            for x in w:
                g = [moves[x][u] for u in g]
            m = maximum(g, pairs)
            assert bool(m) == (sum(x % 2 for x in w) % 2 == 0)
            if m:
                # Rotating the word transports the set by the prefix.
                s, t = moves[w[0]], moves[w[0] ^ 2]
                rot = [s[g[t[i]]] for i in range(len(a))]
                assert {s[u] % (4**pairs) for u in m} == maximum(rot, pairs)
            tested += 1
    return tested


def direct(w, depth):
    # At each cut, independently take the maximum-period cycles of
    # the whole rotated permutation. Use all extensions, no chosen ray.
    moves = actions(2*depth+3)
    for i in range(len(w)):
        g = list(range(len(moves[0])))
        for x in w[i:]+w[:i]:
            a = moves[x-1]
            g = [a[u] for u in g]
        yield maximum(g, depth)


def forward(w, pairs):
    # Compute the actual lists instead of their xor encodings.
    moves = actions(2*pairs)
    orbit = set()
    u = 0
    while u not in orbit:
        orbit.add(u)
        for x in w:
            u = moves[x-1][u]
    assert len(orbit) == 1 << pairs and u == 0
    start = orbit
    for x in w:
        yield orbit
        orbit = {moves[x-1][v] for v in orbit}
    assert orbit == start


def census(w, j, pairs, literal=False):
    table = [Counter() for _ in range(pairs)]
    it = direct(w, pairs) if literal else None
    for v in forward(w, pairs):
        if it is not None:
            assert v == next(it)
        for r in range(pairs, 0, -1):
            assert len(v) == 1 << r
            table[r-1][tuple(sorted(v))] += 1
            v = {u % (4**(r-1)) for u in v}
    for r, c in enumerate(table, 1):
        values = c.values()
        yield (j, r, len(w), len(c), max(values), sum(x == 1 for x in values),
               sum(x*x for x in values))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    opt = p.parse_args()
    checked = signed_pairs(5 if opt.extended else 3, 4 if opt.extended else 3)
    print(f"{checked} signed words checked by powering permutations.")
    records = rows("rotation_trees", "j,pairs,length,trees,max_fibre,singletons,squares")
    evidence = rows("rotation_replay", "j,length,lower_bound")
    circles = rows("odd_circles", "j,length,sum,excess")
    assert len(records) == 7*len(evidence)
    for i, (j, n, lower) in enumerate(evidence):
        assert i == j and n == circles[j][1] and lower == n
        t, peak, sq = 0, n, n*n
        for r in range(1, 8):
            a, b, size, k, m, s, q = records[7*j+r-1]
            assert (a, b, size) == (j, r, n)
            assert t <= k <= min(n, 1 << ((1 << r)-1))
            if r == 1:
                assert 2*m-n == abs(circles[j+1][3])
            assert 1 <= m <= peak and 0 <= s <= k
            assert s+2*(k-s) <= n <= s+m*(k-s)
            assert q*k >= n*n and n <= q <= min(m*n, sq) and q % 2 == n % 2
            if r >= 6:
                assert k == s == q == n and m == 1
            t, peak, sq = k, m, q
    w = bytearray([1])
    last = 7 if opt.extended else 5
    trials = 0
    for j in range(last+1):
        if j:
            w = integrate(integrate(w*2))
        assert list(census(w, j, 7, j <= (2 if opt.extended else 1))) == records[7*j:7*j+7]
        trials += len(w)
    print(f"{trials} rotations checked by actual sets of lists through 14 bits. "
          f"Independent distinctness bounds through j={len(evidence)-1}.")


if __name__ == "__main__":
    main()
