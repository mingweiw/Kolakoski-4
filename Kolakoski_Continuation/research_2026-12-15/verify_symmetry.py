#!/usr/bin/env python3
"""Graph certificates for symmetry.md. Pure integer arithmetic and no graph library."""
import argparse
from collections import Counter
from itertools import groupby, product
from tail_classes import integrate, tails

CENTERS = ("212", "11221", "12211")


def literal(word, theta, n):
    """Bit zero is the first color, 0 for 1 and 1 for 2."""
    out = theta
    for j in range(n):
        out ^= (len(word) & 1) << j
        word = integrate(word, str(1 + (theta >> j & 1)))
    return out, len(word)


def maps(n):
    """One-site permutations on all phase lists, via sections."""
    g = {1: [0], 2: [0]}
    for k in range(1, n+1):
        new = {1: [], 2: []}
        for x in range(1 << k):
            i = 1 + x%2
            y = g[i][x//2]
            new[1].append(2*y + 1-x%2)
            new[2].append(2*g[i][y] + 1-x%2)
        g = new

    def read(p, w):
        for a in w:
            p = g[int(a)][p]
        return p

    return tuple([read(p, u) for p in range(0, 1 << n, 2)] for u in CENTERS)


def components(n, extended):
    r, u, v = maps(n)
    inv = {y: 2*j for j, y in enumerate(r)}
    assert len(inv) == 1 << (n-1)
    g = {2*j: (inv[x], inv[y]) for j, (x, y) in enumerate(zip(u, v))}
    if extended or n <= 6:
        for theta in g:
            for j, perm in enumerate((r, u, v)):
                assert literal(CENTERS[j], theta, n)[0] == perm[theta//2]
    # Each prefix of length three starting in color 1 is fixed. The next two bits give
    # independent root and second-bit flips for the two generators.
    for theta, (x, y) in g.items():
        assert x%8 == y%8 == theta%8
        if n >= 5:
            assert (x^theta)%16 == (y^theta)%16 == 8
            assert (x^y)%32 == 16
    return [tuple(tuple(v >> 3 for v in g[x]) for x in range(q, 1 << n, 8))
            for q in (0, 2, 4, 6)]


def incoming(graph):
    rev = [[] for _ in graph]
    for i, targets in enumerate(graph):
        assert targets[0] != targets[1]
        for j in targets:
            rev[j].append(i)
    assert all(len(r) == 2 for r in rev)
    return rev


def isomorphisms(g, h):
    """All directed graph isomorphisms, allowing any local permutations of the arrows."""
    n = len(g)
    assert len(h) == n
    neighborhoods = [(g, incoming(g)), (h, incoming(h))]

    def refine(a, b):
        while True:
            codes, pair = {}, []
            for (forward, back), colors in zip(neighborhoods, (a, b)):
                new = []
                for x in range(n):
                    u, v = forward[x]
                    y, z = back[x]
                    r, s, t, w = colors[u], colors[v], colors[y], colors[z]
                    entry = (colors[x], min(r, s), max(r, s), min(t, w), max(t, w))
                    new.append(codes.setdefault(entry, len(codes)))
                pair.append(new)
            if Counter(pair[0]) != Counter(pair[1]):
                return
            old_count = len(set(a))
            a, b = pair
            if len(codes) == old_count:
                break
        if len(codes) == n:
            inv = {c: i for i, c in enumerate(b)}
            perm = tuple(inv[c] for c in a)
            assert len(set(perm)) == n
            assert all({perm[j] for j in g[i]} == set(h[perm[i]]) for i in range(n))
            yield perm
        else:
            _, c = min((cnt, c) for c, cnt in Counter(a).items() if cnt > 1)
            i = a.index(c)
            for j, color in enumerate(b):
                if color == c:
                    x, y = a[:], b[:]
                    x[i] = y[j] = n
                    yield from refine(x, y)

    yield from refine([0]*n, [0]*n)


def smooth(w):
    while len(w) > 1:
        r = [len(list(g)) for _, g in groupby(w)]
        if max(r) > 2:
            return False
        w = ''.join(map(str, r[int(r[0] == 1):len(r)-int(r[-1] == 1)]))
    return True


def covering():
    words = {''.join(w) for w in product("12", repeat=8) if smooth(w)}
    assert len(words) == 34
    q = tails(256)["B"]
    for p in ("111", "112", "121", "122"):
        v = "212" + q
        for i in p:
            v = integrate(v, i)
        assert words <= {v[x:x+8] for x in range(152)}
    print("All 34 smooth words of length eight covered in the first 159 sites")


def centralizer():
    # K_3 is regular and has eight commuting permutations. They are
    # the possible relabelings of the final three bits.
    g1, g2 = ([literal(d, t, 3)[0] for t in range(8)] for d in ("1", "2"))
    identity = tuple(range(8))
    elements, remain = {identity}, [identity]
    while remain:
        p = remain.pop()
        for g in (g1, g2):
            q = tuple(g[y] for y in p)
            if q not in elements:
                elements.add(q)
                remain.append(q)
    assert len(elements) == len({p[0] for p in elements}) == 8
    by_image = {p[0]: p for p in elements}
    moves = [tuple(by_image[v][x] for v in range(8)) for x in range(8)]
    for t in moves:
        assert all(g[t[v]] == t[g[v]] for v in range(8) for g in (g1, g2))
    assert sum(all(t[v]%4 == v%4 for v in range(8)) for t in moves) == 2
    return moves


def check(extended):
    covering()
    reg = centralizer()
    for n in range(5, 13):
        graphs = components(n, extended)
        if n < 6:
            continue
        if n <= 8:
            for graph in graphs:
                assert len(set(isomorphisms(graph, graph))) == 8
        if n >= 10:
            for j, g in enumerate(graphs):
                for h in graphs[:j]:
                    assert next(isomorphisms(g, h), None) is None
        if extended and n == 9:
            for graph in graphs:
                assert len(set(isomorphisms(graph, graph))) == 8
        m = 1 << (n-6)
        for g in graphs:
            for t in reg:
                p = [m*t[x//m] + x%m for x in range(len(g))]
                assert all(tuple(p[y] for y in g[x]) == g[p[x]] for x in range(len(g)))
        print(f"Level {n}, four directed graphs of order {len(graphs[0])}")
    print("All order-eight base groups and all three nonisomorphism levels verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    check(parser.parse_args().extended)
