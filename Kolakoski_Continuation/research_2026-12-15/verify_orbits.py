#!/usr/bin/env python3
"""Orbit checks by literal permutation powers, independent of the palindrome proof."""
import argparse
from itertools import product


def power(g, r):
    out = [-1]*len(g)
    for v in range(len(g)):
        if out[v] != -1:
            continue
        orbit = [v]
        x = g[v]
        while x != v:
            assert len(orbit) < len(g)
            orbit.append(x)
            x = g[x]
        for i, w in enumerate(orbit):
            out[w] = orbit[(i+r) % len(orbit)]
    return out


def cycles(g):
    lengths = [0]*len(g)
    sizes = []
    for start in range(len(g)):
        if lengths[start]:
            continue
        orbit = [start]
        x = g[start]
        while x != start:
            orbit.append(x)
            x = g[x]
        sizes.append(len(orbit))
        for v in orbit:
            lengths[v] = len(orbit)
    return lengths, sizes


def check(p, q, last):
    assert p % 2 and q % 2 == 0
    previous = [0], [0]
    z = 0
    tested = 0
    for n in range(1, last+1):
        m = 1 << n
        g = []
        for e in (p, q):
            g.append([2*i+1-j for pair in zip(*(power(t, e) for t in previous))
                      for j, i in enumerate(pair)])
        a, b = g
        assert sorted(a) == sorted(b) == list(range(m))
        fixed = [i for i, y in enumerate(a) if i+y == m-1]
        assert len(fixed) == min(m, 4)
        if n >= 2:
            assert len({i % (m//4) for i in fixed}) == 1
        if n >= 2:
            assert all(i+y != m-1 for i, y in enumerate(b))
        z = 2*power(previous[0], (1-p)//2)[z]
        assert z in fixed
        if p == 1:
            assert z == 0
        if p == -1:
            assert z == sum(1 << i for i in range(1, n, 2))
        target = 1 << ((n+1)//2)
        for entry in [a, b]:
            assert all(entry[m-1-entry[m-1-i]] == i for i in range(m))
        # Include signed palindromes without freely reducing the word.
        signed = a, b, power(a, -1), power(b, -1)
        for i in range(3 if n <= 8 else (2 if n <= 11 else 1)):
            for half in product(range(4), repeat=i):
                word = a
                for t in half+half[::-1]:
                    word = [signed[t][y] for y in word]
                length, periods = cycles(word)
                assert max(periods) == target
                assert length[z] == target
                # The complementary ray is for the reversed word.
                reverse = list(range(m))
                for t in half+half[::-1]+(0,):
                    reverse = [signed[t][y] for y in reverse]
                assert cycles(reverse)[0][m-1-z] == target
                assert all(length[x] == target for x in fixed)
                if n % 2 and n >= 3:
                    assert periods.count(target) == 2
                tested += 1
        previous = a, b
    return tested


def literal(q, limit):
    def expand(w):
        return [digit for i, a in enumerate(w) for digit in [1 if i % 2 == 0 else q]*a]
    w = [1]
    j = 0
    while len(w) < limit:
        j += 1
        v = expand(w+w)
        assert len(v) == 2*sum(w)
        assert v[0] == 1 and v[1:] == v[:0:-1]
        nxt = expand(v)
        assert len(nxt) == (1+q)*sum(w)
        assert nxt[0] == 1 and nxt[1:] == nxt[:0:-1] and len(nxt) % 2 == 1
        w = nxt
    print(f"Literal q={q} j={j} length {len(w)}")
    # For very small j compare also to a single uninterrupted expansion
    # of 2^j copies of 1 on the all-1 phase list.
    w = [1]
    for j in range(1, 4):
        w = expand(expand(w+w))
        v = [1]*(1 << j)
        for _ in range(2*j):
            v = expand(v)
        assert v == w


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended", action="store_true")
    opt = parser.parse_args()
    runs = 0
    for p in (1, -1, 3, -3, 5):
        for q in (2, 4, 0, -2):
            runs += check(p, q, 12 if opt.extended else 9)
    if opt.extended:
        for p in (1, -1, 3, -5):
            runs += check(p, 2, 16)
    print(f"{runs} permutation orbit tests passed")
    for q in (2, 4, 6):
        literal(q, 100000 if opt.extended else 3000)
