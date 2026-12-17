#!/usr/bin/env python3
"""Finite checks for phase_frequencies, phase_coverage and restricted pressure."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product

from verify_observations import word_and_integral
from verify_coverage import tile, realize, identify


def power(p):
    return [p[x] for x in p]


def generators(h):
    # Low bit first. Equation (3) of phase_frequencies.md
    u = v = [0]
    for _ in range(h):
        a, b = power(u), power(v)
        u, v = ([z for x, y in zip(g, t) for z in (2*x+1, 2*y)]
                for g, t in ((u, v), (a, b)))
    return u, v


def orbits(u, v, mask):
    n = len(u)
    assert sorted(u) == sorted(v) == list(range(n))
    done = set()
    for initial in range(mask+1):
        todo = [initial]
        done.add(initial)
        while todo:
            x = todo.pop()
            for y in (u[x], v[x]):
                assert y & mask == initial
                if y not in done:
                    done.add(y)
                    todo.append(y)
    assert len(done) == n


def push(x, perm):
    y = [0]*len(x)
    for i, p in enumerate(perm):
        y[p] = x[i]
    return y


def plus(x, y):
    return [a+b for a, b in zip(x, y, strict=True)]


def graphs(limit):
    for h in range(limit+1):
        u, v = generators(h)
        orbits(u, v, 0)
        if h >= 2:
            orbits(power(u), power(v), 3)
        if h <= 7:
            for i in range(1 << h):
                for a, g in enumerate((u, v)):
                    assert g[i] == tile(h, 2*i+a)[1]//2
        # The only possible signed differences under observation on
        # the 1's are killed after two further projections.
        for r in range(min(h, 2)):
            z = [1-2*((i >> r) & 1) for i in range(1 << h)]
            assert not any(plus(z, push(z, u)))
            assert z == push(z, power(v))
            t = plus(z, push(z, v))
            assert t[::2] == t[1::2]
            assert not any(plus(t[::2], push(t[::2], generators(h-1)[1])))
    print(f"Checked transitivity, the four paired orbits and the two-step kernel through {limit}")


def direct(limit, T):
    w, sums = word_and_integral((T+10)*2**(limit+1))
    def at(p, h):
        for _ in range(h):
            p = sums[p]
        return p

    def phases(p, h):
        x = 0
        for j in range(h):
            x |= (1-p % 2) << j
            p = sums[p]
        return x

    def hist(n, h):
        F = [[0]*(1 << h) for _ in range(2)]
        for p in range(n):
            F[w[p]-1][phases(p, h)] += 1
        return F

    for n in range(1, T+1):
        delta = 2*sum(w[:sums[sums[n]]])-3*sums[sums[n]]
        signs = sum((-1)**(i+sums[i]) for i in range(n))
        assert 2*delta == signs+1-(2-(n-1) % 2)*(-1)**sums[n]
    for h in range(limit+1):
        u, v = generators(h)
        for n in (5, 17, T-1, T):
            A, B = hist(n, h+1)
            M = plus(A, B)
            F = hist(sums[n], h)
            E = [int(i == phases(n, h+1))-int(i == phases(0, h+1)) for i in range(2 << h)]
            for c, g in enumerate((u, v)):
                assert F[c] == plus(M[c::2], push(B[c::2], g))
                assert plus(push(F[c], g), M[c::2]) == plus(F[c], plus(M[1-c::2], E[1-c::2]))
            end = [int(i == phases(sums[n], h))-int(i == phases(0, h)) for i in range(1 << h)]
            assert plus(push(F[0], u), push(F[1], v)) == plus(plus(*F), end)

    def lengths(n, h, only):
        keys = {2*phases(p, h)+w[p]-1 for p in range(n) if not only or w[p] == 2}
        return {k: tile(h, k)[0] for k in keys}

    tests = 0
    for j in range(3, min(limit+1, 7)):
        for k in range(1, min(limit-j+1, 6)):
            for power_t in (-2, -1, 0, 1, 2, 3):
                only = power_t <= 0
                short = lengths(T, j, only)
                lower = lengths(at(T, j), k, only)
                full = lengths(T, j+k, only)
                norms = Counter()
                for key, size in full.items():
                    norms[key % (2 << j)] += Fraction(size)**power_t
                wgt = sum(Fraction(x)**power_t for x in lower.values())
                for p, value in norms.items():
                    bound = Fraction(short[p])**power_t*wgt*5**max(0, -power_t)
                    assert value <= bound
                    tests += 1
    print(f"Checked endpoints through {T}, both seed flow equations and {tests:,} restricted sums")

    count = 0
    observed = {phases(p, limit) for p in range(3, T)}
    keyed = {(phases(p, limit), w[p]) for p in range(3, T)}
    for k in range(min(5, limit)):
        m = k+1
        for c, seed in product(range(1 << k), (0, 1, 2) if k else (1, 2)):
            for a, b in product((False, True), repeat=2):
                word, _ = realize(k, 2*c, seed, a, b)
                assert identify(word)[:3] == (k, 2*c, seed)
                def hits(j):
                    r = at(T+3, j)
                    return sum(w[i:i+len(word)] == word for i in range(r-len(word)+1))
                nr = hits(k)
                assert nr >= 2**(limit-k)-(2**(limit+1)-len(keyed))
                assert nr >= sum(z % (1 << k) == c and (not seed or s == seed)
                                 for z, s in keyed)
                for blocks in range(1, limit//m+1):
                    excluded = (2**m-1)**blocks*2**(limit-m*blocks)
                    assert blocks*hits(blocks*m)+excluded >= len(observed)
                    count += 1
    print(f"Checked {count:,} phase coverage inequalities directly")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--height", type=int, default=14)
    parser.add_argument("--direct", type=int, default=7)
    parser.add_argument("--driver", type=int, default=128)
    args = parser.parse_args()
    graphs(args.height)
    direct(args.direct, args.driver)
