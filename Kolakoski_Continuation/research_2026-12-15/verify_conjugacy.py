#!/usr/bin/env python3
"""Finite tests of conjugacy.md by permutations on lists. Root is low bit."""
import argparse
from functools import lru_cache
from itertools import product

from verify_group import build
from verify_orbits import power


def mul(*items):
    out = items[0]
    for g in items[1:]:
        out = tuple(g[x] for x in out)
    return out


def exp(g, r):
    return tuple(power(g, r))


def flip(h):
    return tuple(i ^ 1 for i in range(1 << h))


def pair(x, y):
    return tuple(v for a, b in zip(x, y) for v in (2*a, 2*b+1))


def sections(g):
    return tuple(v//2 for v in g[::2]), tuple(v//2 for v in g[1::2])


def image(x, R):
    return mul(exp(R, -1), x, R)


@lru_cache(None)
def alphabet(P, h):
    if not h:
        return (0,), (0,)
    Y = pair(*alphabet(P, h-1))
    return tuple(mul(exp(Y, a), flip(h)) for a in P)


def realize(P, h, a, b):
    assert (a-b) % 2 == 0
    if not h:
        return (0,)
    Y = pair(*alphabet(P, h-1))
    F = flip(h)
    return mul(exp(Y, (a+b)//2), F, exp(Y, (a-b)//2), F)


@lru_cache(4096)
def read(P, g):
    """Test all finite dihedral constraints, returning forced labels."""
    n = len(g)
    assert not (n & (n-1))
    h = n.bit_length()-1
    if h == 0:
        assert g == (0,)
        return 0, 0, 0
    e = g[0] & 1
    if h == 1:
        assert g == (e, 1-e)
        return e, 0, 0
    s, d = sum(P), P[0]-P[1]
    M, N = 1 << (h//2), 1 << ((h-1)//2)
    x, y = sections(g)
    assert all((v ^ i ^ e) & 1 == 0 for i, v in enumerate(g))
    f, r, c = read(P, x)
    t, l, b = read(P, y)
    assert f == t and (b+c-s*f) % N == 0
    u = read(P, sections(x)[0])[1]
    w = read(P, sections(y)[0])[1]
    a = ((2*(u+w)-s*d*f)*pow(s*s, -1, M)) % M
    z = ((s*a-2*l)*pow(d, -1, M)) % M
    assert a % 2 == z % 2 == f
    assert (r+l-s*a) % N == (r-l-d*z) % N == 0
    return e, a, z


def make(P, Q, h, v, change=0):
    """Construct the infinite formulas truncated at h, using modular integers."""
    s, d = sum(P), P[0]-P[1]
    t, D = sum(Q), Q[0]-Q[1]
    M = 1 << (h+4)
    V = [v*pow(t*pow(s, -1, M), i, M) % M for i in range(h+4)]
    u = [d*x*pow(D, -1, M) % M for x in V[1:]]
    beta = [((s*u[i+1]-t)*pow(D, -1, M)+4*(i+1)*change) % M
            for i in range(h+1)]
    R = (0,)
    for i in reversed(range(h)):
        a = D*beta[i]//2
        b = (s*u[i+1]-t)//2+beta[i+1]
        w = realize(Q, h-i-1, a, b)
        R = pair(R, mul(R, w))
    assert R[0] == 0
    return R, u[0], beta[0]


def verify(P, Q, h, v, change=0):
    R, u, beta = make(P, Q, h, v, change)
    assert sorted(R) == list(range(1 << h))
    A, B = alphabet(P, h)
    M = 1 << (h//2)
    F = flip(h)
    Y = pair(*alphabet(P, h-1))
    for x in (A, B, F, Y, mul(A, B, B, A, F), mul(A, B, exp(A, -1), B)):
        e, a, b = read(P, x)
        g = image(x, R)
        assert read(Q, g) == (e, v*a % M, (u*b+beta*e) % M)
    if P == Q and v == 1:
        read(P, R)
    if sum(P) == sum(Q):
        for x in (A, B):
            read(Q, x)
    if h >= 2:
        prev = make(P, Q, h-1, v, change)[0]
        assert tuple(i % (1 << (h-1)) for i in R[:1 << (h-1)]) == prev


def splitting(P, h):
    s = sum(P)
    U, _, beta = make(P, P, h-1, 5)
    t = (beta+2*s)//2
    U = mul(U, realize(P, h-1, t, t))
    J = tuple(reversed(range(1 << (h-1))))
    w = mul(exp(U, -1), J, U, J)
    assert read(P, w)[::2] == (0, 0)
    R = pair(U, mul(J, U, J))
    J = tuple(reversed(range(1 << h)))
    assert mul(R, J) == mul(J, R)
    M = 1 << (h//2)
    for x in alphabet(P, h):
        assert read(P, image(x, J))[1] == -read(P, x)[1] % M
        assert read(P, image(x, R))[1] == 5*read(P, x)[1] % M


def full(P, Q, h):
    # Generate independently by literal positive expansions.
    S, T = build(h, *P), build(h, *Q)
    R = make(P, Q, h, 3, 2)[0]
    inverse = exp(R, -1)
    assert {bytes(mul(inverse, x, R)) for x in S} == set(T)
    if sum(P) == sum(Q):
        assert set(S) == set(T)
    kernels = [set() for _ in range(4)]
    for x in S:
        if any((x[j]-j) % 4 for j in range(4)):
            continue
        for j in range(4):
            if all((x[k]-k) % 16 == 0 for k in range(j, 16, 4)):
                kernels[j].add(x)
    assert kernels[0] == kernels[2] and kernels[1] == kernels[3]
    assert kernels[0] != kernels[1]


def main(ext):
    if not __debug__:
        raise SystemExit("Run without -O")
    for Q in ((2, 1), (2, 3), (1, 6)):
        full((1, 2), Q, 6)
    pairs = [(1, 2), (2, 3), (3, 0), (-1, -2), (4, -9)]
    cases = 0
    for P, Q in product(pairs, repeat=2):
        for h in ([7, 10, 14] if ext else [8]):
            for v in (1, 3, 5, -1):
                verify(P, Q, h, v, int(v == 1))
                cases += 1
    for P in pairs:
        for h in ([6, 10, 14] if ext else [9]):
            splitting(P, h)
    print(f"3 exact depth-6 group comparisons, {cases} conjugators, "
          f"5 alphabets for splitting, maximum depth {14 if ext else 9}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    main(ap.parse_args().extended)
