#!/usr/bin/env python3
"""Integer check of a recursive Dirichlet-form bound on all phase graphs."""
import argparse
import json
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, lcm
from pathlib import Path
from random import Random

from phase_transfer import Vector, unit, inner, transfer, words

HERE = Path(__file__).resolve().parent


def symmetric(lower):
    size = len(lower)
    assert all(len(row) == i+1 for i, row in enumerate(lower))
    assert all(type(v) is int for row in lower for v in row)
    return [[lower[max(i,j)][min(i,j)] for j in range(size)] for i in range(size)]


def positive(matrix, shift=0, sign=1):
    """Prove sign*A-shift*I positive, using an integer square and diagonal dominance."""
    n = len(matrix)
    assert n and all(len(row) == n for row in matrix)
    scale = 1 << 128
    # Build triangular L by rounded Cholesky, reserving 1/4 before scaling.
    # All entries and residuals are integers. Only the final residual test matters.
    rows = []
    off = [0]*n
    diag = []
    for i, row in enumerate(matrix):
        r = []
        for j, prev in enumerate(rows):
            v = (sign*row[j])*scale - sum(a*b for a, b in zip(r, prev))
            x = (v+prev[j]//2)//prev[j]
            r.append(x)
            e = abs(v - x*prev[j])
            off[i] += e
            off[j] += e
        v = (sign*row[i]-shift)*scale - sum(a*a for a in r)
        x = isqrt(v-scale//4)
        r.append(x)
        diag.append(v-x*x)
        rows.append(r)
    assert all(d > b for d, b in zip(diag, off))


def decode(data):
    rows = []
    for row in data:
        v = Vector()
        for j, w, numerator, denominator in row:
            assert j in (0, 1, 2) and denominator > 0
            assert all(e in (-1, 0, 1) for e in w)
            assert all(e != -f for e, f in zip(w, w[1:]))
            assert j != 1 or not w or w[-1] != 0
            assert (j, tuple(w)) not in v
            v[j, tuple(w)] = Q(numerator, denominator)
        rows.append(v)
    assert all(unit(j) in rows for j in range(3))
    return rows


def error(gamma, features, basis, weight, gram):
    """Return the l1 sum of the residual coefficients, as an exact fraction."""
    d = lcm(*(Q(b).denominator for row in (*features, basis) for v in row for b in v.values()))
    diff = defaultdict(int)

    def expand(row, matrix, factor):
        assert len(row) == len(matrix)
        parts = [[(w, int(d*b)) for w, b in v.items()] for v in row]
        for i, x in enumerate(parts):
            for j in range(i+1):
                c = matrix[i][j]*factor*(1 if j == i else 2)
                if c:
                    for u, a in x:
                        for v, b in parts[j]:
                            term, sign = inner(u, v)
                            diff[term] += c*sign*a*b

    p, q = gamma.numerator, gamma.denominator
    expand(features[0], weight, -2*q)
    expand(features[1], weight, p)
    expand(features[2], weight, p)
    expand(basis, gram, -q)
    return Q(sum(map(abs, diff.values())), q*d*d)


def literal(through, gamma, radius, weight):
    """Build each graph by literal integration and check the scaled forms."""
    from verify_returns import expand
    rng = Random(314159)
    perm, step = {}, {}
    for h in range(through+2):
        phases = list(product((1, 2), repeat=h))
        index = {x: i for i, x in enumerate(phases)}
        n = 1 << h
        flip = [i ^ (n >> 1) for i in range(n)]
        for j in (1, 2):
            perm[h,j] = [index[expand((j,), z)[1]] for z in phases]
            assert sorted(perm[h,j]) == list(range(n))
        y = [flip[i] for i in perm[h,1]]
        step[h] = {0: flip, 1: y, -1: sorted(range(n), key=y.__getitem__)}
        assert [flip[y[i]] for i in y] == perm[h,2]

    def form(v, h):
        a = [v[i]-v[j] for d in (1, 2) for i, j in enumerate(perm[h,d])]
        assert a == [x-(v+v)[j] for x, j in zip(v+v, step[h+1][1])]
        vectors = []
        n = len(v)
        for word in words(radius):
            u = a
            for e in reversed(word):
                u = [u[j] for j in step[h+1][e]]
            vectors.extend((u[:n], u[n:]))
        return sum(c*sum(a*b for a, b in zip(x, y))
                   for row, x in zip(weight, vectors) for c, y in zip(row, vectors))

    for h in range(1, through+1):
        n = 2**h
        for v in ([1]*n, [1]+[0]*(n-1), [rng.randrange(-100, 101) for _ in range(n)]):
            top = [a+b for a, b in zip(v[:n//2], v[n//2:])]*2
            u = [x+top[i]+top[j] for x, i, j in zip(top, step[h][1], step[h][-1])]
            lower = [a+b for a, b in zip(u[:n//2], u[n//2:])]  # 12 times T v
            assert sum(lower) == 6*sum(v)
            assert sum(map(abs, lower)) <= 6*sum(map(abs, v))
            assert 0 <= 2*form(lower, h-1) <= gamma*144*form(v, h)
    print(f"Literal run permutations and energy comparisons through height {through}")


def verify(path):
    data = json.loads(path.read_text())
    radius = data["radius"]
    gamma = Q(data["factor"])
    basis = decode(data["basis"])
    weight, gram = symmetric(data["form"]), symmetric(data["squares"])
    m, M, slack = (data[x] for x in ("minimum", "maximum", "slack"))
    assert 1 < gamma < 2 and 0 < m < M and slack > 0 and radius >= 0
    assert len(weight) == 2*len(list(words(radius)))
    positive(weight, shift=m)
    positive(weight, shift=-M, sign=-1)
    positive(gram, shift=slack)
    residual = error(gamma, transfer(radius), basis, weight, gram)
    assert residual < slack
    print(f"{path.name}, factor {gamma}, form size {len(weight)}, Gram size {len(gram)}, "
          f"residual {residual} < {slack}, condition number < {Q(M,m)}")
    return gamma, Q(M, m), radius, weight


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=HERE/"data"/"phase_transfer.json")
    parser.add_argument("--direct", type=int, default=7)
    args = parser.parse_args()
    factor, condition, size, form = verify(args.input)
    if args.input.resolve() == HERE/"data"/"phase_transfer.json":
        from phase_losses import graph_checks
        assert factor == Q(7,5) and size == 3
        assert len(json.loads(args.input.read_text())["squares"]) == 176
        graph_checks(factor, condition)
    literal(args.direct, factor, size, form)
