#!/usr/bin/env python3
"""Exact finite linear algebra tests for reciprocal.md."""
import argparse
from fractions import Fraction
from itertools import combinations, product
from math import gcd, lcm, prod
from random import Random


def rank(rows):
    """Integer elimination over the rationals, ignoring zero rows."""
    pivots = {}
    for r in rows:
        a = list(r)
        for j in range(len(a)):
            if a[j] == 0:
                continue
            if j not in pivots:
                pivots[j] = a
                break
            p = pivots[j]
            a = [p[j]*x-a[j]*y for x, y in zip(a, p)]
    return len(pivots)


def det(rows):
    if not rows:
        return 1
    return sum((-1)**j*e*det([r[:j]+r[j+1:] for r in rows[1:]])
               for j, e in enumerate(rows[0]) if e)


def recurrence(poly, init, n):
    a = list(init)
    while len(a) < n:
        a.append(-sum(x*y for x, y in zip(a[1-len(poly):], poly))/Fraction(poly[-1]))
    scale = lcm(*(x.denominator for x in a))
    return [int(x*scale) for x in a]


def volumes(extended):
    polys = [[-3, 2], [-1, -1, 1], [1, -3, 1], [-1, -1, 0, 1],
             [1, -1, -1, -1, 1], [3, -4, 0, 2]]
    if extended:
        polys += [[-2, 0, 1], [-1, 3, 2, -2], [1, -2, 1], [2, -3, 1, 4, 2]]
    tests = 0
    for poly in polys:
        p = len(poly)-1
        assert poly[0]*poly[-1] and gcd(*poly) == 1
        for m in range(2, 6 if extended else 5):
            n = m+p
            q = [[0]*i+poly+[0]*(m-i-1) for i in range(m)]
            a = recurrence(poly, [0]*(p-1)+[2], n+p-1)
            x = [a[i:i+n] for i in range(p)]
            assert rank(x) == p
            assert all(sum(i*j for i, j in zip(u, v)) == 0 for u in q for v in x)
            def gram(rows):
                return det([[sum(i*j for i, j in zip(u, v)) for u in rows] for v in rows])
            u2 = v2 = common = 0
            factors = set()
            for cols in combinations(range(n), m):
                u = det([[r[i] for i in cols] for r in q])
                v = det([[xrow[i] for i in range(n) if i not in cols] for xrow in x])
                common = gcd(common, u)
                if u:
                    factors.add(Fraction(v*(-1)**sum(cols), u))
                else:
                    assert not v
                u2 += u*u
                v2 += v*v
                tests += 1
            assert common == 1 and len(factors) == 1
            f = factors.pop()
            assert f and f.denominator == 1
            assert v2 == f*f*u2 and gram(x) == v2 and gram(q) == u2
            if p == 1:
                assert u2 >= max(map(abs, poly))**(2*m)
    return tests


def cyclic(V, U, m, n):
    D = n+1-m
    J = D-2*m
    assert J >= 1 and all(len(x) == n for x in V) and all(len(y) == D for y in U)
    d = rank(U)
    total = [0]*m
    pieces = [[0, 0] for _ in range(m)]
    all_rows = []
    new = 0
    comparisons = 0
    for k in range(m):
        X = [v[m+k:m+k+J] for v in V]
        a = rank(all_rows)
        increase = rank(all_rows+X)-a
        new += increase
        for j in range(m):
            Y = [v[j:j+D] for v in V]
            r = rank(U+Y)
            # Joint rank after quotienting the two output spaces independently.
            pair = [u+[0]*J for u in U]+[[0]*D+p for p in all_rows]
            pair += [y+x for x, y in zip(X, Y)]
            gain = rank(pair)-a-r
            assert 0 <= gain <= increase
            total[k] += gain
            pieces[(j-k) % m][int(j < k)] += gain
            comparisons += 1
        all_rows += X
    assert new == rank(all_rows)
    assert max(max(p) for p in pieces) <= d
    assert sum(total) == sum(map(sum, pieces))
    assert sum(total) <= 2*d*m
    if sum(total)*2 >= new*m:
        assert new <= 4*d
    return comparisons, sum(total)


def shifts(extended):
    g = Random(94071)
    checks = nonzero = 0
    for m in range(2, 7 if extended else 5):
        n = 5*m
        D = n+1-m
        fib = recurrence([-1, -1, 1], [1, 1], n)
        alt = [1-2*(i % 2) for i in range(n)]
        full = [[int(j == i) for j in range(n)] for i in range(n)]
        for i in range(72 if extended else 20):
            if i % 3 == 0:
                V = g.sample(full, 2*m)
                U = [v[:D] for v in g.sample(full, m)]
            elif i % 3 == 1:
                V = [fib, alt, [1]*n]+[g.choices((-1, 0, 1), k=n) for _ in range(i % 4)]
                U = [p[:D] for p in V[:i % 5]]
            else:
                V = [g.choices((-1, 0, 1), k=n) for _ in range(m+1)]
                U = [v[j:j+D] for v, j in zip(V, g.choices(range(m), k=len(V)))]
            count, contributions = cyclic(V, U, m, n)
            checks += count
            nonzero += bool(contributions)
    assert nonzero > 0
    return checks, nonzero


def rounded():
    # One rational finite model. The strict margin allows every paired window.
    base = 13
    A = [[a*3**i*2**(base-i) for i in range(base+1)] for a in range(-3, 4)]
    for m in range(1, 6):
        D = base+2-m
        for j in range(m):
            sums = {tuple(x[i+j]+y[i] for i in range(D)) for x, y in product(A, repeat=2)}
            assert len(sums) == len({x[0] for x in sums})
            for v in sums:
                assert all(2*b == 3*a for a, b in zip(v, v[1:]))
    return sum(range(1, 6))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--extended", action="store_true")
    opt = ap.parse_args()
    pairs, positive = shifts(opt.extended)
    print(f"{pairs} cyclic rank comparisons, {positive} examples with a positive gain")
    print(f"{volumes(opt.extended)} complementary minors, {rounded()} rounding windows")
