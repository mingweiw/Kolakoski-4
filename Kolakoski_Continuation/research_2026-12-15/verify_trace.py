#!/usr/bin/env python3
"""Check the integer walk table and certify quantiles of the odd phase spectrum."""
import argparse
import csv
from fractions import Fraction
from itertools import product
from math import comb, gcd
from pathlib import Path

from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
GRID = 10000


def by_height(path):
    result = {}
    with path.open() as f:
        for item in csv.DictReader(f):
            h, n, t, count, total = map(int, item.values())
            assert n == 2**(h-1) and (count == 1 if not t else count == 4*3**(t-1))
            assert 0 <= total <= n*count**2 and total % 2 == 0
            row = result.setdefault(h, [])
            assert t == len(row) and (t or total == n)
            row.append(total)
    assert sorted(result) == list(range(2, max(result)+1))
    return result


def literal(h, last):
    # Use all columns on both halves, with phases updated by actual runs.
    vertices = list(product((1, 2), repeat=h-1))
    n = len(vertices)
    ids = {v: i for i, v in enumerate(vertices)}
    edges = [[] for _ in vertices]
    for i, p in enumerate(vertices):
        for a in (1, 2):
            _, q = expand((a,), p+(1,))
            j, sign = ids[q[:-1]], 3-2*q[-1]
            edges[i].append((j, sign))
            edges[j].append((i, sign))
    totals = [n]+[0]*last
    for i in range(n):
        x, y = [0]*n, [0]*n
        x[i] = 1
        for t in range(1, last+1):
            z = [sum(s*x[j] for j, s in es)-(4 if t == 2 else 3)*y[k]
                 for k, es in enumerate(edges)]
            y, x = x, z
            totals[t] += sum(r*r for r in x)
    return totals


def moments(traces):
    """Half the trace of every A^(2t), A the unnormalized signed adjacency."""
    m = []
    previous, p = [], [1]
    for t, total in enumerate(traces):
        coeff = [0]*(t+1)
        for i, a in enumerate(p):
            for j, b in enumerate(p):
                assert not a*b or (i+j) % 2 == 0
                coeff[(i+j)//2] += a*b
        assert coeff[-1] == 1
        value = total//2 - sum(a*b for a, b in zip(coeff, m))
        assert value >= 0 and (not t or value <= 16*m[-1])
        m.append(value)
        new = [0]+p
        for i, a in enumerate(previous):
            new[i] -= (4 if t == 1 else 3)*a
        previous, p = p, new
    return m


def inverse_int(matrix):
    """Positive scalar multiple of inverse, or None for a singular matrix."""
    n = len(matrix)
    rows = [[Fraction(a) for a in row] + [Fraction(i == j) for j in range(n)]
            for i, row in enumerate(matrix)]
    for i in range(n):
        pivot = rows[i][i]
        if pivot == 0:
            return None
        assert pivot > 0
        rows[i] = [x/pivot for x in rows[i]]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [a-row[i]*b for a, b in zip(row, rows[i])]
    denom = 1
    for row in rows:
        for entry in row[n:]:
            denom = denom*entry.denominator//gcd(denom, entry.denominator)
    return [[int(a*denom) for a in row[n:]] for row in rows]


def kernels(m):
    result = []
    for shift in (0, 1):
        for d in range((len(m)-1-shift)//2, -1, -1):
            H = [m[i+shift:i+shift+d+1] for i in range(d+1)]
            inv = inverse_int(H)
            if inv:
                result.append((d, shift, H, inv))
    return result


def works(kernel, j, gap):
    d, shift, H, inv = kernel
    a, b = (4*(GRID-gap))**2, GRID**2
    den = b**d
    v = [a**k*b**(d-k) for k in range(d+1)]
    w = [sum(h*x for h, x in zip(row, v)) for row in inv]
    g = sum(h*x for h, x in zip(w, v))
    if g <= 0:
        return False
    # g(a/b + u) has nonnegative coefficients, so on u>=0 its
    # square is at least its square at the threshold.
    if any(sum(comb(i, k)*w[i]*v[i-k] for i in range(k, d+1)) < 0 for k in range(1, d+1)):
        return False
    norm = sum(w[i]*w[k]*H[i][k] for i in range(d+1) for k in range(d+1))
    assert norm > 0
    return norm*den**2*b**shift < j*g**2*a**shift


def certify(tests, n, j):
    if 2*j > n:
        return GRID, -1, -1
    answer = (0, -1, -1)
    for kernel in tests:
        if not works(kernel, j, answer[0]+1):
            continue
        lo, hi = answer[0]+1, GRID
        while lo+1 < hi:
            mid = (lo+hi)//2
            if works(kernel, j, mid):
                lo = mid
            else:
                hi = mid
        # Only the final comparison is needed. No monotonicity of the
        # search heuristic is assumed in certifying the result.
        assert works(kernel, j, lo)
        if lo > answer[0]:
            answer = (lo, kernel[0], kernel[1])
    return answer


def run(path, literal_through, write, out):
    rows = ["h,j,gap_1_x10000,degree_1,shift_1,gap_j_x10000,degree_j,shift_j"]
    for h, t in by_height(path).items():
        if h <= literal_through:
            assert t == literal(h, len(t)-1)
        m = moments(t)
        tests = kernels(m)
        n, j = 2**(h-1), 3**h//2**h
        assert 1 <= j <= n
        if m[1] == 0:
            x = y = (GRID, -1, -1)
        else:
            x, y = certify(tests, n, 1), certify(tests, n, j)
        assert 0 < x[0] <= y[0]
        rows.append(",".join(map(str, (h, j, *x, *y))))
        print(rows[-1])
    result = "\n".join(rows)+"\n"
    if write:
        out.write_text(result)
    else:
        assert result == out.read_text()
    print(f"certified first and rank-j gap bounds through h = {h}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--literal", type=int, default=8)
    parser.add_argument("--input", type=Path, default=DATA / "phase_trace.csv")
    parser.add_argument("--out", type=Path, default=DATA / "phase_bounds.csv")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run(args.input, args.literal, args.write, args.out)
