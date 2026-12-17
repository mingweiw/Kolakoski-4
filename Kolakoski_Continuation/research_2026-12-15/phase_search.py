#!/usr/bin/env python3
"""Optional floating-point search for a witness for verify_transfer.py.

This file needs numpy, scipy, cvxpy and SCS. The proof needs only the
integer JSON and the standard-library verifier. Other solvers or versions
can give different matrices. They are usable if the exact verification
succeeds.
"""
import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import cvxpy as cp
import numpy as np
import scipy.sparse as sp

import phase_transfer as alg
from verify_transfer import verify


def circuit(radius):
    """Record Y and F isometries along the actual symbolic calculation."""
    edges = [[], []]
    saved = alg.left

    def record(x, e):
        y = saved(x, e)
        if x:
            target = edges[abs(e)]
            target.append((y, x) if e < 0 else (x, y))
            if not e:
                target.append((y, x))
        return y

    alg.left = record
    try:
        # Retain isometric relations also on the upper divergence and
        # the two translates of the odd part. They are auxiliary vectors
        # for the positive-square representation of the same inequality.
        a = alg.lift([alg.unit(0)], [alg.unit(1)])
        t = [alg.unit(2), (-1)*alg.unit(2)]
        p = alg.lift(a, t)
        alg.shift(p, -1)
        d = alg.add(a, alg.shift(a, -1), -1)
        f = [Q(1, 6)*v for v in alg.add(d, alg.flip(d))]
        alg.shift(t)
        alg.shift(t, -1)
        b = alg.add(a, alg.add(f, alg.shift(f), -1), -1)

        def group(x):
            seen = {(): x}

            def word(w):
                if w not in seen:
                    y = word(w[1:])
                    seen[w] = alg.flip(y) if w[0] == 0 else alg.shift(y, w[0])
                return seen[w]

            return [v for w in alg.words(radius) for v in word(w)]

        upper = group(p)
        features = group(b), upper[::2], upper[1::2]
    finally:
        alg.left = saved
    assert features == alg.transfer(radius)
    edges[0].append((alg.unit(1), (-1)*alg.unit(1)))
    return features, edges


def coordinates(features, edges):
    originals = [alg.unit(i) for i in range(3)]
    rows = originals+[v for row in features for v in row]
    rows += [v for moves in edges for pair in moves for v in pair]

    def order(v):
        return max([len(w) for j, w in v] or [0]), len(v)

    rows.sort(key=order)
    columns = {}
    for v in rows:
        for label in v:
            columns.setdefault(label, len(columns))

    pivot = {}

    def decompose(v):
        y, x = alg.Vector(v), {}
        while y:
            i = max(y, key=columns.get)
            if i not in pivot:
                break
            j, vector = pivot[i]
            x[j] = y[i]
            y = y-y[i]*vector
        return x, y

    for v in rows:
        _, y = decompose(v)
        if y:
            i = max(y, key=columns.get)
            pivot[i] = len(pivot), Q(1, y[i])*y
    basis = [v for _, v in sorted(pivot.values(), key=lambda pair: pair[0])]

    def matrix(row):
        out = np.zeros((len(row), len(basis)))
        for i, x in enumerate(row):
            values, rest = decompose(x)
            assert not rest
            for j, a in values.items():
                out[i,j] = float(a)
        return out

    maps = []
    for moves in edges:
        a, b = (matrix(col) for col in zip(*moves))
        # Use identical row operations on each side of an isometry.
        # The result is needed only in the approximate search.
        idx = np.argsort(np.sum(abs(a)>1e-10, axis=1)+np.sum(abs(b)>1e-10, axis=1))
        pairs = {}
        for j in idx:
            x, y = a[j].copy(), b[j].copy()
            while True:
                nz = np.flatnonzero(abs(x)>1e-9)
                if not len(nz):
                    break
                i = nz[-1]
                if i not in pairs:
                    pairs[i] = (x/x[i], y/x[i])
                    break
                p, q = pairs[i]
                y -= x[i]*q
                x -= x[i]*p
        u, v = map(np.stack, zip(*pairs.values()))
        for mat in (u, v):
            mat[abs(mat)<1e-10] = 0
        maps.append((u, v))
    return basis, [matrix(row) for row in features], maps


def optimize(features, maps, gamma, iterations, floor):
    m, n = features[0].shape
    h = cp.Variable((m, m), symmetric=True)
    t = cp.Variable()
    a, b, c = map(sp.csc_matrix, features)
    g = float(gamma)*(b.T@h@b+c.T@h@c)-2*(a.T@h@a)
    # These differences of Gram forms vanish when evaluated on
    # the list of actual vectors, since X and Y describe an isometry.
    for x, y in maps:
        u, v = map(sp.csc_matrix, (x, y))
        z = cp.Variable((u.shape[0], u.shape[0]), symmetric=True)
        g = g+u.T@z@u-v.T@z@v
    constraints = [g >> t*np.eye(n)]
    if floor:
        constraints.extend((h >> floor*np.eye(m), np.eye(m) >> h))
    else:
        constraints.extend((h >> t*np.eye(m), cp.trace(h) == m))
    prob = cp.Problem(cp.Maximize(t), constraints)
    print(f"Searching on matrices of sizes {m} and {n}", flush=True)
    prob.solve(solver="SCS", eps=1e-7, max_iters=iterations)
    if g.value is None:
        raise RuntimeError(f"search failed with status {prob.status}")
    print(prob.status, "numerical objective", prob.value)
    return (h.value+h.value.T)/2, (g.value+g.value.T)/2


def certify(path, radius, gamma, basis, weight, gram):
    scale = 10**13

    def lower(matrix):
        return [[int(round(v*scale)) for v in row[:i+1]] for i, row in enumerate(matrix)]

    def terms(v):
        return [[j, list(w), a.numerator, a.denominator] for (j, w), a in sorted(v.items())]

    val = np.linalg.eigvalsh(weight)
    slack = np.linalg.eigvalsh(gram)[0]
    if min(val[0], slack) <= 0:
        raise RuntimeError("no strict margin, try increasing --iterations or reducing --floor")
    data = dict(factor=str(gamma), radius=radius,
                minimum=math.floor(val[0]*10**6)*(scale//10**6),
                maximum=math.ceil(val[-1]*1000)*(scale//1000),
                slack=int(slack*scale*.85),
                basis=[terms(v) for v in basis],
                form=lower(weight), squares=lower(gram))
    out = json.dumps(data, separators=(",", ":"))
    # Do not replace a published certificate while experimenting.
    with path.open("x") as stream:
        stream.write(out.replace("]],[[", "]],\n[[").replace("],[-", "],\n[-")+"\n")
    verify(path)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--factor", type=Q, default=Q(7, 5))
    p.add_argument("--radius", type=int, default=3)
    p.add_argument("--iterations", type=int, default=18000)
    p.add_argument("--floor", type=float, default=0.20)
    args = p.parse_args()
    vectors, features, isometries = coordinates(*circuit(args.radius))
    h, g = optimize(features, isometries, args.factor, args.iterations, args.floor)
    certify(args.out, args.radius, args.factor, vectors, h, g)
