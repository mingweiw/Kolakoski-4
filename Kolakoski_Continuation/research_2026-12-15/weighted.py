#!/usr/bin/env python3
"""Numerical two-level losses on the canonical and empirical odd spaces.

The input is optional paired.cpp binary output for a prefix cut after
complete N-tiles. See averaging.md. These are trial values, not certificates.
"""
import argparse
import csv
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh


def layers(last):
    # Pair representatives have seed in bit 0, upper color in bit 1,
    # and lowest color (bit h) fixed to zero. For h=1 reading either
    # seed always flips this entering color.
    length = [None, np.array([1, 2], dtype=np.int64)]
    after = np.array([2, 2], dtype=np.int64)
    edges = [None]
    for h in range(1, last):
        n = 2**h
        i = np.arange(n)
        j = after | (i & 1)
        sign = 1-2*(j//n)
        j %= n
        first = length[h]
        second = length[h][j]
        length.append(np.stack((first, first+second), axis=1).ravel())
        assert length[-1].sum() == 3**(h+1)
        ends = after[j] ^ ((sign < 0)*n)
        flip = 2*(1-(i & 1))
        after = np.stack((2*after+flip, 2*ends+flip), axis=1).ravel()
        assert np.all(after < 4*n)
        edges.append((j, sign))
    return length, edges


def weights(length, edges, last, pairs):
    if pairs is None:
        return [None]+[np.ones(2**h, dtype=np.int64)*3**(last-h) for h in range(1, last+1)]
    counts = [None]*(last+1)
    counts[last] = np.fromfile(pairs, dtype=np.uint64).astype(np.int64)
    assert len(counts[last]) == 2**last and (counts[last] >= 0).all()
    sites = int(counts[last] @ length[last])
    for h in range(last-1, 0, -1):
        nxt = counts[h+1]
        j, _ = edges[h]
        assert np.array_equal(np.sort(j), np.arange(2**h))
        counts[h] = nxt[0::2]+nxt[1::2]
        counts[h][j] += nxt[1::2]
        assert counts[h] @ length[h] == sites
    return counts


def lift(h, length, edges, weights):
    # Euclidean coordinates rescale each f by sqrt(length*count).
    # A zero-count coordinate is zero throughout.
    n = 2**h
    k = np.arange(n)
    j, sign = edges[h]
    a = np.concatenate((2*k, 2*k+1, 2*k+1))
    b = np.concatenate((k, k, j))
    s = np.concatenate((np.ones(2*n), sign))
    keep = weights[h+1][a] > 0
    a, b, s = a[keep], b[keep], s[keep]
    assert (weights[h][b] > 0).all()
    factors = np.sqrt((weights[h+1][a]/weights[h][b]) * (length[h][b]/length[h+1][a]))
    return csr_matrix((s*factors, (a, b)), shape=(2*n, n))


def run(last, pairs):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["h", "dimension", "active", "estimated_gap", "residual"])
    length, edges = layers(last)
    counts = weights(length, edges, last, pairs)
    rng = np.random.default_rng(3914)
    lower = lift(1, length, edges, counts)
    for h in range(1, last-1):
        upper = lift(h+1, length, edges, counts)
        avg = upper @ lower
        op = (avg.T @ avg).tocsr()
        n = op.shape[0]
        if n <= 128:
            values, vectors = np.linalg.eigh(op.toarray())
        else:
            values, vectors = eigsh(op, k=1, which="LA", tol=1e-8, ncv=24,
                                    v0=rng.standard_normal(n))
        val, vec = values[-1], vectors[:, -1]
        residual = float(np.linalg.norm(op @ vec-val*vec))
        assert -1e-10 <= val <= 1+1e-10 and residual < 1e-6
        out.writerow([h, n, np.count_nonzero(counts[h]), f"{1-val:.12f}", f"{residual:.3g}"])
        sys.stdout.flush()
        lower = upper


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("last", type=int, help="top height, two above the last tested height")
    parser.add_argument("--pairs", type=Path)
    args = parser.parse_args()
    if not 3 <= args.last <= 20:
        parser.error("top height must lie in 3..20")
    run(args.last, args.pairs)
