#!/usr/bin/env python3
"""Estimate (1) of phase_gap.md, separately from its exact implication.

The Rayleigh quotient of a rounded trial vector bounds the minimum from
above. Small residuals alone do not certify that the eigensolver found the
top eigenvalue. See phase_powers.cpp for rigorous finite lower bounds.
"""
import argparse
import csv
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh


def signed_actions(last):
    # Two rows for the seed. The least significant bit is the first color.
    action = np.zeros((2, 1), dtype=np.int32)
    parity = np.ones((2, 1), dtype=np.int8)
    for h in range(2, last + 1):
        states = np.arange(2 ** (h-1), dtype=np.int32)
        a = states % 2
        rest = states // 2
        first = action[a, rest]
        second = action[a, first]
        size = parity[a, rest]
        parity = np.stack((size, size ^ parity[a, first]))
        action = np.stack((2*first + 1-a, 2*second + 1-a))
        yield h, action, 1-2*parity


def run(last):
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["h", "dimension", "rayleigh_numerator", "rayleigh_denominator",
                  "estimated_gap", "residual"])
    rng = np.random.default_rng(12345)
    for h, action, signs in signed_actions(last):
        n = 2**(h-1)
        indices = np.tile(np.arange(n, dtype=np.int32), 2)
        half = csr_matrix((0.25*signs.ravel(), (indices, action.ravel())), shape=(n, n))
        op = half+half.T
        if h == 2:
            assert not op.nnz
            val, vec = 0.0, np.array([1., 0.])
        else:
            values, vs = eigsh(op, k=1, which="LA", tol=1e-7, ncv=24,
                               v0=rng.standard_normal(n))
            val, vec = values[0], vs[:, 0]
        residual = float(np.linalg.norm(op @ vec - val*vec))
        trial = np.rint(10**8*vec).astype(np.int64)
        # Norm <= 10^8 + sqrt(n), hence all sums below fit signed 64 bits.
        assert np.linalg.norm(vec) < 1.001 and n <= 2**22
        den = 4 * int(trial @ trial)
        num = sum(int(x @ x) for x in (trial-signs[a]*trial[action[a]] for a in (0, 1)))
        assert abs(num/den - (1-val)) < 1e-8
        out.writerow([h, n, num, den, f"{num/den:.12f}", f"{residual:.3g}"])
        sys.stdout.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("last", nargs="?", type=int, default=20)
    opts = parser.parse_args()
    if not 2 <= opts.last <= 23:
        parser.error("use a last height in 2..23")
    run(opts.last)
