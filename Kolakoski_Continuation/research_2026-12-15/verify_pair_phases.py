#!/usr/bin/env python3
"""Verify joint parity residues using all 402 rows of the subgroup relaxation."""
import csv
from collections import Counter
from fractions import Fraction as F
from math import gcd
from itertools import product

from verify_potentials import DATA, N, all_rows, even, labels


def scores(label):
    """Use only the image modulo 16. Residue vectors are modulo 8."""
    _, a, b, f, _ = label
    image = {((x+y)//2 % 8, (x-y)//2 % 8) for x, y in even(label)}
    g = gcd(a+b, a-b, f)
    d1, d2 = g//2, a*f//g
    assert d2 % d1 == 0 and d2 & (d2-1) == 0
    index = min(8, d1)*min(8, d2)
    assert index*len(image) == 64
    checks = []
    for t in (2, 4, 8):
        dual = [(i, j) for i, j in product(range(t), repeat=2)
                if all((i*r+j*s) % t == 0 for r, s in image)]
        assert len(dual) == min(t, d1)*min(t, d2)
        primitive = any(i % 2 or j % 2 for i, j in dual)
        assert primitive == (d2 >= t)
        checks.append(int(primitive))
    assert checks[0] == 1
    return dict(primitive4=checks[1], primitive8=checks[2],
                bits=index.bit_length()-1, count=index, variation=1-F(1, index))


# (scale, target, max difference) for 2w(parent)-w(left)-w(right)
# + scale*(score(left)+score(right)) >= 2*target.
CERT = dict(primitive4=(24, 20, 50), primitive8=(48, 24, 148),
            bits=(12, 32, 32), count=(12, 88, 124), variation=(768, 632, 344))


def main():
    assert N == 16
    nodes = sorted(labels())
    rows = list(all_rows(nodes))
    assert len(nodes) == 53 and len(rows) == 402
    vals = {x: scores(x) for x in nodes}
    w = {}
    with (DATA/"pair_potentials.csv").open() as file:
        for r in csv.DictReader(file):
            k = (r["kind"], *(int(r[i]) for i in "abfc"))
            assert k not in w
            w[k] = {key: int(r[key]) for key in CERT}
    assert sorted(w) == nodes
    p = ("P", 1, 3, 8, 0)
    u = ("U", 4, 0, 8, 0)
    v = ("V", 2, 0, 8, 1)
    d = ("D", 2, 0, 8, 0)
    e = ("D", 2, 2, 4, 0)
    # A matching stationary flow for the relaxation with equal branch weights.
    witness = [(p, u, v)]*2+[(u, e, e), (v, p, p), (d, p, p), (e, d, d)]
    assert set(witness) <= set(rows)
    assert Counter(x for p, a, b in witness for x in (a, b)) == Counter(
        p for p, _, _ in witness for _ in (0, 1))
    assert all(any(y % 16 for x, y in even(p)) for p, _, _ in witness)
    assert all(a*f//gcd(a+b, a-b, f) < 16 for (_, a, b, f, _), _, _ in witness)
    eps = F(1, 720)
    for key, (scale, target, width) in CERT.items():
        margins = []
        for p, x, y in rows:
            lhs = 2*w[p][key]-w[x][key]-w[y][key]+scale*(vals[x][key]+vals[y][key])
            delta = abs(w[x][key]-w[y][key])
            assert lhs >= 2*target and delta <= width, (p, x, y, key)
            margins.append((lhs, delta))
        assert sum(vals[p][key] for p, x, y in witness)*scale == len(witness)*target
        bound = (target-eps*width/2)/scale
        assert min((m-eps*d)/(2*scale) for m, d in margins) >= bound
        print(f"{key}: lower bound {bound} at Q=240, fair optimum {F(target,scale)}")
    print(f"Checked {len(rows)} rows, {len(CERT)} potentials and a matching fair flow")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
