#!/usr/bin/env python3
"""Cross-check logarithmic increments under uniform trits in bits and nats."""
from argparse import ArgumentParser
from collections import Counter
import csv
from decimal import Decimal, localcontext
from fractions import Fraction
from math import gcd
from pathlib import Path
from verify_walk_law import E, M, dot, row

HERE = Path(__file__).resolve().parent
UNIT = 1 << 48
ERROR = 8192
SCALE = 1 << 32
BITS = 1 << 40
WEIGHTS = (9, 12, 24, 21, 22, 29)


def records(path):
    with path.open() as f:
        return [tuple(map(int, a.values())) for a in csv.DictReader(f)]


def literal(last):
    # Enumerate words without stopping at resets or merging columns.
    hist = [Counter() for _ in range(last+1)]
    classes = [set() for _ in hist]

    def extend(j, v):
        d = gcd(*v)
        classes[j].add(tuple(z//d for z in v))
        for A in M:
            w = tuple(dot(a, v) for a in A)
            hist[j][w[0]] += 1
            hist[j][v[0]] -= 1
            if j < last:
                extend(j+1, w)
    extend(0, E)
    for j, h in enumerate(hist):
        assert sum(h.values()) == 0
        yield len(classes[j]), sum(Decimal(z).ln()*w for z, w in h.items())/3**(j+1)


def signs(last):
    live, tail = [0]*(last+1), [0]*(last+1)

    def extend(j, r, s):
        minors = [r[0]*y-s[0]*x for x, y in zip(r, s, strict=True)]
        assert min(minors) == 0
        den = 9*r[0]*s[0]
        tail[j] += -(-SCALE*dot(minors, WEIGHTS)//den)
        live[j] += int(any(minors))
        if j < last and any(minors):
            for A in M:
                extend(j+1, row(r, A), row(s, A))
    for A in M:
        extend(0, E, row(E, A))
    return list(zip(live, tail))


def check(logs, bits, last):
    assert len(logs) == len(bits) and len(bits) > last
    assert WEIGHTS[1:] == (12, 24, 21, 22, 29)
    z = (0, 27, 0, 0, 0)
    A = ((1, 1, 0, 0, 0), (0, 1, 1, 0, 0), (1, 0, 0, 1, 1),
         (0, 1, 2, 0, 0), (1, 1, 0, 1, 1))
    assert tuple(dot(r, WEIGHTS[1:])+u for r, u in zip(A, z)) == tuple(3*i for i in WEIGHTS[1:])
    test = list(literal(last))
    minors = signs(min(last, 8))
    lo, hi = 0, 2*UNIT
    prev = -1
    ln2 = Decimal(2).ln()
    for j, (s, t) in enumerate(zip(logs, bits, strict=True)):
        k, c, live, fixed, score, tail, lower, upper = s
        n, count, classes, l, u = t
        assert j == k == n and c == live+fixed == 3*count == 3**(j+1)
        assert 0 <= live <= 2*count and fixed >= count
        assert (1 <= classes <= count) if j <= 14 else classes == 0
        assert score >= 0 and tail >= 0 and 0 <= l <= u <= BITS
        lo = max(lo, score//c-ERROR)
        hi = min(hi, -(-(score+tail*(UNIT//SCALE))//c)+ERROR)
        assert (lo, hi) == (lower, upper) and lo <= hi
        # The guarded series and binary squaring must enclose a common
        # mean at each length, before taking the monotone envelopes.
        a = Decimal(score)/c/UNIT
        assert a-Decimal(ERROR)/UNIT <= ln2*u/BITS
        assert a+Decimal(ERROR)/UNIT >= ln2*l/BITS
        assert l >= prev
        prev = u
        if j < len(minors):
            assert (live, tail) == minors[j]
        if j <= last:
            k0, exact = test[j]
            assert classes == k0
            assert ln2*l/BITS <= exact <= ln2*u/BITS
            assert abs(a-exact) <= Decimal(ERROR)/UNIT
    if n >= 21:
        # Explicit integer comparisons for the two factors in the paper.
        assert Fraction(bits[21][3], BITS) > Fraction(35797, 100000)
        assert 2**31593*9**100000*10000**100000 > (16*7002)**100000
        assert 2**40001*75785**100000 < 100000**100000
    print("verified", len(bits), "two-sided intervals, unmerged columns through", last,
          "row minors through", len(minors)-1)
    print("last increment in nats", ln2*l/BITS, ln2*u/BITS)
    print("limiting rate in nats", Decimal(lo)/UNIT, Decimal(hi)/UNIT)


def major_check(caps, lower_bits, last):
    """Evaluate the tangent bound exactly on small matrices."""
    from verify_walk_law import P
    from functools import lru_cache
    ln2 = Decimal(2).ln()
    cap = 2*BITS-int(Decimal(3).ln()*BITS/ln2)
    best = cap
    for n, record in enumerate(caps):
        j, size, live, settled, gain, upper, saved = record
        assert j == n and size == 3**n == live+settled
        assert 0 <= live <= size and gain >= 0
        assert upper == cap-gain//(3*size)
        best = min(best, upper)
        assert lower_bits <= best == saved

    @lru_cache(None)
    def log(x):
        return Decimal(x).ln()/ln2

    def mul(A, v):
        return tuple(dot(a, v) for a in A)

    count = [0]*(last+1)
    bound = [Decimal(0)]*(last+1)

    def extend(n, xyz):
        h, k = 0, 1
        x, y, z = xyz
        a, b, c = x[0], y[0], z[0]
        fixed = True
        for u, v, w in zip(x, y, z):
            fixed &= u*b == v*a and u*c == w*a
            # Maximize the sum of the three coordinate ratios
            # divided by the row sum, using exact rational comparison.
            if u+v+w:
                r = u*b*c+v*a*c+w*a*b
                d = u+v+w
                if h*d < r*k:
                    h, k = r, d
        count[n] += int(not fixed)
        bound[n] += max(Decimal(0), 2*log(a*b*c)+3*log(k)-3*log(h))
        if n < last:
            for A in M:
                extend(n+1, tuple(mul(A, v) for v in xyz))
    extend(0, tuple(mul(A, P) for A in M))
    for n in range(last+1):
        _, size, live, _, gain, _, _ = caps[n]
        assert count[n] == live
        assert -Decimal("1e-30") <= bound[n]-Decimal(gain)/BITS <= Decimal(size)/10000
    print("checked", len(caps), "upper bounds, unmerged matrices through", last)
    print("upper bound in nats", ln2*best/BITS)
    if len(caps) >= 19:
        assert ln2*best/BITS < Decimal(".249")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--logs", type=Path, default=HERE/"data"/"walk_typical.csv")
    p.add_argument("--bits", type=Path, default=HERE/"data"/"walk_columns.csv")
    p.add_argument("--majorant", type=Path, default=HERE/"data"/"walk_majorant.csv")
    p.add_argument("--extended", action="store_true")
    a = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    logs, bits = records(a.logs), records(a.bits)
    if a.logs == HERE/"data"/"walk_typical.csv":
        assert len(logs) == 22
    with localcontext() as c:
        c.prec = 45
        check(logs, bits, min(len(logs)-1, 10 if a.extended else 6))
        caps = records(a.majorant)
        if a.majorant == HERE/"data"/"walk_majorant.csv":
            assert len(caps) == 19
        major_check(caps, bits[-1][3], min(len(caps)-1, 8 if a.extended else 5))


if __name__ == "__main__":
    main()
