#!/usr/bin/env python3
"""Prove sharp lower constants for full smooth complexity above given lengths."""
import argparse
import csv
import gzip
from array import array
from collections import Counter
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache

from verify_complexity import DATA, compare, exact_cap, extend, log_bounds, rows

Q = F(3, 2)
LQ, UQ = log_bounds(Q, 48)
L2, U2 = log_bounds(F(2), 48)
GL, GU = 1+L2/UQ, 1+U2/LQ
SCALE = 10**17
GRID = 10**15
GLO = int(GL*GRID)
GHI = GLO+1
assert F(GLO, GRID) < GL <= GU < F(GHI, GRID)


@lru_cache(None)
def logs(x):
    assert x > 0
    x = F(x)
    k = x.numerator.bit_length()-x.denominator.bit_length()
    if x < F(2)**k:
        k -= 1
    y = x/F(2)**k
    assert 1 <= y < 2
    l, u = log_bounds(y, 38) if y != 1 else (F(0), F(0))
    return l+min(k*L2, k*U2), u+max(k*L2, k*U2)


def objective(n, p):
    a, b = logs(p)
    c, d = logs(n+3)
    return a-GU*d, b-GL*c


def find_min(candidates):
    values = {n: objective(n, p) for n, p in candidates.items()}
    # Rigorous rank, with the exact tie for a step of 3/2 allowed.
    n = min(values, key=lambda q: (values[q][1], q))
    p = candidates[n]
    assert n.denominator == 1 and p.denominator == 1
    low, high = values[n]
    for x, (a, b) in values.items():
        if high < a or x == n:
            continue
        r = F(x+3, n+3)
        assert (r in (Q, 1/Q) and candidates[x] == p*(3 if r == Q else F(1, 3)))
        if x < n:
            n = x
            p = candidates[n]
            low, high = values[n]
    assert n.denominator == p.denominator == 1
    n, p = int(n), int(p)
    # Decimal values only suggest a candidate. Both inequalities are exact.
    with localcontext() as ctx:
        ctx.prec = 44
        gamma = D(3).ln()/(D(3)/2).ln()
        tick = int(SCALE*D(p)/(D(n+3)**gamma))
    assert logs(F(tick, SCALE))[1] < low and high < logs(F(tick+1, SCALE))[0]
    return n, p, tick


def literal_defects(p, maximum):
    # (2J) is the sum of tents with height |Delta(w)| over all strong w.
    words = [bytes((1, 2)), bytes((2, 1))]
    rhs = Counter()
    while words:
        new = []
        for w in words:
            size = len(w)
            if size > 2*maximum:
                continue
            d = abs(2*w.count(2)-size)
            for n in range(max(1, size+1-d//3), min(maximum, size+1+d//3)+1):
                rhs[n] += max(0, d-3*abs(n-size-1))
            new.extend(extend(w, c, True) for c in (1, 2))
        words = new
    for n in range(1, maximum+1):
        t = 3*(n+1)
        assert p[t//2]+p[(t+1)//2]-6*p[n] == rhs[n], n


def run(data, write):
    last = list(rows(data/"strong_levels.csv"))[-1]
    cap = exact_cap(data, int(last["minimum"]))
    starts = [10**k for k in range(len(str(cap)))]
    assert starts[-1] <= cap
    limit = max(cap, (3*(starts[-1]+1)+1)//2)
    # Past cap this is a lower bound obtained by omitting positive terms.
    hist = array("Q", [0])*(limit+1)
    hist[0] = 1
    with gzip.open(data/"strong_hist.csv.gz", "rt") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["j", "length", "words"]
        for _, n, count in reader:
            i = int(n)
            if i <= limit:
                hist[i] += int(count)
    p = array("Q", [1, 2])
    for i in range(limit):
        p.append(2*p[-1]-p[-2]+hist[i])
    end = (2*cap)//3-1
    positive = 0
    for n in range(1, end+1):
        t = 3*(n+1)
        v = p[t//2]+p[(t+1)//2]-6*p[n]
        assert v >= 0
        positive += int(v > 0)
    literal_defects(p, min(end, 300))
    print(f"Checked {end} dilation inequalities, {positive} strict, "
          f"literal tents through {min(end, 300)}")
    summary = []
    for a in starts:
        t = 3*(a+1)
        candidates = {F(a): F(p[a]), F(t, 2): F(p[t//2]+p[(t+1)//2], 2)}
        for n in range(a+1, (t+1)//2):
            # The derivative changes from nonpositive to nonnegative only here.
            factor = (n+3)*GRID
            if ((p[n]-p[n-1])*factor <= GHI*p[n] and
                    (p[n+1]-p[n])*factor >= GLO*p[n]):
                candidates[F(n)] = F(p[n])
        n, val, tick = find_min(candidates)
        assert a <= n <= cap and p[n] == val
        summary.append([a, len(candidates), n, val, tick, tick+1])
        print(f"n >= {a}: sharp minimum at {n}, P(n)={val}, "
              f"constant in ({tick},{tick+1})/{SCALE}")
    header = "from_n,candidates,min_at,smooth_at_min,constant_lo_x1e17,constant_hi_x1e17"
    compare(data/"dilation.csv", header, summary, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without python -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=type(DATA), default=DATA)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    run(args.data, args.write)
