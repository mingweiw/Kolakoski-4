#!/usr/bin/env python3
"""Rational pressure certificates and independent smooth-word checks for odd alphabets."""
import argparse
import csv
import io
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path

OUT = Path(__file__).resolve().parent / "data" / "odd_exponents.csv"
# Lower endpoints for 10^12 times the correction d in the power 1+d.
CASES = [(1, 3, 1029190389276), (1, 5, 645136526053), (1, 7, 506841856563),
         (1, 9, 434431393034), (1, 11, 389149332069), (1, 21, 289524983012),
         (1, 101, 176300825702), (3, 5, 500066191246), (3, 7, 430874374679),
         (3, 9, 387116702555), (3, 11, 356482386810), (5, 7, 386856016745),
         (11, 23, 244653428655)]
Q = 10**32
PREC = 10**12


def floor(x):
    return x.numerator // x.denominator


def log_bounds(x):
    """Return rational bounds, reducing to 1 <= x <= 2 first."""
    if x > 2:
        k = floor(x).bit_length()-1
        a, b = log_bounds(F(2))
        c, d = log_bounds(x / (1 << k))
        return k*a+c, k*b+d
    assert 1 <= x <= 2
    z = (x-1)/(x+1)
    assert isinstance(z, F)
    p, y = z, F(0)
    for i in range(28):
        y += 2*p/(2*i+1)
        p *= z*z
    return y, y+2*p/((2*i+3)*(1-z*z))


def weights(alpha, d, K):
    """Normalized operator on X^(2i)Y^(2j), binomial series in (XY)^2."""
    table, tails = [], []
    for i in range(2*K+1):
        base = d+2*i
        term = F(2, 3)**(2*i)
        row = []
        for k in range(K+1):
            row.append(floor(Q*term))
            term *= alpha**2*(base+2*k)*(base+2*k+1)/((2*k+1)*(2*k+2))
        # term is now coefficient K+1. Bound every subsequent ratio.
        m = max(base-1, F(0))
        ratio = alpha**2*(1+m/(2*K+3))*(1+m/(2*K+4))
        assert 0 <= ratio < 1
        table.append(row)
        tails.append(1+floor(Q*term/(1-ratio)))
    return table, tails


def estimate(m, c, d, K, steps):
    """Ratio bounds use a fresh residual check. Iteration only suggests a polynomial."""
    alpha = F(9*c*c, 4*m**3)
    assert 0 < alpha <= F(1, 3) and 0 < d < 2
    table, tails = weights(alpha, d, K)
    # f[i,j] is the coefficient of X^(2i) Y^(2j).
    # Pack the powers of Y into separate 256-bit slots. Multiplication
    # by a weight is scalar, and a bound prevents inter-slot carries.
    f = {(0, 0): Q}
    slot = 1 << 256
    for epoch in range(steps+1):
        out = {}
        rem = 0
        packed = [0]*(2*K+1)
        assert sum(f.values())*max(map(max, table)) < slot
        for (i, j), value in f.items():
            assert value > 0 and j <= K and i <= 2*K
            packed[i] += value << (256*j)
            rem += value*(K+1+tails[i])
        for k, col in enumerate(zip(*table)):
            z = sum(w*row for w, row in zip(col, packed) if w and row)
            slots = z.to_bytes(32*(K+1), "little")
            for j in range(K+1):
                v = int.from_bytes(slots[32*j:32*j+32], "little")
                if v:
                    out[j+k, k] = v
        C = out[0, 0]
        assert f[0, 0] == Q
        if epoch == steps:
            residual = sum(abs(Q*out.get(key, 0)-C*f.get(key, 0))
                           for key in out.keys() | f.keys())
            error = rem+(residual+Q-1)//Q
            assert C > error
            return F(C-error, Q*Q), F(C+error, Q*Q), F(error, Q*Q)
        f = {key: v*Q//C for key, v in out.items() if v*Q >= C}
    raise AssertionError


def certify(a, b, num):
    m, c = (a+b)//2, (b-a)//2
    # Use more terms near the largest possible binomial expansion parameter.
    K, steps = {(1, 3): (32, 45), (1, 5): (108, 90),
                (1, 7): (48, 46)}.get((a, b), (28, 42))
    lo, hi = F(num, PREC), F(num+1, PREC)
    left, _, error1 = estimate(m, c, lo, K, steps)
    _, right, error2 = estimate(m, c, hi, K, steps)
    lower, upper = log_bounds(F(m))
    log2low, log2up = log_bounds(F(2))
    # The transfer before normalization is (2/m^d) times the operator.
    assert log_bounds(2*left)[0] > lo*upper, (a, b, "lower", float(error1))
    assert log_bounds(2*right)[1] < hi*lower, (a, b, "upper", float(error2))
    assert log2up < lo*lower
    e0 = floor(PREC*log2low/upper)
    if m == 1 << (m.bit_length()-1):
        e0 = PREC//(m.bit_length()-1)
    else:
        assert floor(PREC*log2up/lower) == e0
    def decimal(z):
        return f"{1+z//PREC}.{z%PREC:012d}"
    return (a, b, decimal(e0), decimal(num), decimal(num+1),
            K, steps, 1+floor(10**20*max(error1, error2)))


def roots(a, b):
    return [(1, ())]+[(sign, (digit,)*n)
                      for n, sign in ((a, 1), (b-1, -1)) for digit in (a, b)]


def expand(w, first, a, b):
    return tuple(color for i, width in enumerate((a,)+w+(a,))
                 for color in [first if i % 2 == 0 else a+b-first]*width)


def derivable(w, a, b):
    """Independent finite derivative, with both end runs cut at a."""
    while w:
        runs = [sum(1 for _ in g) for x, g in groupby(w)]
        if max(runs) > b or any(t not in (a, b) for t in runs[1:-1]):
            return False
        w = [r if 0 < i < len(runs)-1 else b for i, r in enumerate(runs)
             if 0 < i < len(runs)-1 or r > a]
    return True


def advance(state, first, a, b):
    # Use twice each of the three coordinates to handle odd lengths.
    L, H, U, prev = state
    r, p = (b-a)//2, (a-1)//2
    new_u = L+2+(1 if first == b else -1)*(L % 2)
    new_h = p*new_u+r*(H+(U if prev != first else 0))
    new_l = a*(L+2)+r*(2*H+U)
    return new_l, new_h, new_u, first


def state_of(w, a, b):
    first = w[0]
    i = 0 if first == a else 1
    h = w[i::2].count(b)
    return len(w), 2*h, 2*(w.count(b)-2*h), first


def validate(a, b, n, depth):
    # Literal derivative enumeration and the signed five-tree formula.
    data = [1+i for i in range(n+1)]
    checked = 0
    m, c = (a+b)//2, (b-a)//2
    for sign, root in roots(a, b):
        for first in (a, b):
            stack = [(expand(root, first, a, b), [len(root)], [first])]
            while stack:
                w, sizes, starts = stack.pop()
                state = state_of(w, a, b)
                checked += 1
                L, H, U, _ = state
                assert U > 0 and H >= 0 and 2*H+U <= 2*L
                if root == () and len(starts) >= 3:
                    s = 1 if starts[-2] != starts[-3] else -1
                    assert L == m*sizes[-1]+2*a+s*c*c*(sizes[-3]+2)
                if len(starts) < depth and L*b < 400000:
                    for bit in (a, b):
                        y = expand(w, bit, a, b)
                        assert state_of(y, a, b) == advance(state, bit, a, b)
                        stack.append((y, sizes+[L], starts+[bit]))
        for j in range(len(root)+2, n+1):
            data[j] += sign*(j-1-len(root))
        todo = [state_of(expand(root, first, a, b), a, b) for first in (a, b)]
        while todo:
            state = todo.pop()
            L = state[0]
            if L > n-2:
                continue
            for j in range(L+2, n+1):
                data[j] += sign*(j-1-L)
            todo.extend(advance(state, bit, a, b) for bit in (a, b))
    words = [()]
    for i in range(1, n+1):
        words = [w+(t,) for w in words for t in (a, b) if derivable(w+(t,), a, b)]
        assert len(words) == data[i], (a, b, i, len(words), data[i])
    return checked, data[-1]


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--extended", action="store_true")
    args = ap.parse_args()
    out = io.StringIO()
    w = csv.writer(out, lineterminator="\n")
    w.writerow(["a", "b", "conjectured_truncated", "exponent_lower", "exponent_upper",
                "polynomial_cutoff", "iterations", "error_units_1e-20"])
    for a, b, num in CASES:
        row = certify(a, b, num)
        w.writerow(row)
        n = 48 if args.extended else 18
        total, last = validate(a, b, n, 8 if args.extended else 4)
        print(f"{a},{b} exponent in ({row[3]}, {row[4]}), {total} nodes, p({n})={last}")
    if args.write:
        OUT.write_text(out.getvalue(), encoding="ascii")
    assert OUT.read_text(encoding="ascii") == out.getvalue()


if __name__ == "__main__":
    main()
