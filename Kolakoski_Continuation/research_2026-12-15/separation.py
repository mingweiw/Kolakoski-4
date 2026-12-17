#!/usr/bin/env python3
"""Longer affine windows and a sharp maximum using row sums and higher moments."""
import argparse
from fractions import Fraction as F
from math import ceil, floor, prod

import affine as af
from growth import price, roots, coefficients
from verify_complexity import DATA, rows, compare

Q = F(3, 2)
UNIT = 10**24
L, U = F(7925, 10000), F(11887, 10000)
VAR = F(25, 10**6)
TOTAL = F(234, 10**5)
GRID = 10**18


def adv(lo, hi, rates):
    lower = max(-((c-4-(3*q-1)*lo)//(2*q)) for q, c in rates)
    upper = min(((3*q+1)*hi+c-4)//(2*q) for q, c in rates)
    assert hi < upper and lo < lower <= upper
    return lower, upper


def direct(rates, stop):
    a, b, v = af.start()
    assert v+VAR < TOTAL
    for j in range(30, stop+1):
        yield j, a, b
        a, b = adv(a, b, rates)


def stack(row, rates):
    h, q = (int(row[k]) for k in ("h", "q"))
    H = 30+h
    # The anchor interval bound alone is sufficient for this comparison.
    q0, c0 = rates[0]
    beta, error = price(row)
    low, high = roots(h, beta, q)
    tile = {int(r["h"]): int(r["max_excess"]) for r in rows(DATA/"tile_bounds.csv")}
    tile[0] = 1
    for j in range(max(tile)+1, h):
        tile[j] = 2*tile[j-1]
    edges = 2*sum((h-i)*tile[i] for i in range(h))
    error = error+edges  # omit the favorable -4*beta
    _, lower, upper = list(direct(rates, H))[-1]
    a, b = Q-F(1, 2*q0), Q+F(1, 2*q0)
    charge = F(c0-4, 2*q0)
    base = 6*Q**H

    def one(z, sign):
        c = coefficients(h, z)
        A = sum(v/(b if v >= 0 else a)**k for k, v in enumerate(c))
        B = sum(v/(a if v >= 0 else b)**k for k, v in enumerate(c))
        D = charge/(a-1)*sum(abs(v) for v in c)
        assert 0 < A <= B and D > 0
        allowance = 2*D+error/(z-1)
        if sign == -1:
            bound = (A*lower-allowance)/B
            x = floor(UNIT*bound/base)
        else:
            bound = (B*upper+allowance)/A
            x = ceil(UNIT*bound/base)
        assert L*UNIT <= x <= U*UNIT
        return x, z/Q
    return H, edges, one(low, -1), one(high, 1)


def support(rates, row, lower, upper):
    # Round the absolute increment bounds outwards before squaring.
    upper_tick = int(upper*UNIT)
    lower_tick = int(lower*UNIT)
    assert upper_tick == upper*UNIT and lower_tick == lower*UNIT
    errors = [ceil(UNIT*(c-4)/(6*Q**30)) for _, c in rates]
    if row is None:
        anchor, edges = 0, 0
    else:
        anchor, edges, (x, z1), (y, z2) = stack(row, rates)
    used = 0
    last = None
    for j, a, b in direct(rates, 12000):
        scale = 6*3**j
        lo = ((a*UNIT)<<j)//scale
        hi = -(((-b*UNIT)<<j)//scale)
        if anchor and j >= anchor:
            lo = max(lo, x)
            hi = min(hi, y)
            x = x*z1.numerator//z1.denominator
            y = -((-y*z2.numerator)//z2.denominator)
        assert lo <= UNIT <= hi
        if lo < lower_tick or hi > upper_tick or used > GRID*VAR:
            break
        last = (j, lo, hi, used)
        # With A_j within these endpoints, |A_(j+1)-A_j|
        # <= (hi/UNIT + (C-4)/(6*q^j))/(3*Qtest).
        bound = min(-((-(hi+e))//(3*q)) for (q, _), e in zip(rates, errors))
        used += -((-bound*bound*GRID)//(UNIT*UNIT))
        errors = [(2*e+2)//3 for e in errors]
    assert last and j < 12000
    return *last, edges


def moment_tail(distance):
    assert distance > 0
    values = []
    for p in range(1, 11):
        k = 2*p
        moment = prod(range(1, k, 2))*VAR**p
        factor = F((k-1)**(k-1), k**k)
        values.append(2*factor*moment/distance**(k-1))
    return min(values)


def numerator(y):
    m = af.root_up((1-y)**2+TOTAL)
    d = max(af.L30-y, y-af.H30)
    if d > 0:
        m = min(m, abs(1-y)+moment_tail(d))
    return 3*y-2+m


def envelope():
    # Recheck the middle using fourth and higher moments.
    margin = F(1)
    for i in range(400, 590):
        a, b = F(i, 500), F(i+1, 500)
        c = (a+b)/2
        for y in (a, b):
            val = af.H*af.power_lower(c)*(c+min(af.G0*(y-c), af.G1*(y-c)))
            margin = min(margin, val-numerator(y))
    assert margin > 0
    t0, t1 = 2*af.D0/af.G0, 2*af.D1/af.G1
    assert 1/t0 < L and U < Q/t1 < Q/t0 < Q*L
    # In the two outer pieces the zero-tail expression t^d*(2-t)
    # is largest at the outer endpoints. Bound the tail uniformly.
    Hlower = af.D0*af.logs(t0)[0]+af.logs(2-t1)[0]
    error = max(moment_tail(af.L30-af.YMIN), moment_tail(af.YMAX-af.H30))
    assert error < F(1, 10**15)
    for t in (1/L, Q/U):
        log_high = af.D1*af.logs(t)[1]+af.logs(2-t)[1]
        assert Hlower-log_high > F(1, 10**11) and log_high > 0
        assert error < F(1, 10**11)*L**3
    print("Middle chord margin above", floor(margin*10**9)/10**9,
          "and both outer endpoint checks passed")


def run(write):
    envelope()
    rates = list(af.rates())
    assert rates and rates[0][0] == 8192
    candidates = [None]+[r for r in rows(DATA/"fixed_summary.csv") if r["mode"]=="stack_fixed"]
    output = []
    examples = []
    for row in candidates:
        h = int(row["h"]) if row else 0
        for left, right in ((af.YMIN, af.YMAX), (L, U)):
            j, lo, hi, err, edges = support(rates, row, left, right)
            k = j-1
            cut = 6*Q**k
            start = ceil(right*cut)-3
            last = floor(Q*left*cut)-3
            n = (start+last)//2
            p = (2**(k+2))*(n+3)-6*3**(k+1)
            assert p > 0 and start < n < last
            value = [h, int(left*10000), int(right*10000), j, edges, err,
                     lo, hi, len(str(n)), len(str(p))]
            print(*value)
            output.append(value)
            examples.append([h, int(left*10000), k, start, last, n, p])
    compare(DATA/"separation.csv",
            "stack_h,min_x10000,max_x10000,j,edge_loss,variance_hi_x1e18,"
            "lower_x1e24,upper_x1e24,example_digits,word_count_digits", output, write)
    compare(DATA/"separation_examples.csv",
            "stack_h,min_x10000,k,first_n,last_n,example_n,word_count", examples, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
