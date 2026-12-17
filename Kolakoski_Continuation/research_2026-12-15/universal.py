#!/usr/bin/env python3
"""A global polynomial upper bound with an explicit leading constant."""
import argparse
import csv
import gzip
from fractions import Fraction as F
from math import ceil

from affine import ACC, D0, D1, rates, start
from verify_complexity import DATA, SCALE, compare, rows
from verify_dilation import L2, LQ, UQ, logs


def initial(order=12):
    center = 6*3**30
    sums = [0]*(order+1)
    r = F(13, 100)
    with gzip.open(DATA/"strong_hist.csv.gz", "rt") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["j", "length", "words"]
        for h, m, count in reader:
            if h != "30":
                continue
            x = center-((int(m)+4) << 30)
            assert 100*abs(x) <= 13*center
            a = int(count)
            for i in range(order+1):
                sums[i] += a
                a *= x
    assert sums[:2] == [2**31, 0]
    upper = F(0)
    c0 = c1 = F(1)
    for i, x in enumerate(sums):
        u = F(x, center**i*2**31)
        upper += max(c0*u, c1*u)
        c0 = c0*(D0+i)/(i+1)
        c1 = c1*(D1+i)/(i+1)
    upper += r**(order+1)*((order+2)-(order+1)*r)/(1-r)**2
    s = F(4674569822628629, 10**17)
    assert -(L2/UQ)*logs(6)[0] < logs(s)[0]
    return F(ceil(s*upper*ACC), ACC)


def error(u, r):
    y = r*r
    return u*(u+1)*y/2+y*y*(5-3*y)/(1-y)**2


def bound(active, initial_sum, exponent):
    q, cost = max(active)
    u = F(exponent, SCALE)
    r = F(1, 3*q)
    assert D1 <= u <= 2
    e0 = error(u, r)
    # Use the upper end of the enclosure for log 2.
    assert u*LQ-logs(2)[1] >= e0
    t = 2*u/(1+u)
    h = F(109854661, 10**8)
    assert 1 < t < 2 and u*logs(t)[1]+logs(2-t)[1] < logs(h)[0]
    a, _, _ = start()
    loss = 0
    for j in range(30, 80):
        z = min(F(a+c-4, 3*k*a) for k, c in active)
        assert r <= z < F(1, 10)
        loss += ceil(ACC*(error(u, z)-e0))
        a = max(-((c-4-(3*k-1)*a)//(2*k)) for k, c in active)
    eta = F(cost-4, 3*q*a)
    assert 0 <= eta and r+eta <= F(1, 10)
    loss += ceil(4*eta*ACC)
    assert 0 <= loss < ACC
    factor = F(ACC, ACC-loss)
    result = initial_sum*factor*h
    upper = ceil(result*SCALE)
    assert F(upper, SCALE) <= F(51635, 10**6)
    print(f"Q={q}, rounded log loss {loss}/10^18, "
          f"coefficient <= {upper}/10^15 at exponent {exponent+SCALE}/10^15")
    return [q, int(initial_sum*ACC), loss, upper, exponent+SCALE]


def run(write):
    initial_sum = initial()
    print(f"Generation 30, inverse-power sum <= {int(initial_sum*ACC)}/10^18")
    lookup = {int(r["q"]):int(r["d_upper_x1e15"]) for r in rows(DATA/"complexity_bounds.csv")}
    active = []
    results = []
    for rate in rates():
        active.append(rate)
        results.append(bound(active, initial_sum, lookup[max(active)[0]]))
    compare(DATA/"universal.csv",
            "q,initial_sum_upper_x1e18,loss_upper_x1e18,coefficient_upper_x1e15,exponent_x1e15",
            results, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
