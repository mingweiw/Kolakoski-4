#!/usr/bin/env python3
"""Check the finite constants and some local identities for spectral_decay.md.

The hypothesis at unbounded heights is not tested by this script.
"""
import argparse
from fractions import Fraction as F
from itertools import product
from math import ceil

from verify_complexity import DATA, log_bounds, rows
from verify_returns import expand

Q = F(3, 2)


def exp_up(x):
    """Sum through degree 12, then dominate the rest by a geometric series."""
    assert 0 <= x < 1
    term = total = F(1)
    for i in range(1, 13):
        term *= x/i
        total += term
    return total + term*x/13/(1-x/14)


def constants():
    m, rate, K, J, B, c, g = 100, F(1, 15000), 100000, 10000, F(1, 8000), F(49, 100), F(1, 20)
    p = next(r for r in rows(DATA/"slope_summary.csv") if r["h"] == "28")
    assert (int(p["q"]), int(p["max_charge"])) == (8192, 10356958)
    eps, cost = F(1, 8192), F(10356958, 8192)
    low = int(next(r["minimum_seed2"] for r in rows(DATA/"phase_certificate.csv")
                   if r["m"] == "30"))
    for _ in range(30, m):
        low = ceil((Q-eps/2)*low-cost/2)
    assert low >= c*Q**m
    assert (Q-eps/2)*low-cost/2 >= low
    A = eps**2+(2*eps*cost+cost**2)/Q**m
    start = B/exp_up((2*m+4)*rate)/(1+F(2*m+4, K))**2
    assert A < start**2 and eps+cost/low < start
    # The constants in the unsquared energy estimate.
    assert 4*6*F(486, 50) < (38-12-F(486, 50))**2
    assert 4*6*F(486, 10) < (95-12-F(486, 10))**2
    D2, C2, u = 19/c, F(95, 32)/c, 2/c-1
    assert D2 > g*(1+u)
    mu = rate+F(2, K)
    S = 2*B*exp_up(rate*J)*(1+F(J, K))**2*(3+F(2*K, J))
    assert B*exp_up(rate*J)*(1+F(K, J)) < S
    left = g*(1-u*(exp_up(2*m*mu)-1))
    x, y = D2*10*mu, C2*S**2
    assert left > x+y and (left-x-y)**2 > 4*x*y
    assert S < F(13552, 10**6) and left > F(472, 10000)
    # Physical moments and transfer to raw starting positions.
    assert 3*log_bounds(1/(1-eps/3))[1] < 2*rate
    assert 3*log_bounds(1+eps/3)[1] < 2*rate
    log2, log3, logq = log_bounds(F(2))[1], log_bounds(F(3))[1], log_bounds(Q)[0]
    assert F(1, 64000)+(log2+rate)/18000+log3/100000 < rate
    assert 2*log3/100000 < logq/18000
    print("All finite constants for g=1/20 and rate=1/15000 verified in rationals")
    print(f"m={m}, seed-2 minimum >= {low}, S <= {float(S):.9f} (display only)")


def literal(n):
    # Fair seeds and both directed phase edges. Check the remote Jensen
    # inequality (4) before taking any averages over top histories.
    levels = []
    A = []
    for h in range(n+1):
        values = {}
        a = F(0)
        for seed in (1, 2):
            for phases in product((1, 2), repeat=h):
                word, out = expand((seed,), phases)
                l = len(word)
                d = word.count(2)-word.count(1)
                values[seed, phases] = l, d, out
                a += F(d*d, l)
        A.append(a/(2*3**h))
        levels.append(values)
    assert all(a >= b for a, b in zip(A, A[1:]))
    checks = 0
    for h in range(1, n+1):
        for j in range(1, h+1):
            for top in product((1, 2), repeat=j-1):
                w, _ = expand((2,), top+(1,))
                loss = F(0)
                for rest in product((1, 2), repeat=h-j+1):
                    l, d, _ = levels[h][2, top+rest]
                    loss += F(d*d, l)
                assert loss <= 2*3**(h-j)*len(w)*A[h-j]
                checks += 1
    for m in (1, 2, 4):
        if m >= n:
            continue
        for edge in ((2,), (2, 1)):
            for h in range(m, n):
                for phi in product((1, 2), repeat=h-1):
                    def signed(bits):
                        k = len(bits)
                        psi = expand(edge, bits)[1]
                        r, t = (F(levels[k][2, p][0], levels[m][2, p[:m]][0])/Q**(k-m)
                                for p in (bits, psi))
                        return r+t, r-t
                    s, w = signed(phi+(1,))
                    children = [signed(phi+(b, 1)) for b in (1, 2)]
                    assert sum(v for v, _ in children) == 2*s
                    assert sum(z for _, z in children) == 2*w
                    lhs = sum(v*(z/v-w/s)**2 for v, z in children)
                    assert lhs == sum(z*z/v for v, z in children)-2*w*w/s
                    checks += 1
    print(f"Literal remote and two-endpoint identities checked in {checks} cases through h={n}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--direct", type=int, default=8, choices=range(2, 15))
    args = p.parse_args()
    constants()
    literal(args.direct)
