#!/usr/bin/env python3
"""Rational estimates for finite conditioning and missing positions."""
from fractions import Fraction as F

from verify_complexity import DATA, rows
from verify_dilation import Q, GL, GU, logs


def support(err, threshold, target):
    d, D = GL-1, GU-1
    lo, hi = 2*d/(Q*(1+d)), 2*D/(Q*(1+D))
    assert 0 < lo < hi < 1
    assert d*logs(hi)[1]+logs(2-Q*lo)[1] < logs(F(55, 100))[0]
    top, loss = F(207, 100), F(98, 100)
    data = next(r for r in rows(DATA/"seed_moments.csv") if r["h"] == "31")
    inv = F(int(data["inv2_hi_x1e12"]), 10**12)
    assert inv < F(876691, 10**6)
    assert d*logs(inv/loss**2)[1] < 2*logs(F(94, 100))[0]
    # Missing mass among the very long singleton delays is at most 2^-90.
    t = target-err/threshold-top/F(2**90)
    assert 0 < t < 1
    assert (logs(top*F(55, 100)*F(94, 100))[1]+d*logs(top*threshold)[1]
            < logs(t)[0])


def main():
    row = next(r for r in rows(DATA/"slope_summary.csv") if r["h"] == "28")
    q = int(row["q"])
    assert q == 8192
    k = F(int(row["max_charge"]), q)
    first = next(r for r in rows(DATA/"seed_levels.csv") if r["h"] == "31")
    lo, hi = int(first["minimum"]), int(first["maximum"])
    loss = F(1, 3*q)+k/(3*lo)
    # Iterate the affine map rather than repeatedly charging the minimum.
    factors = [F(1)]
    up = hi/F(Q**31)
    for i in range(31, 121):
        factors.append((1-F(1, 3*q))*factors[-1]-k/(3*lo*Q**(i-31)))
        up = up*(1+F(1, 3*q))+k/(3*Q**i)
    assert factors[1] == 1-loss
    assert min(factors) > F(98, 100) and up < F(207, 100)
    assert F(2, 3)*up*(1+F(1, 3*q))+k/(3*Q**121) < F(207, 100)
    # The upper bound is also needed for seed 2 at height 121.
    assert up*(1+F(1, 3*q))+k/(3*Q**120) < F(207, 100)
    err = F(846, 10**12)
    assert F(49, 864)*(F(1, q*q)+(2*k/q+k*k)/Q**120) < err
    assert 10**6*err/2 < F(206, 10000)**2
    support(err, F(1, 4500), F(6, 10**6))
    print("Excess information < 8.46e-10 per trit at lag 120")
    print("Million-trit mean TV < 0.0206; first double resolved with conditional probability < 9e-6")


if __name__ == "__main__":
    main()
