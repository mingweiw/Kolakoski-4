#!/usr/bin/env python3
"""Rational bounds for oscillation.md. The spectral extension is conditional."""
import gzip
from fractions import Fraction as F

from verify_complexity import DATA, rows
from verify_decay import exp_up
from verify_dilation import GL, GU, LQ, UQ, L2, U2, logs

Q = F(3, 2)
DLO, DHI = GL-1, GU-1
MEAN = F(497801, 10**7)
INITIAL = F(10056, 10000)
LOW = F(86, 100)
S = F(26, 100)
V = F(33, 10000)
RATE = F(1, 15000)


def histogram():
    """Use only the extrema and first four moments of generation 30."""
    r = next(r for r in rows(DATA/"strong_levels.csv") if r["j"] == "30")
    a = int(r["minimum"])+4
    b = int(r["maximum"])+4
    base = 6*3**30
    sums = [0]*5
    n = 0
    with gzip.open(DATA/"strong_hist.csv.gz", "rt") as stream:
        for row in stream:
            if not row.startswith("30,"):
                continue
            _, height, count = map(int, row.split(","))
            assert a <= height+4 <= b and count > 0
            n += 1
            u = (height+4)*2**30-base
            p = count
            for j in range(5):
                sums[j] += p
                p *= u
    assert n == int(r["distinct_lengths"]) and a == 1001874
    v = [F(x, 2**31 * base**j) for j, x in enumerate(sums)]
    assert v[:2] == [1, 0] and v[3] < 0
    d = F(171, 100)
    assert 1 < DLO < DHI < d
    assert a/(6*Q**30) >= F(87, 100)
    c2 = d*(d+1)/2
    c3 = c2*(d+2)/3
    c4 = c3*(d+3)/4 / F(87, 100)**6
    assert 1+c2*v[2]-c3*v[3]+c4*v[4] < INITIAL
    assert c2/9/(1-V/3)**4 < S
    return a


def profile():
    """Mean and values near the maximum of the unperturbed profile."""
    assert F(1, 20) > MEAN
    l3, u3 = logs(3)
    assert -DLO*logs(6)[0] + logs(2*UQ/(L2*l3))[1] < logs(MEAN)[0]
    assert -DHI*logs(6)[1] + logs(2*LQ/(U2*u3))[0] > logs(F(4978, 10**5))[1]
    def peak(z, target):
        assert logs(2*(2-Q/z))[0]-DHI*logs(6*z)[1] > logs(target)[1]
    for z in [F(1187, 1000), F(1188, 1000)]:
        peak(z, F(51352, 10**6))
    peak(F(11887, 10000), F(513523, 10**7))
    assert F(1, 12)/Q**30 < F(1, 2000)
    assert F(513523, 10**7)/MEAN > F(10315, 10000)


def early():
    a = histogram()
    y = next(r for r in rows(DATA/"slope_summary.csv") if r["h"] == "28")
    assert int(y["q"]) == 8192 and int(y["interval_error_xq"]) <= 3071*8192
    growth = Q-F(1, 16384)
    assert (a-3071/(2*(growth-1)))/(6*Q**30) > LOW
    assert F(1, 8192)+F(3071, a) < V
    assert F(1, 8192)+3071/(6*LOW*growth**64) < F(1, 8191)


def finite(period, last, digits, cost, target):
    assert period*LQ > digits*logs(10)[1]
    # Truncate beyond last. The bound is increasing in the omitted index.
    assert logs(LOW)[0]+(last-period-2)*LQ+last*logs(1-F(1, 3*8192))[0] > 0
    assert MEAN*INITIAL*exp_up(S*cost) < target
    print(f"Every peak interval m=30..{period} contains a ratio < {target}"
          f" (last peak above ten to the power {digits})")


def conditional():
    # Exponential bound on squared averages of literal tiles is an input.
    assert 1/(3-2*exp_up(2*RATE))/8000**2+exp_up(400*RATE)/Q**101 < F(1, 7900**2)
    a = 2*RATE-F(271, 100)/24572
    assert a > F(23, 10**6)
    assert -logs(1-F(1, 3*8192))[0] < F(1, 24572)
    first = INITIAL*exp_up(S*(34*V**2+F(136, 8191**2)))
    tail = S/LOW**3/7900**2*(1+1/a)
    assert first+tail < F(1006, 1000)
    assert MEAN*F(1006, 1000) < F(5008, 10**5)
    print("Under the gap hypothesis the negative moment is < 1.006")


def main():
    profile()
    early()
    finite(5700000, 5701000, 1000000, 34*V**2+F(5701000, 8191**2),
           F(512, 10000))
    conditional()


if __name__ == "__main__":
    main()
