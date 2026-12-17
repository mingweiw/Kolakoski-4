#!/usr/bin/env python3
"""Check the weighted phase collision identity, including both endpoints."""
import argparse
from collections import Counter
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare
from verify_coverage import integers, word_and_integral

HEADER = ("N,height,n,total,end_phase,initial_count,exit_count,"
          "raw_square,weighted_square,child_square,loss,minimum,maximum,missed,"
          "joint_square,sites,full_square,full_l1,trit_square,trit_l1,child_site_square")
PROFILE = ("N,height,deficit,raw_chi_x1e15,weighted_chi_x1e15,"
           "child_chi_x1e15,loss_x1e15,weighted_scaled_x1e12,child_scaled_x1e12")
LIFT = ("N,height,sites,reference_sites,absolute_clock_error_x1e15,joint_chi_x1e15,"
        "full_l1_x1e15,trit_l1_x1e15,full_chi_x1e15,trit_chi_x1e15,child_site_chi_x1e15")


def direct(height):
    N = height+4
    n = 1 << N
    # Independently generate the raw word through the outermost cut.
    # If this guess is insufficient, increase the prefix and try again.
    end = 20*3**height+100
    while True:
        w, s = word_and_integral(end)
        p = n
        for _ in range(height):
            if p >= len(s):
                break
            p = s[p]
        else:
            break
        end *= 2
    mass = s[n]
    phase = [0]*(mass+1)
    current = list(range(mass+1))
    rows = []
    for h in range(1, height+1):
        count = 1 << h
        child = [2*phase[i]+w[i]-1 for i in range(mass)]
        b = Counter(child)
        child_square = sum((current[i+1]-current[i])*b[key] for i, key in enumerate(child))
        sites = current[mass]
        stops = [s[p] for p in current[:n+1]]
        assert stops[-1] == sites
        upto = n+1 if h == height else mass+1
        for i in range(upto):
            phase[i] |= (1-current[i] % 2) << (h-1)
            if h < height:
                current[i] = s[current[i]]
        raw = Counter(phase[:n])
        a = [0]*count
        for i in range(n):
            a[phase[i]] += w[i]
        assert sum(a) == sum(b.values()) == mass
        keys = [2*phase[i]+w[i]-1 for i in range(n)]
        full = Counter(keys)
        paired = Counter(x % count for x in keys)
        sq = tr = 0
        size = 3**h*(n//count)
        excess, excess_p = Counter(), Counter()
        for i, key in enumerate(keys):
            length = stops[i+1]-stops[i]
            entry = key % count
            sq += length*full[key]
            tr += length*paired[entry]
            excess[key] = length*max(0, full[key]-n//(2*count))
            excess_p[entry] = length*max(0, paired[entry]-n//count)
        rows.append((N, h, n, mass, phase[n], raw[count-1], raw[phase[n]],
                     sum(v*v for v in raw.values()), sum(v*v for v in a),
                     sum(v*v for v in b.values()), sum((v-b[i])**2 for i, v in enumerate(a)),
                     min(a), max(a), a.count(0), sum(v*v for v in full.values()),
                     sites, sq, 2*sum(excess.values())+size-sites,
                     tr, 2*sum(excess_p.values())+size-sites, child_square))
    return rows[::-1]


def source(raw, last):
    for h in range(1, last+1):
        yield from integers(raw/f"{h}.csv", HEADER)


def run(args):
    path = args.data/"dyadic.csv"
    if args.raw:
        assert args.write
        compare(path, HEADER, list(source(args.raw, args.height)), True)
    result, lifted = [], []
    end = 0
    for power, group in groupby(integers(path, HEADER), lambda r: r[0]):
        items = list(group)
        end += 1
        assert power == end+4 and [v[1] for v in items] == list(range(end, 0, -1))
        if end <= args.direct:
            assert items == direct(end)
        last = None
        for row in items:
            (N, h, n, m, final, a, b, r, w, c, loss, smallest, largest, missed,
             joint, sites, sq, absolute, trit, folded, child) = row
            k = 1 << h
            D = 2*3**h
            e = n//(2*k)
            expected = D*e
            assert joint*2*k >= n*n and joint <= r <= 2*joint
            assert 3*sq >= child and sq <= trit <= 2*sq
            assert abs(sites-expected) <= folded <= absolute <= sites+expected
            for d, s, l in ((D, sq, absolute), (D//2, trit, folded)):
                assert (sites-expected-l) % 2 == 0
                assert l*l <= d*s-2*sites*expected+expected**2
            assert child*D >= 3*sites**2
            if h == 1:
                assert sites == m and child == c
            assert n == 1 << N and 4*n//3-1 <= m <= 5*n//3+1
            assert 0 <= final < k and 1 <= a <= largest and 0 <= b <= largest
            assert w+2*b+2*(final != k-1) == c+loss+2*a
            assert 0 <= missed < k and (smallest == 0) == (missed > 0)
            assert smallest*k <= m <= largest*k
            assert r*(k-missed) >= n*n and w*(k-missed) >= m*m
            assert r <= w <= 4*r and c*k >= m*m and w <= largest*m
            assert w % 2 == c % 2 == m % 2 and r % 2 == n % 2 and loss % 2 == 0
            if last is not None:
                assert last[3] == m and last[4] % k == final
                assert last[5] <= a and last[6] <= b
                assert all(last[j] <= row[j] <= 2*last[j] for j in (7, 8, 9))
                assert loss <= 2*last[10]
                assert 2*last[11] <= smallest and last[12] <= largest <= 2*last[12]
                assert 2*missed <= last[13]
                assert joint <= 2*last[14] and joint >= last[14]
                assert 4*sites//3-1 <= last[15] <= 5*sites//3+1
            last = row
            scale = 10**15
            lifted.append((N, h, sites, expected, scale*abs(sites-expected)//expected,
                           scale*(2*k*joint-n*n)//n**2,
                           scale*absolute//expected, scale*folded//expected,
                           scale*(D*sq-sites**2)//sites**2,
                           scale*((D//2)*trit-sites**2)//sites**2,
                           scale*((D//3)*child-sites**2)//sites**2))
            result.append((N, h, N-h, scale*(k*r-n*n)//n**2, scale*(k*w-m*m)//m**2,
                           scale*(k*c-m*m)//m**2, scale*k*loss//m**2,
                           10**12*(k*w-m*m)*n//(m*m*k), 10**12*(k*c-m*m)*n//(m*m*k)))
    assert end >= 1
    compare(args.data/"dyadic_profile.csv", PROFILE, result, args.write)
    compare(args.data/"dyadic_lift.csv", LIFT, lifted, args.write)
    print(f"Checked {len(result)} collision identities through 2^{end+4}, literal heights 1 to {min(args.direct,end)}")
    for r in result[-end:]:
        if r[2] in (4, 5, 6, 8, 12, 16):
            print(f"N={r[0]}, h={r[1]}, weighted and child chi squared x 10^15: {r[4:6]}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("remove -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--height", type=int, default=31)
    parser.add_argument("--direct", type=int, default=9)
    run(parser.parse_args())
