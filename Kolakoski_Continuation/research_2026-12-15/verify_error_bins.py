#!/usr/bin/env python3
"""All-line collision bounds, comparison entropies and literal small sweeps."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import accumulate, product
from math import isqrt
from pathlib import Path

from verify_observations import word_and_integral

DATA = Path(__file__).resolve().parent/"data"
LEDGER = "b,P,K,gap,scale,min,max,lo,hi,diag,peak,free,num,den,hash"
HIST = "b,bin,count,lo,hi"
OUT = "b,first,last,W_all_lo,K_all_lo,W_half_lo,W_half_hi"
Q = 10**14
TICKS = 10**6


def log_part(n, d):
    # log(n/d) = 2*atanh((n-d)/(n+d)). Sum fourteen terms rounded down.
    assert d <= n <= 2*d and d > 0
    a, b = n-d, n+d
    x, y = a, b
    total = 0
    for k in range(1, 29, 2):
        total += 2*Q*x//(k*y)
        x *= a*a
        y *= b*b
    assert 2*Q*9 < 29*(3**29)*8
    return total, total+15


L2, U2 = log_part(2, 1)


def log2(n, d):
    if n <= d:
        return 0, 0  # lower and upper on the positive part
    k = n.bit_length()-d.bit_length()
    k -= int(n < (d << k))
    a, b = log_part(n, d << k)
    return k*TICKS+a*TICKS//U2, k*TICKS+(b*TICKS+L2-1)//L2


def read(path, header):
    with path.open(newline="") as f:
        r = csv.reader(f)
        assert next(r) == header.split(",")
        return [tuple(map(int, v)) for v in r]


def bounds(row, bins):
    b, n, k, gap, scale, low, high, lo, hi, diag, peak, free, x, y, code = row
    assert 1 <= b <= 27 and n == 2**b and k == 2**min(b-1, 10)
    assert gap*k == n and gap%2 == 0 and scale == 4096*n
    assert high-low <= 100000 and -(high-low)-2 <= 2*x <= (high-low)+2
    assert 1 <= y <= max(1, k-1) and 0 <= code < 2**64
    assert 0 < diag <= n*4096**2 and 0 <= peak <= free <= n*(k-1)*4096**2//2
    assert [z[1] for z in bins] == list(range(low//2, high//2+1))
    assert [sum(v[j] for v in bins) for j in (2,3,4)] == [n, lo, hi]
    # Use lower/upper masses separately in the probability and in its logarithm.
    lower = upper = 0
    for h, _, cnt, a, c in bins:
        assert b == h and cnt > 0 and 2048*cnt <= a <= c <= 4096*cnt
        assert c-a <= cnt
        lower += a*log2(lo, c)[0]
        upper += c*log2(hi, a)[1]
    lower //= hi
    upper = (upper+lo-1)//lo
    # For K, index n corresponds to n-1 in W. All common weights decrease.
    col = gap*(diag+2*peak)
    w = log2(lo*lo, col)[0]
    kbound = log2(lo*lo, (isqrt(col)+1+4096)**2)[0]
    assert 0 <= kbound <= w <= upper and lower <= upper
    return b, n+1, 2*n, w, kbound, lower, upper


def literal(row, bins, d):
    b, n, K, gap, scale, low, high, lo, hi, diag, peak, free, x, y, code = row
    w = [(scale+i-1)//i for i in range(n+1, 2*n+1)]
    assert diag == sum(z*z for z in w)
    assert min(d) == low and max(d) == high
    ref = defaultdict(lambda: [0,0,0])
    for i, a in enumerate(d):
        z = ref[a//2]
        z[0] += 1
        z[1] += scale//(n+i+1)
        z[2] += w[i]
    assert bins == [(b, j, *ref[j]) for j in sorted(ref)]
    # Group by residue and accumulate a pair at a time. Use an independent
    # open-interval construction for the sweep.
    distributions = [Counter() for _ in range(K)]
    for start in range(gap):
        for i in range(start, n, gap):
            for j in range(i+gap, n, gap):
                t = (j-i)//gap
                distributions[t][(d[j]-d[i])//2] += w[i]*w[j]
    h = 14695981039346656037
    change = Counter()
    denom = {}
    total = 0
    R = (high-low)//2
    for t in range(1, K):
        hist = distributions[t]
        total += max(v+hist[z+1] for z, v in hist.items())
        for z in range(-R-1, R+2):
            h = (h ^ hist[z])*1099511628211 % 2**64
        for z,v in hist.items():
            change[F(z-1,t)] += v
            change[F(z+1,t)] -= v
            for key in (z-1,z+1):
                if hist[key-1] != hist[key+1]:
                    p = F(key,t)
                    denom[p] = min(denom.get(p,K),t)
    assert h == code and total == free
    best = now = 0
    knot = F(0)
    for p in sorted(change):
        now += change[p]
        if now > best:
            best, knot = now, p
    assert now == 0 and best == peak and knot == F(x,y) and y == denom.get(knot,1)
    return n*(K-1)//2


def crossing(max_n):
    # Every possible short walk, including plateaus, backward motion,
    # bin edges, and a large unused gap between two high-probability bins.
    n = 0
    for length in range(1, max_n+1):
        for steps in product((-1,0,1),repeat=length):
            vals = list(accumulate(steps, initial=0))
            for K in (4,5,8):
                # Let the expensive set miss the most frequent bins.
                c = Counter(vals[:-1])
                costly = length-sum(z for _,z in c.most_common(K//4))
                assert abs(vals[-1]) <= K+2*costly
            n += 1
    # Marked histograms at separated scales, with rational residual shifts.
    for gap in (7, 10**9, 10**100):
        weights = {-gap:3, 0:5, 1:1, gap:3}
        for k in weights:
            for j in range(8):
                v = F(k)+F(j,8)
                mark = {F(i)-v:p for i,p in weights.items()}
                mass = sum(p for i,p in mark.items() if -1 <= i <= 0)
                assert weights[k] <= mass <= weights[k]+weights.get(k-1,0)
                for delta in (F(1,2), F(-2,3), F(3,5)):
                    assert {a-delta:p for a,p in mark.items()} == {
                        F(i)-(v+delta):p for i,p in weights.items()}
    return n


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ledger", type=Path, default=DATA/"error_bins.csv")
    ap.add_argument("--hist", type=Path, default=DATA/"error_hist.csv")
    ap.add_argument("--output", type=Path, default=DATA/"error_entropy.csv")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--extended", action="store_true")
    args = ap.parse_args()
    entries = read(args.ledger,LEDGER)
    groups = defaultdict(list)
    for row in read(args.hist,HIST):
        groups[row[0]].append(row)
    assert [z[0] for z in entries] == sorted(groups) == list(range(1,len(entries)+1))
    stop = min(len(entries),12 if args.extended else 9)
    w = word_and_integral(2**(stop+1))[0]
    d = list(accumulate((2*x-3 for x in w),initial=0))
    output = []
    pairs = 0
    for row in entries:
        b,n = row[:2]
        output.append(bounds(row,groups[b]))
        if b <= stop:
            pairs += literal(row,groups[b],d[n+1:2*n+1])
    walks = crossing(10 if args.extended else 7)
    if args.write:
        with args.output.open("w",newline="") as f:
            print(OUT,file=f)
            csv.writer(f,lineterminator="\n").writerows(output)
    else:
        assert output == read(args.output,OUT)
    print(f"Verified {len(entries)} shells, {pairs:,} literal pairs and {walks:,} short walks.")


if __name__=="__main__":
    main()
