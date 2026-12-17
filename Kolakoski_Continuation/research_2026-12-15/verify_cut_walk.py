#!/usr/bin/env python3
"""Integer certificates for two choices at each run boundary."""
from argparse import ArgumentParser
from collections import Counter
import csv
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 1 << 30


@lru_cache(None)
def ceiling_root(n, d):
    a, b = 0, 1 << ((n.bit_length()+d-1)//d)
    while b-a > 1:
        c = (a+b)//2
        if c**d >= n:
            b = c
        else:
            a = c
    assert (b-1)**d < n <= b**d
    return b


def child(gaps, first):
    out = bytearray()
    d = first
    for w in gaps:
        out.append(d)
        if w == 2:
            out.append(3-d)
        d = 3-d
    out.append(d)
    return bytes(out)


def transport(gaps, v):
    a = [v[0]]
    for i,w in enumerate(gaps):
        if w == 1:
            a.append(v[i]+v[i+1])
        else:
            a.append(v[i])
            a.append(v[i+1])
    a.append(v[-1])
    return a


def conditional_power(k=13,b=7,d=6):
    # At b, replace each path count m by an upper bound on m^(d/(d-1)).
    # All propagation either adds or copies. At k round up a second time.
    @lru_cache(None)
    def upper(x):
        return ceiling_root(x**d*SCALE**(d-1),d-1)

    @lru_cache(None)
    def last(x):
        return ceiling_root(x**(d-1)*SCALE,d)

    def visit(level, gaps, counts, index):
        assert len(gaps)+1 == len(counts)
        if level == b:
            assert sum(counts) == 2**b
            counts = list(map(upper,counts))
        a = transport(gaps,counts)
        if level+1 == k:
            yield sum(map(last,a)),index
            return
        for bit in (0,1):
            yield from visit(level+1,child(gaps,bit+1),a,2*index+bit)

    v = list(visit(0,b'',[1],0))
    assert len(v) == 2**(k-1)
    top, index = max(v)
    den = SCALE*(1<<k)
    if (k,b,d) == (13,7,6):
        assert top*50 < den*37
    print("power",k,b,d,"cases",len(v),"max numerator",top,"den",den,
          "at",index,"upper x 10^12",(top*10**12+den-1)//den,flush=True)
    return top,den


def conditional_entropy(k=12):
    # The last-step conditional entropy is log of an integer ratio
    # divided by 2^k. Bound it below by log(19/14).
    @lru_cache(None)
    def f(x):
        return x**x

    threshold_num = 19**(2**k)
    threshold_den = 14**(2**k)

    def visit(level, gaps, counts):
        assert len(gaps)+1 == len(counts)
        a = transport(gaps,counts)
        if level+1 == k:
            assert sum(a) == 2**k
            numer = prod(map(f,a))
            denom = prod(map(f,counts))**2
            assert numer*threshold_den > denom*threshold_num
            return 1
        return sum(visit(level+1,child(gaps,j),a) for j in (1,2))

    cases = visit(0,b'',[1])
    assert cases == (1 << (k-1))
    print("entropy",k,"cases",cases,"lower log(19/14)",flush=True)


def minimum_digit_mean():
    # Every three successive driver letters include both digits.
    def visit(v,n):
        if n == 12:
            a, b = sum(v), len(v)
            assert 1000*a >= 1483*b and b <= 584
            return 1
        s = 0
        for color in (0,1):
            w = bytearray()
            for i,d in enumerate(v):
                w.extend((1+((i+color)&1),)*d)
            s += visit(w,n+1)
        return s

    c = sum(visit(v,0) for v in product((1,2),repeat=3) if len(set(v))>1)
    assert c == 6*(1<<12)
    print("lengths",c,"min 1483/1000, max length 584",flush=True)


def bottleneck(k=13):
    # For each reached interval, record where the first child goes in
    # the next interval. Reverse composition gives whole descendant spans.
    def evaluate(layers, mass):
        count = len(mass)
        forced = bytearray(count)
        left = right = list(range(count))
        for starts in reversed(layers):
            left = [left[i] for i in starts]
            right = [right[i+1] for i in starts]
            for i in range(1,len(starts)-1):
                a, b = right[i-1]+3, left[i+1]-2
                if b>a:
                    assert left[i] <= a-2 and b+1 <= right[i]
                    forced[a:b] = bytes([1])*(b-a)
        return sum(weight for weight,ok in zip(mass,forced,strict=True) if ok)

    def visit(gaps, counts, layers):
        starts = [0]
        for d in gaps:
            starts.append(starts[-1]+d)
        a = transport(gaps,counts)
        assert len(a) == starts[-1]+2
        layers = layers+[starts]
        if len(layers) == k:
            yield evaluate(layers,a)
        else:
            for c in (1,2):
                yield from visit(child(gaps,c),a,layers)

    v = list(visit(b'',[1],[]))
    assert len(v) == (1 << (k-1))
    assert (min(v),max(v)) == (306,2530)
    print("forced paths",k,"cases",len(v),"low",min(v),"high",max(v),flush=True)


def word(n):
    w = bytearray([2,2])
    S = [0,2]
    while len(S)<=n:
        run = len(S)-1
        w.extend([2-(run&1)]*w[run])
        S.append(len(w))
    return w,S


def literal(last):
    # Enumerate paths as actual strings of digits and of parities.
    w,S = word(2**last*4+2)
    checked = 0
    for start in (1,2,3,4):
        states = [(start,0,0)]
        for h in range(1,last+1):
            states = [(y,2*d+w[y]-1,2*b+(y%2)) for x,d,b in states
                      for y in (S[x]-1,S[x])]
            assert len(set(d for _,d,_ in states)) == 2**h
            assert len(set(b for _,_,b in states)) == 2**h
            m = Counter(x for x,_,_ in states)
            assert len(m) == max(m)-min(m)+1
            checked += len(states)
    print("literal path histories",checked,flush=True)


def census(path,last):
    with (HERE/'data'/'initial_counts.csv').open() as f:
        lengths = {int(r['n']):int(r['Bn']) for r in csv.DictReader(f)}
    with path.open() as f:
        rows = list(csv.DictReader(f))
    assert [int(r['steps']) for r in rows] == list(range(43))
    w,S = word(400_000 if last>15 else 3000)
    ctr = Counter({1:1})
    total = 0
    previous = None
    for row in rows:
        h,n,b,t,m,i,peaks,solo,a,c,z,sq,cu = map(int,row.values())
        assert b == 2**h and n == lengths[h]
        if previous is not None:
            width,twos = previous
            assert n-width in (twos,twos+1)
        previous = n,t
        assert n <= b <= m*n and 0 <= t <= n and 1 <= i <= n
        assert peaks*m <= b and 1 <= peaks <= n and 0 <= solo <= n
        assert z == a*b+(b-c)*n and 0 < z <= n*b
        assert n*sq >= b*b and sq <= b*m and sq*sq <= b*cu and cu <= sq*m
        assert (b+sq)%2 == (b-cu)%6 == 0
        if h <= last:
            size = len(ctr)
            assert min(ctr)==1 and max(ctr)==n==size
            counts = [ctr[x] for x in range(1,n+1)]
            assert sum(counts) == b and sum(u*v for u,v in zip(counts,w[1:n+1])) == (
                2 if h == 0 else 3*b//2)
            actual = (h,n,b,sum(w[1:n+1])-n,max(counts),counts.index(m)+1,
                      counts.count(m),counts.count(1),sum(n*x>b for x in counts),
                      sum(x for x in counts if n*x>b),sum(min(n*x,b) for x in counts),
                      sum(x*x for x in counts),sum(x**3 for x in counts))
            assert actual == tuple(map(int,row.values()))
            total += n
            nxt = Counter()
            for x,v in ctr.items():
                nxt[S[x]] += v
                nxt[S[x]-1] += v
            ctr = nxt
    print("census",len(rows),"rows, literal positions",total,flush=True)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--extended',action='store_true')
    parser.add_argument('--data',type=Path,default=HERE/'data'/'cut_walk.csv')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    conditional_power()
    conditional_entropy()
    minimum_digit_mean()
    bottleneck()
    census(args.data,30 if args.extended else 15)
    literal(15 if args.extended else 10)


if __name__ == '__main__':
    main()
