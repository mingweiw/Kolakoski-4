#!/usr/bin/env python3
"""Check shifted cuts, both key histograms, and the uncapped comparison."""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from fractions import Fraction as F
from pathlib import Path

from verify_relative_lengths import DATA, HEADER, Q, rows
from verify_single_count import generate


def direct(group, shifted):
    # Count at literal cuts. The entering colors are read from the parity
    # of successive iterates at the starting site, in integration order.
    n = len(group)
    D = 2*3**n
    start = int(shifted)
    w,S = generate(D+1)
    cuts = [range(start,D+1)]
    for _ in range(n):
        cuts.append([S[i]-start for i in cuts[-1] if S[i] <= D+start])
    end = cuts[-1][-1]
    m = end-start
    checked = 0
    for h,r in group.items():
        a = cuts[h]
        t = bisect_right(a,end)-1
        assert a[t] == end
        counts = [0]*(2**h)
        lengths = Counter()
        for i in range(t):
            key = w[i+start]-1
            for j in range(h-1):
                key += (1-(cuts[j][i]&1)) << (1+j)
            counts[key] += 1
            lengths[a[i+1]-a[i]] += 1
        observed = (n,h,m,t,min(lengths),max(lengths),
                    sum(L*L*c for L,c in lengths.items()),
                    sum(L*c for L,c in lengths.items() if 2*L*t < m),
                    *(sum(L*c for L,c in lengths.items() if L*t > p*m) for p in (2,3,4)),
                    counts.count(0),min(counts),max(counts))
        assert tuple(r[k] for k in HEADER.split(',')) == observed, (r,observed)
        checked += t
    return checked


def check(path, last, shifted):
    with path.open() as f:
        assert f.readline().strip() == HEADER
    groups = {}
    for r in rows(path):
        n,h,m,t = (r[k] for k in ('N','h','sites','tiles'))
        assert n >= 2 and 1 <= h <= n and h not in groups.get(n,{})
        assert 0 <= 2*3**n-int(shifted)-m < 2**n
        assert 0 < r['minimum'] <= r['maximum'] <= 2**h
        assert r['maximum']*3**h <= 2*5**h
        assert 0 <= r['over_four'] <= r['over_three'] <= r['over_two'] <= m-r['under_half']
        assert r['under_half'] >= 0 and m*m <= r['sum_squares']*t <= m*t*r['maximum']
        used = 2**h-r['missing']
        assert 0 < used <= 2**h and r['min_count']*used <= t <= r['max_count']*used
        assert (r['min_count']==0) == (used<2**h)
        groups.setdefault(n,{})[h] = r
    assert list(groups) == list(range(2,max(groups)+1))
    with (DATA/'stopping_counts.csv').open() as f:
        endpoints = {int(r['depth']):r for r in csv.DictReader(f) if r['kind']=='2'}
    tested = 0
    for n,g in groups.items():
        assert list(g) == list(range(n,0,-1))
        m = g[n]['sites']
        assert all(v['sites'] == m for v in g.values())
        assert all(g[h]['tiles'] <= g[h-1]['tiles'] <= 2*g[h]['tiles']
                   for h in range(2,n+1))
        assert m-g[1]['tiles'] in (g[1]['min_count'],g[1]['max_count'])
        if n <= last:
            tested += direct(g,shifted)
        if shifted:
            ref = endpoints[n]
            assert m+1+int(ref['tail']) == int(ref['sites']) == 2*3**n
            assert g[n]['tiles']+1 == int(ref['tail_index'])
            mean = sum(F(v['sum_squares'],m)/Q**h for h,v in g.items())/n
            peak = max(F(v['maximum'])/Q**h for h,v in g.items())
            ratio = sum(F(v['sum_squares']*v['tiles'],m*m) for v in g.values())/n
            ratio_peak = max(F(v['maximum']*v['tiles'],m) for v in g.values())
            pairs = F(int(ref['pairs']),int(ref['sites']))
            if n in (10,16,20) or n > max(groups)-4:
                print(n,m,g[n]['tiles'],*(f"{float(x):.9f}" for x in
                      (pairs,mean,peak,ratio,ratio_peak)),ref['peak'])
    print("shifted" if shifted else "ordinary",len(groups),"depths,",
          sum(len(g) for g in groups.values()),"rows,",tested,"direct keys")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--extended',action='store_true')
    p.add_argument('--data',type=Path,default=DATA/'relative_shifted.csv')
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    limit = 12 if args.extended else 8
    check(args.data,limit,True)
    check(DATA/'relative_lengths.csv',limit,False)


if __name__ == '__main__':
    main()
