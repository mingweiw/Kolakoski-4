#!/usr/bin/env python3
"""Count matches in W = 221121... using only ordinary byte comparisons.

This intentionally small implementation requires no precomputed data.
Use --check data/plain_tests.csv to compare the summary and both complete
histograms against the independent compressed calculations in that folder.
Time and memory increase exponentially in the depth.
"""
import argparse
import csv
from collections import Counter
from pathlib import Path


def digits(need):
    w=bytearray(b'22')
    i=1
    while len(w)<need:
        w.extend((b'1' if i%2 else b'2')*(w[i]-48))
        i+=1
    return bytes(w[:need])


def endpoint(w,n,sites):
    # S(t) = t + number of twos in w[:t]. Invert S, rounding up, n times.
    target=sites
    for _ in range(n):
        lo,hi=0,target
        while lo+1<hi:
            t=(lo+hi)//2
            if t+w.count(b'2',0,t)<target:
                lo=t
            else:
                hi=t
        target=hi
    return target


def site_histogram(w,sites,block,length):
    # A word of multiplicity c contributes c starts, all in bin c.
    assert sites%block==0 and sites+length-1<=len(w)
    hist=Counter()
    for first in range(0,sites,block):
        counts=Counter(w[i:i+length] for i in range(first,first+block))
        for c in counts.values():
            hist[c]+=c
    assert sum(hist.values())==sites
    return hist


def measure(n):
    if n<3:
        raise ValueError('N must be at least 3')
    k=n//3
    sites,block=2*3**n,2*3**k
    cap,short=3**n>>n,3**k>>k
    w=digits(sites+cap-1)
    t=endpoint(w,n,sites)
    long=min(cap,(sites+t-1)//t)
    histograms=(site_histogram(w,sites,sites,long),
                site_histogram(w,sites,block,short))
    row=[n,k,long,sites,t,short,sites//block]
    for hist in histograms:
        row.extend((sum(i*c for i,c in hist.items()),max(hist)))
    return row,histograms


def records(path):
    with path.open(newline='') as f:
        yield from csv.DictReader(f)


def check(row,histograms,path):
    n,k,long,sites=row[:4]
    rows=[r for r in records(path) if int(r['N'])==n]
    if not rows:
        raise ValueError(f'no summary at N={n} in {path}')
    assert len(rows)==1 and list(map(int,rows[0].values()))==row
    full=Counter()
    for r in records(path.with_name('capped_hist.csv')):
        j,s,w,h,b,m,c=map(int,r.values())
        if j==n and s==1 and m>0:
            assert w==long
            full[m]+=m*c
    local=[r for r in records(path.with_name('plain_blocks.csv'))
           if int(r['N'])==n and int(r['h'])==k]
    assert len(local)==1
    small={i:c for i,c in enumerate(map(int,local[0]['site_histogram'].split()),1) if c}
    assert full==histograms[0] and small==histograms[1]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('N',type=int,nargs='?',default=10,help='depth, start with 3 to 12')
    p.add_argument('--through',action='store_true',help='also run all smaller depths from 3')
    p.add_argument('--check',type=Path,metavar='CSV',help='path to the paired table')
    p.add_argument('--above',type=int,default=50,metavar='C',help='show fraction over C')
    p.add_argument('--histogram',action='store_true',help='show site counts starting at 1')
    a=p.parse_args()
    if a.N<3:
        p.error('N must be at least 3')
    for n in range(3 if a.through else a.N,a.N+1):
        r,histograms=measure(n)
        if a.check:
            check(r,histograms,a.check)
        print(f'N={n}  k={r[1]}  starts={r[3]:,}  T={r[4]:,}  blocks={r[6]:,}')
        for name,length,h in zip(('global','local'),(r[2],r[5]),histograms):
            pairs=sum(i*c for i,c in h.items())
            over=sum(c for i,c in h.items() if i>a.above)
            print(f'  {name:6}  length {length:5}  mean {pairs/r[3]:10.6f}  '
                  f'peak {max(h):4}  fraction over {a.above}  {over/r[3]:.8f}')
            if a.histogram:
                print('  Sites by count',*(h[i] for i in range(1,max(h)+1)))
        if a.check:
            print('  Summary and both site histograms agree.')


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Keep assertions enabled')
    main()
