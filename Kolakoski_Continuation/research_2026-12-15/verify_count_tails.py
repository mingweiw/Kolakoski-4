#!/usr/bin/env python3
"""One-sided tail probabilities and truncated errors for parity histograms."""
import argparse
import gzip
from itertools import groupby
from pathlib import Path

from verify_complexity import DATA, compare
from verify_forecast import HFILE, items


HEAD = ("N,height,digit,inverse_tolerance,retained,classes,minimum,maximum,low,high,"
        "low_excess,high_excess,excess_den")


def score(n,h,col,r,tab):
    m = 1<<h
    z = [(row[2],row[{0:5,1:3,2:4}[col]]) for row in tab]
    z = [(k,w) for k,w in z if w]
    t = sum(k*w for k,w in z)
    assert sum(w for k,w in z)==m and t>0
    assert col or t==1<<n
    low = high = cost1 = cost2 = cap = 0
    for k,w in z:
        a = m*r*k
        low += w*(a<(r-1)*t)
        high += w*(a>(r+1)*t)
        cost1 += w*max(0,(r-1)*t-a)
        cost2 += w*max(0,a-(r+1)*t)
        cap += w*min(a,(r+1)*t)
    assert cost2==t*m*r-cap
    assert (low==0)==(cost1==0)==(z[0][0]*m*r>=(r-1)*t)
    assert (high==0)==(cost2==0)==(z[-1][0]*m*r<=(r+1)*t)
    return (n,h,col,r,t,m,z[0][0],z[-1][0],low,high,cost1,cost2,t*m*r)


def check(src):
    last = {}
    out = []
    with gzip.open(src,"rt") as stream:
        for (n,h),block in groupby(items(stream),lambda r:r[:2]):
            tab = list(block)
            for d in (0,1,2):
                for r in (2,4,8,16):
                    row = score(n,h,d,r,tab)
                    _,_,_,_,t,m,a,b,l,u,x,y,q = row
                    if h==n-4:
                        last[d,r]=None
                    old = last[d,r]
                    if old is not None:
                        assert old[:5]==(n,h+1,d,r,t)
                        assert 2*old[6]<=a<=b<=2*old[7]
                        assert x*old[-1]<=old[-3]*q and y*old[-1]<=old[-2]*q
                        if not old[8]:
                            assert not l
                        if not old[9]:
                            assert not u
                    last[d,r]=row
                    out.append(row)
            for r in (2,4,8,16):
                assert last[1,r][4]+last[2,r][4]==1<<n
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    a = p.parse_args()
    out = check(a.data/HFILE)
    compare(a.data/"count_tails.csv",HEAD,out,a.write)
    print("Verified",len(out),"histogram tails and adjacent projection bounds.")
    for n in sorted({20,24,28,out[-1][0]}):
        if n>out[-1][0]:
            continue
        for r in (4,8):
            pairs=[]
            for d in (0,1,2):
                z = [v for v in out if v[0]==n and v[2:4]==(d,r)]
                lo = max([v[1] for v in z if not v[8]]+[0])
                both = max([v[1] for v in z if not v[8]+v[9]]+[0])
                pairs.append((lo,both))
            print("N",n,"tolerance 1/"+str(r),"all, ones, twos",pairs)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
