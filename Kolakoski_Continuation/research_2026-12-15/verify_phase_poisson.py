#!/usr/bin/env python3
"""Compare eight exact count distributions with Poisson marginals."""
import argparse
from functools import lru_cache
import gzip
from itertools import groupby
from math import isqrt
from pathlib import Path

from verify_complexity import DATA, compare
from verify_forecast import HFILE, items
from verify_split_information import B, add, div, f, ln, mul


S = 10**12
HEADER = "N,height,mean,ones,twos,joint,phase,output,remainder,length,child"
EXPECT = "mean,digit,repeat,three,root"
GAPS = (4,5,6,7,8)


@lru_cache(None)
def law(mu):
    # Exact common denominator L! for the unnormalized Poisson weights
    # through L. Each omitted term is less than half its predecessor.
    L = 4*mu+192
    w = [mu**L]
    for k in range(L,0,-1):
        q,r = divmod(k*w[-1],mu)
        assert r==0
        w.append(q)
    w.reverse()
    total = sum(w)
    assert w[-1]*L*L*100*B < total
    return w,total


def rounded(lo,hi,d):
    # For lo/d <= x <= hi/d, enclose S*x with two consecutive integers.
    a = lo*S//d
    assert 0<=lo<=hi and hi*S<=(a+1)*d, (lo/d,hi/d)
    return a


def tv(mu,counts,den):
    assert min(counts.values())>=0 and sum(counts.values())==den
    w,total = law(mu)
    # The overlap changes by at most the deleted Poisson probability.
    u = sum(min(v*total,den*w[k]) for k,v in counts.items() if k<len(w))
    remaining = total*den-u
    assert remaining>=0
    return rounded(max(0,remaining-w[-1]*den),remaining+w[-1]*den,total*den)


def reference(mu):
    def average(m,func):
        w,total = law(m)
        result = div(add(*(mul(func(k),v) for k,v in enumerate(w))),total)
        # The two nonnegative functions used here are <= (k+m)^2.
        # At k>=L the ratio of the successive squared bounds times
        # Poisson weights is < 1/2. Removing the tail and normalizing
        # changes the expectation by < 1/B in either direction.
        return add(result,(-1,1))

    def gain(m):
        return add(average(m,f),mul(ln(m),-m))

    def root(k):
        z = B*B*k*mu
        r = isqrt(z)
        a = B*(k+mu)-2*r
        return a-2*int(r*r<z),a

    x,y,z = [gain(m) for m in (mu,2*mu,3*mu)]
    i = add(mul(x,2),mul(y,-1))
    k = add(x,y,mul(z,-1))
    q = add(mul(x,3),mul(z,-1))
    root2 = mul(average(mu,root),2)
    return (mu,*(rounded(*arg,B) for arg in (i,k,q,root2)))


def distances(n,h,table):
    m,mu = 1<<h,1<<(n-h-1)
    cols = [{} for _ in range(8)]
    for N,H,k,y,x,z,c,b,l,w,_,_ in table:
        assert (n,h)==(N,H)
        for col,t in zip(cols,(y,x,y+x,z,c,b,l,w)):
            assert k not in col
            col[k]=t
    den = (m,m,2*m,m,m,m,2*3**h,2*3**(h-1))
    factors = (1,1,1,2,3,2,1,3)
    return (n,h,mu,*(tv(d*mu,col,r) for d,col,r in zip(factors,cols,den)))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    a = p.parse_args()
    data = []
    with gzip.open(a.data/HFILE,"rt") as stream:
        for (n,h),group in groupby(items(stream),key=lambda row:row[:2]):
            if n-h in GAPS:
                data.append(distances(n,h,group))
    assert [row[:2] for row in data]==[(n,n-d) for n in range(5,data[-1][0]+1)
                                      for d in GAPS if n>d]
    constants = [reference(1<<(d-1)) for d in GAPS]
    compare(a.data/"phase_poisson.csv",HEADER,data,a.write)
    compare(a.data/"forecast_reference.csv",EXPECT,constants,a.write)
    print("Verified",len(data)*8,"total variation distances and",len(constants),
          "rows of reference values at scale",S)
    print("Last comparison at mean 8",data[-min(len(GAPS),data[-1][0]-4)])
    print("Reference at 8",constants[0])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
