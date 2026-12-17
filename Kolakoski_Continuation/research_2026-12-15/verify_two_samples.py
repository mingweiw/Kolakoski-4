#!/usr/bin/env python3
"""Recompute local counts from W, and test the fair resampling identity."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import csv

ROOT=Path(__file__).resolve().parent
SCALE=10**9
HEAD="N,k,sites,tiles,tail_key,tail,count_before_tail,distinct,G_num,R_num,C_num,F_num,peak_num,peak_key,longest_driver"


def physical(N,k):
    # Direct digit and run sums. Use no phase table or decoder recurrences.
    d=2*3**N
    w=bytearray([2,2])
    i=1
    while len(w)<d+2**N+8:
        w.extend([2-i%2]*w[i])
        i+=1
    S=[0]
    for a in w:
        S.append(S[-1]+a)
    def ascent(t,n):
        key=w[t]-1
        p=[t]
        for j in range(n):
            key+=(1-t%2)<<(j+1)
            t=S[t]
            p.append(t)
        return key,p
    p=0
    sizes=Counter()
    tiles=0
    R=C=Fsum=G=max_driver=peak=arg=0
    while True:
        label,a=ascent(p,N)
        _,b=ascent(p+1,N)
        if b[-1]>d:
            break
        length=b[-1]-a[-1]
        G+=length*(2*sizes[label]+1)
        sizes[label]+=1
        tiles+=1
        counts=Counter()
        squares=[0]*k
        for j in range(a[N-k],b[N-k]):
            x,m=ascent(j,k)
            _,l=ascent(j+1,k)
            counts[x]+=1
            for i in range(k):
                squares[i]+=(l[i]-m[i])**2
        t=sum(counts.values())
        max_driver=max(max_driver,t)
        r=F((2<<k)*sum(v*v for v in counts.values()),t*t)
        assert r>=1
        R+=length*int(SCALE*r)
        f=0
        for i in range(k):
            s=b[N-k+i]-a[N-k+i]
            c=F(t*squares[i],s*s)
            assert c>=1
            C+=length*int(SCALE*c)
            f+=int(SCALE*c*(r-1))
        Fsum+=length*f
        top=(1<<(N-k+1))-1
        rep=label&((1<<N)-1)
        if f>peak or (f==peak and (rep&top,rep)<(arg&top,arg)):
            peak,arg=f,rep
        p+=1
    return (N,k,d,tiles,label,d-a[-1],sizes[label],len(sizes),
            G,R,C,Fsum,peak,arg,max_driver)


def images(bits):
    # Store the first m trits at each output letter, in bottom-up order.
    row=[(bits[0],())]
    yield row
    for c in bits[1:]:
        after=[]
        for digit,ts in row:
            after.append((c,(digit-1,)+ts))
            if digit==2:
                after.append((c,(2,)+ts))
            c=3-c
        yield after
        row=after


def fair(n):
    for m in range(n+1):
        for head in product((1,2),repeat=n-m):
            marks=Counter()
            length=None
            for tail in product((1,2),repeat=m+1):
                src=list(images(head+tail))
                if length is None:
                    length=len(src[n-m])
                assert length==len(src[n-m])
                marks.update((d,ts[:m]) for d,ts in src[n])
            assert len(marks)==2*3**m and set(marks.values())=={length}
    # Exact expectations of the products used in the change of measure.
    for m in range(1,n+1):
        values=[F() for _ in range(m)]
        for v in product((1,2),repeat=n+1):
            l=list(map(len,images(v)))
            for j in range(m):
                a=F(l[n],2*3**n)
                for i in range(m+j,n+1,m):
                    a*=(1+F((3**m)*l[i-m],(2**m)*l[i]))/2
                values[j]+=a
        assert all(z==1 for z in values)


def read(path):
    with path.open() as f:
        assert next(f).strip()==HEAD
        return [tuple(map(int,r)) for r in csv.reader(f)]


def main():
    ap=ArgumentParser()
    ap.add_argument("--extended",action="store_true")
    ap.add_argument("--path",type=Path,default=ROOT/"data/two_samples.csv")
    a=ap.parse_args()
    seen=read(a.path)
    with (ROOT/"data/global.csv").open() as f:
        reference={int(r["N"]):r for r in csv.DictReader(f)}
    full=10 if a.extended else 8
    for h in range(1,10 if a.extended else 7):
        fair(h)
    print("Checked the fair pools and exact products through depth",h)
    print("N, k, mean M, mean R, mean C, upper proxy C*(R-1), maximum proxy")
    for j,z in enumerate(seen,3):
        n,k,d,t,last,tail,c,distinct,g,r,C,f,peak,key,longest=z
        assert n==j and k==n//3 and d==2*3**n
        b=reference[n]
        assert [int(b[x]) for x in ("sites","complete_driver","tail_key","tail")]==[d,t,last,tail]
        assert int(b["collision_numerator"])==g+tail*(2*c+1)
        assert g>=d-tail and 1<=distinct<=min(t,2<<n)
        assert 1<=longest<=2**(n-k) and 0<=key<1<<n
        assert SCALE*(d-tail)<=r<=(2<<k)*SCALE*(d-tail)
        assert k*SCALE*(d-tail)<=C and k*(r-SCALE*(d-tail))<=f<=peak*(d-tail)
        if n<=full:
            check=physical(n,k)
            assert z==check,(z,check)
        print(n,k,*(f"{x:.9f}" for x in (g/d,r/(d*SCALE),C/(d*SCALE*k),
                                          f/(d*SCALE*k),peak/(SCALE*k))))
    assert len(seen)>=full-2
    print("Literal word through",full,"and global collision check through",seen[-1][0])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O")
    main()
