#!/usr/bin/env python3
"""A small independent check for the capped match test, using only Python."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import groupby,product
from pathlib import Path
import csv

Q=F(3,2)


def generate(n):
    w=bytearray([2,2])
    cuts=[0,2]
    i=1
    while len(cuts)<=n:
        w.extend([2-i%2]*w[i])
        cuts.append(len(w))
        i+=1
    return bytes(w),cuts


def terminal(w):
    h=0
    while len(w)>1:
        lengths=[sum(1 for _ in run) for _,run in groupby(w)]
        assert max(lengths)<=2
        w=lengths[int(lengths[0]==1):len(lengths)-int(lengths[-1]==1)]
        h+=1
    return h,len(w)


def image(v,c,full):
    # With full=True take [P(i),Q(j)), otherwise [P(i),P(j)).
    r=bytearray()
    for a in v:
        r.append(3-c)
        if a==2:
            r.append(c)
        c=3-c
    if full:
        # Restore the deleted final digit of the last run, and include
        # the following opposite digit if the last run is a singleton.
        r.append(3-c)
        if v[-1]==1:
            r.append(c)
    return bytes(r)


def types(N):
    out={}
    for key in product((1,2),repeat=N+1):
        v=w=bytes(key[:1])
        for c in key[1:]:
            v=image(v,c,False)
            w=image(w,c,True)
        assert w.startswith(v)
        signs=2*v.count(2)-len(v)
        out[key]=(v,w,signs)
    return out


def check(N,info,previous):
    D=2*3**N
    caps=[s*3**N>>N for s in range(1,7)]
    labels=types(N)
    assert sum(len(v) for v,_,_ in labels.values())==D
    energy=sum(F(d*d,len(v)) for v,w,d in labels.values())/D
    assert energy<=previous
    w,S=generate(D+max(caps)+3*2**N)
    first={}
    for i in range(1,D):
        x=i
        key=[w[i]]
        for j in range(N):
            key.append(2-x%2)
            x=S[x]-1
            if x>=D:
                break
        if x>=D:
            break
        v,f,d=labels[tuple(key)]
        assert w[x:x+len(v)]==v and w[x:x+len(f)]==f
        y=i+1
        z=y
        for j in range(N):
            y=S[y]-1
            z=S[z-1]+2
        assert (y,z)==(x+len(v),x+len(f))
        for r in range(x,min(y,D)):
            assert r not in first
            first[r]=(z-r,F(d,len(v)))
    assert len(first)==D-1
    # At site zero determine the stopping time by a linear scan.
    l=1
    while terminal(w[:l])!=(N,1):
        l+=1
        assert l<=3*2**N
    first[0]=(l,F(0))
    if N<=7:
        for x,(u,_) in first.items():
            assert terminal(w[x:x+u])==(N,1)
            if u>1:
                assert terminal(w[x:x+u-1])!=(N,1)
    balance=peak=0
    for a in w[:D]:
        balance+=2*a-3
        peak=max(peak,abs(balance))
    for s,l in enumerate(caps,1):
        words=[w[x:x+min(l,first[x][0])] for x in range(D)]
        c=Counter(words)
        g=sum(m*m for m in c.values())
        distinct=len(c)
        if info:
            r=info[N,s]
            assert [int(r[k]) for k in ("n","sites","distinct","unique","peak","pairs")]==[
                l,D,distinct,sum(v==1 for v in c.values()),max(c.values()),g]
        counted=sum(first[x][1]**2/c[v] for x,v in enumerate(words))
        assert counted<=D*energy
        assert max(0,peak-1-2**N)**2<=g*counted<=g*D*energy
        for j in range(1,N+1):
            a=sum(min(l,len(v)) for v,_,_ in types(j).values())
            assert distinct<=1+2*3**j+a*3**(N-j)
        if s==1 or s==6:
            print(N,s,l,D,distinct,max(c.values()),"%.6f"%(g/D))
    return energy


def main():
    root=Path(__file__).resolve().parent
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=6)
    p.add_argument("--table",type=Path,default=root/"data/capped_words.csv")
    a=p.parse_args()
    assert 0<=a.through<=10
    info={}
    if a.table.exists():
        with a.table.open() as f:
            info={(int(v["N"]),int(v["scale"])):v for v in csv.DictReader(f)}
    print("Depth Scale Cap Sites Distinct Peak Mean")
    v=F(1)
    for n in range(a.through+1):
        v=check(n,info,v)
    if info:
        print("Summary table agrees through depth",a.through)
    print("Shifted intervals, stopped words and finite inequalities agree.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
