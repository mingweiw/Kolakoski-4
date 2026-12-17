#!/usr/bin/env python3
"""Audit the short height-31 classes and request the necessary circle keys."""
from argparse import ArgumentParser
from collections import Counter
from pathlib import Path
import gzip

from verify_complexity import rows, DATA
from verify_circle30 import chosen
from verify_coverage import realize, identify

LAST=671499
HEAD="height,phase,seed,minimum,margin"
THRESH=668429


def literals(source,gap=1):
    with source.open() as f:
        assert next(f).strip()==HEAD
        for j,line in enumerate(f):
            if j%gap:continue
            h,p,s,m,g=map(int,line.split(","))
            w,r=realize(h,p,s,False,False)
            assert (len(w),r)==(m,g)
            assert identify(w)==(h,p,s,g)


def reference(last):
    a=Counter()
    for j,m,n in chosen("strong_hist.csv.gz","29,"):
        if m+2<=last:
            a[m+2,0]=a[m+2,2]=2*n
    s=next(int(r["minimum"]) for r in rows(DATA/"single_levels.csv") if r["j"]=="30")
    assert s+2>last
    b=set()
    for h,p,s,m,x,y,g,w in chosen("appearance_codes.csv.gz","31,"):
        if m<THRESH:b.add((p,s,m,g))
    assert len(b)==7552
    return a,b


def short(path):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as f:
        assert next(f).strip()==HEAD
        for line in f:
            h,p,s,m,g=map(int,line.split(","))
            assert h==31 and not p&1 and 0<=p<1<<32 and s in (0,2)
            assert 0<=g<m
            yield p,s,m,g


def audit(path,last,extended,targets):
    obs=Counter()
    ref,b=reference(last)
    check=[]
    seen=set()
    for j,(p,s,m,g) in enumerate(short(path)):
        assert m<=last
        item=p+int(s==2)
        assert item not in seen
        seen.add(item)
        obs[m,s]+=1
        if m<THRESH:b.remove((p,s,m,g))
        if extended and j%150001==0:check.append((p,s,m,g))
    assert not b and ref==obs
    print("Verified",len(seen),"short classes at",len(obs)//2,"lengths and all 7552 earlier records.")
    print("Minimum",min(obs)[0],"maximum",max(obs)[0])
    if targets:
        # At an empty terminal both digits suffice, at a 2 only the odd key.
        # Merge their union with the original set of first-hit requests.
        add=[k+1 for k in seen if not k&1]
        seen.update(add)
        old=0
        for _,k,*_ in chosen("first_hits.csv.gz","31,"):
            seen.add(k)
            old+=1
        assert old==542050
        with targets.open("w") as f:
            f.write("height,key\n")
            for k in sorted(seen):f.write(f"31,{k}\n")
        print("Requested",len(seen),"distinct keys, including",old,"from the first-hit archive.")
    for p,s,m,g in check:
        w,r=realize(31,p,s,False,False)
        assert (len(w),r)==(m,g)
        assert identify(w)==(31,p,s,g)
    if extended:print("Literal inverses and derivatives checked on",len(check),"large words.")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,default=DATA/"minima31.csv.gz")
    p.add_argument("--last",type=int,default=LAST)
    p.add_argument("--targets",type=Path)
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    assert THRESH-1<=a.last<747983
    audit(a.raw,a.last,a.extended,a.targets)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O")
    main()
