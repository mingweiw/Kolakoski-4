#!/usr/bin/env python3
"""All shortest classical supplements of the round-24 circle through length 1,001,871."""
from argparse import ArgumentParser
from pathlib import Path
import gzip
from collections import Counter

from verify_complexity import DATA,rows,compare
from verify_circle31 import (D,H,N0,N1,THRESH,TOP,CLASSES,STEPS,
                             chosen,options,bounds,zeros,check_hits)

PROFILE="length,smooth,prefix_missing,circle_and_prefix_missing,recovered,remaining_numerator,denominator"
GAIN="first_length,last_length,alone_W_start,with_circle_W_start,saved"


def short_gaps(gone):
    edges=bounds()
    info=[]
    needed=set()
    for _,p,s,m,a,b,g,w in chosen("appearance_codes.csv.gz","31,"):
        if m>=THRESH:continue
        ks=options(p,s)
        if gone.issuperset(ks):
            assert edges.isdisjoint(ks)
            needed.update(ks)
            info.append((p,s,m,a,b,g))
    first={k:(t,x) for _,k,t,x,w in chosen("first_hits.csv.gz","31,") if k in needed}
    assert len(info)==202 and len(needed)==210 and first.keys()==needed
    ans=[]
    for p,s,m,a,b,g in info:
        t,x,k=min((*first[z],z) for z in options(p,s))
        assert 3<=t<TOP and x<D
        ans.append((p,s,m,a,b,(a+1)*(b+1),g,k,t,x,x-g,x-g+1))
    return sorted(ans,key=lambda r:(r[2],r[0],r[1]))


def supplement(early):
    old=[list(map(int,r.values())) for r in rows(DATA/"supplement_steps.csv")]
    assert old[0][0]==445686 and old[-1][1]==N0-1
    for p,s,m,a,b,area,g,k,t,x,u,v in early:
        if u<=old[-1][2]:continue
        if m==old[-1][0]:old.pop()
        old[-1][1]=m-1
        old.append([m,THRESH-1,u,v,p,s])
    old[-1][1]=THRESH-1
    new=[list(map(int,r.values())) for r in rows(DATA/"circle31_steps.csv")]
    assert new[0][0]==THRESH and new[-1][1]==N1
    info=old+new
    for j,(m,n,u,v,p,s) in enumerate(info):
        assert m<=n and u+1==v
        if j:
            assert info[j-1][1]+1==m and info[j-1][2]<u
        if m<THRESH:assert n+v<=D
        else:assert m+u>D
    return info


def gains(info):
    def read(w,offset):
        r=[]
        for row in rows(DATA/"appearance.csv"):
            if row["word"]==w:
                x,y,z=(int(row[t]) for t in ("from_length","through_length","last_start"))
                if y>=info[0][0]:r.append((max(x,info[0][0]),y,z-offset))
        assert r[0][0]==info[0][0] and r[-1][1]==N1
        assert all(x[1]+1==y[0] for x,y in zip(r,r[1:]))
        return r
    alone=read("W",0)
    assert read("K",1)==alone
    out=[]
    for a,b,z in alone:
        for m,n,u,v,p,s in info:
            x,y=max(m,a),min(n,b)
            if x>y:continue
            assert z>=u and (not out or out[-1][1]+1==x)
            out.append((x,y,z,u,z-u))
    assert out[0][0]==445686 and out[-1][1]==N1 and out[-1][-1]==0
    print("Steps",len(info),"intersections",len(out))
    print("Strict saving on",sum(y-x+1 for x,y,z,u,w in out if w),"lengths")
    print("Largest saving",max(out,key=lambda t:t[-1]))
    print("Last strict improvement",max(t for t in out if t[-1]))
    return out


def profile():
    d=Counter()
    point=Counter()
    ref={int(r["length"]):r for r in rows(DATA/"coverage_profile.csv")
         if r["N"]=="33" and r["word"]=="K" and N0<=int(r["length"])<=N1}
    with gzip.open(DATA/"circle31_shared.csv.gz","rt") as f:
        assert next(f).strip()==CLASSES
        for line in f:
            p,s,m,a,b,area,g,k,t,x,u,v=map(int,line.split(","))
            assert s in (1,2) and area==(a+1)*(b+1)
            d[m]+=1
            d[m+a+1]-=1
            d[m+b+1]-=1
            d[m+a+b+2]+=1
            for n in ref:
                point[n]+=max(0,min(a,n-m)-max(0,n-m-b)+1)
    z=step=area=mass=0
    out=[]
    for i in range(min(d),max(d)+1):
        step+=d[i]
        z+=step
        assert z>=0
        area+=z
        mass+=i*z
        if i in ref:assert point[i]==z
    summary,=rows(DATA/"circle31_summary.csv")
    assert step==z==0 and area==int(summary["words"]) and mass==int(summary["total_length"])
    for n,r in sorted(ref.items()):
        a=int(r["missing"])
        b=point[n]
        assert 0<=b<=a and int(r["denominator"])==2*3**H
        out.append((n,int(r["smooth"]),a,b,a-b,b,2*3**H))
        if n in (THRESH,1000000,N1):print("Lengths",*out[-1])
    assert 1000000 in ref
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,default=DATA/"circle31_targets.csv.gz")
    p.add_argument("--binary",type=Path)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    total,gone=zeros(a.raw,None)
    assert total==3106783
    early=short_gaps(gone)
    steps=supplement(early)
    if a.binary:
        hits=[r for r in steps if N0<=r[0]<THRESH]
        assert len(hits)==1
        # Check the extra record and both extreme extensions.
        late=[r for r in early if r[:2]==tuple(hits[0][-2:])]
        last=late[0]
        assert last[10]==hits[0][2]
        check_hits(early,hits,(0,0,*last[:2]),a.binary,False)
    compare(DATA/"supplement_all.csv",STEPS,steps,a.write)
    compare(DATA/"supplement_gains.csv",GAIN,gains(steps),a.write)
    compare(DATA/"circle31_profile.csv",PROFILE,profile(),a.write)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
