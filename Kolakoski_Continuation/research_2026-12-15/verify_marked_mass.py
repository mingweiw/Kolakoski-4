#!/usr/bin/env python3
"""Exact counts and canonical mass histograms of windows marked at every site."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import csv
import gzip

from verify_complexity import DATA, rows, compare, extend
from verify_coverage import identify
from verify_squares import smooth
from verify_marked_first import collars
from verify_observations import word_and_integral
from verify_circle_census import circle, step, size, read, TABLE
from verify_renyi import metrics

HINGES = "family,steps,h,n,words,mass,minimum,maximum,below,lowmass,hinge"
COUNTS = "h,n,height,end,words"
RESULTS = ("h,n,words,mean_height,mean_end,collision,uniform_overlap,"
           "entropy_floor_1e12,deficit_floor_1e12,reverse_floor_1e12")
Q15 = Q(3,2)
N = 10**6


def sharp():
    for m in range(1,8):
        denoms=[]
        for z in product((1,2),repeat=m):
            u=bytes(z)
            if smooth(u):
                k,_,s,_=identify(u)
                denoms.append(3**k*(1+bool(s)))
        assert max(denoms) <= (18 if m<=6 else 54)
    v=bytes(map(int,"2212212"))
    assert identify(v)[::2]==(3,2)
    h,p=6,57
    a,b=1,6
    u=v
    for i in range(h):
        a=sum(u[:a])
        b=sum(u[:b])
        u=extend(u,1+(p>>i&1))
    w=u[a-1:b+1]
    assert (a,b,len(u),len(w))==(20,70,91,52)
    assert identify(w)[::2]==(h,2)
    W,S=word_and_integral(36000)
    x=3108
    assert W[x:x+7]==v
    for i in range(h):
        assert p>>i&1==1-x%2
        x=S[x]
    assert x==35412 and W[x:x+len(u)]==u
    assert W[35431:35483]==w
    print("Sharp factor 27 at W[35431:35483].")


def requests(through):
    c=collars(through)
    for r in rows(DATA/"marked_first.csv"):
        h,n=int(r["h"]),int(r["n"])
        if h>through:
            continue
        assert c[h]==int(r["collar"]) and n in (size(h),N)
        yield h,n,c[h],int(r["max_height"])


def classify(todo):
    # j counts steps after the initial pair for B, after the singleton for C.
    # The empty B-input has length zero and is handled separately.
    levels={g:list(rows(DATA/(name+"_levels.csv"))) for g,name in
            (("B","strong"),("C","single"))}
    result={}
    for h,n,c,H in todo:
        for g in "BC":
            for j in range(h,H):
                r=levels[g][j]
                lo,hi=int(r["minimum"]),int(r["maximum"])
                assert j==int(r["j"])
                if hi<=n-1:
                    m=(6 if g=="B" else 5)*size(j)-4*size(h)*2**(j-h)
                    z=(n-1)*(2<<j)-m
                    assert z>=0
                elif lo-2*c>=n-1:
                    z=0
                else:
                    z=None
                result[g,j,h,n]=z
        assert result["B",H-1,h,n]==0
    return result


def from_hist(g,j,h,n,items):
    tab={}
    for k,x,c in items:
        if k==j:
            assert x>0 and c>0 and x not in tab
            tab[x]=c
    assert tab
    mass=sum(x*t for x,t in tab.items())
    below=sum(t for x,t in tab.items() if x<n-1)
    lowmass=sum(t*x for x,t in tab.items() if x<n-1)
    return (g,j,h,n,sum(tab.values()),mass,min(tab),max(tab),below,lowmass,
            below*(n-1)-lowmass)


def hist(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        a=csv.reader(f)
        assert next(a)==["j","length","words"]
        for r in a:
            yield tuple(map(int,r))


def getcsv(path):
    with path.open() as f:
        a=csv.reader(f)
        assert next(a)==HINGES.split(",")
        for g,*r in a:
            yield (g,*map(int,r))


def read_hinges(root,known,out,write):
    need={key for key,z in known.items() if z is None}
    if root:
        million=list(getcsv(root/"million.csv"))
        assert len(million)==15
        assert million[0]==from_hist("C",30,0,N,hist(DATA/"single_hist.csv.gz"))
        values=million[1:]
        for g,j,h,n in sorted(need):
            if n!=N:
                values.append(from_hist(g,j,h,n,hist(root/(g.lower()+str(h)+".raw"))))
    else:
        values=list(getcsv(out/"marked_hinges.csv"))
    for z in values:
        g,j,h,n,t,m,a,b,r,u,d=z
        need.remove(z[:4])
        assert t==(2<<j)
        assert m==(6 if g=="B" else 5)*size(j)-4*size(h)*2**(j-h)
        assert 0<a<=b and 0<=r<=t
        assert a*r<=u<=min(n-2,b)*r
        assert max(a,n-1)*(t-r)<=m-u<=b*(t-r)
        assert r*(n-1)-u==d>=0
        assert (r==0)==(a>=n-1) and (r==t)==(b<n-1)
        known[z[:4]]=d
    assert not need
    compare(out/"marked_hinges.csv",HINGES,sorted(values),write)


def spectrum(h,n,F,G):
    # F[k],G[k] multiplied by 2^(h+k),2^(h+k+1), respectively.
    assert F[0]==(n-1)*2**h and F[-1]==0 and len(F)==len(G)+1
    x=[c-b for c,b in zip(G,F[1:])]
    y=[2*b-c for b,c in zip(F,G)]+[0]
    nodes=Counter({(h,1):size(h)-y[0]})
    for j,(u,v,w) in enumerate(zip(x,y,y[1:]),h+1):
        assert 0<=u<=v<=size(j-1) and w<=3*v
        nodes[j,0]=v-u
        nodes[j,1]=2*u+v-w
    assert all(z>=0 and z%2==0 for z in nodes.values())
    nodes=+nodes
    assert sum(nodes.values())==size(h)+F[0]+sum(F)
    rem=Q(1)
    for j,v in enumerate(y,h):
        rem-=Q(2*nodes[j,0]+nodes[j,1],size(j))
        assert rem==Q(v,size(j))
    return nodes


def physical(h,n,F,G,nodes):
    # Compare all the call functions with the length-tree hinges.
    f=[Q(v,2**(h+k))/Q15**h for k,v in enumerate(F)]
    g=[Q(v,2**(h+k+1))/Q15**h for k,v in enumerate(G)]
    law={(j-h,e):Q(z,3**j*2**e) for (j,e),z in nodes.items()}
    t=Q(n-1)/Q15**h
    assert f[0]==t and sum(law.values())==1
    vals={(3+e)*Q15**k:m for (k,e),m in law.items()}
    assert len(vals)==len(law) and sum(v*w for v,w in vals.items())==4+t
    def call(a):
        return sum(max(0,v-a)*z for v,z in vals.items())
    for k,(b,c) in enumerate(zip(f,g)):
        assert call(4*Q15**k)==b
        assert call(3*Q15**(k+1))==(b+c)/2
        assert sum(z for (j,_),z in law.items() if j>k)==(b-c)/Q15**k
        assert law.get((k+1,0),0)==2*(b-2*c+f[k+1])/(3*Q15**k)
    return f,g,law


def interpolation():
    # Hold the physical length ratio fixed while the tile scale changes.
    ratios=[Q(0),Q(1,8),Q(1,2),Q(1),Q(7,6),Q(9,4),Q(4)]
    old={}
    for h in range(6):
        bins={}
        for g in "BC":
            previous=[b""] if g=="B" else [b"\1",b"\2"]
            for k in range(7):
                words=previous
                for i in range(h):
                    words=[extend(u,c) for u in words for c in (1,2)]
                bins[g,k]=Counter(map(len,words))
                previous=[extend(u,c,True) for u in previous for c in (1,2)]
        for t in ratios:
            r=t*Q15**h
            f=[Q(0)]*7
            g=[Q(0)]*6
            collision=laplace=count=theta=Q(0)
            for n,prob in [(1+int(r),1+int(r)-r),(2+int(r),r-int(r))]:
                if not prob:
                    continue
                def sums(group,steps):
                    return [sum(m*max(0,n-1-x) for x,m in bins[group,k].items())
                            for k in range(steps)]
                F,G=sums("B",7),sums("C",6)
                nodes=spectrum(h,n,F,G)
                a,b,law=physical(h,n,F,G,nodes)
                for k,u in enumerate(a):
                    f[k]+=prob*u
                for k,u in enumerate(b):
                    g[k]+=prob*u
                count+=prob*Q(sum(nodes.values()),size(h))
                for (k,e),w in law.items():
                    collision+=prob*w*Q(2**(1-e),3**k)
                    laplace+=prob*w/(3+e)/Q15**k
                    theta+=prob*w*int(k>0)
            assert theta==sum(m*min(t,Q(x)/Q15**h) for x,m in bins["C",0].items())/2**(h+1)
            values=f+g+[count,collision,laplace,-theta]
            if h:
                assert all(a>=b for a,b in zip(values,old[t]))
            old[t]=values
    print("Compared 42 interpolated marked distributions at seven physical lengths.")


def direct(h,d,n):
    # A separate Euler circuit. Group actual address strings and use their
    # counts among the size(h+d) positions to recover each mass.
    cycle=bytes(circle(d,True))
    window=Counter()
    for phase in range(1<<h):
        raw=bytearray()
        for a in cycle:
            u,phase=step(h,phase,a)
            raw.extend(u)
        stop=len(raw)
        for a in cycle:
            u,phase=step(h,phase,a)
            raw.extend(u)
            if len(raw)>=stop+n:
                break
        assert len(raw)>=stop+n
        raw=bytes(raw)
        window.update(raw[i:i+n] for i in range(stop))
    assert sum(window.values())==size(h+d)
    key={size(h+d)//(3**j*2**e):(j,e)
         for j in range(h,h+d+1) for e in (0,1)}
    return Counter(key[v] for v in window.values())


def literal():
    # All stopping lengths up to 12 at four depths, including one-tile cases.
    for h in range(4):
        bins={}
        for g in "BC":
            previous=[b""] if g=="B" else [b"\1",b"\2"]
            for k in range(6):
                words=previous
                for i in range(h):
                    words=[extend(u,c) for u in words for c in (1,2)]
                bins[g,k]=list(map(len,words))
                previous=[extend(u,c,True) for u in previous for c in (1,2)]
        for n in range(1,13):
            def values(g,steps):
                return [sum(max(0,n-1-t) for t in bins[g,k]) for k in range(steps)]
            assert spectrum(h,n,values("B",6),values("C",5))==direct(h,5,n)
    print("Checked 48 short histograms including coincident end tiles.")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,help="directory of mixed tree runs")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    assert not a.write or a.raw
    sharp()
    interpolation()
    todo=list(requests(14))
    assert [r[:2] for r in todo]==([(h,size(h)) for h in range(1,12)]+
                                    [(h,N) for h in range(1,15)])
    known=classify(todo)
    read_hinges(a.raw,known,a.out,a.write)
    depths={r["h"]:r["d"] for r in read(TABLE)}
    small={1:34,2:346,3:4222,4:67502}
    plain=next(int(r["smooth"]) for r in rows(DATA/"complexity.csv") if int(r["n"])==N)
    records,summary=[],[]
    for h,n,_,H in todo:
        F=[(n-1)<<h]+[known["B",j,h,n] for j in range(h,H)]
        G=[known["C",j,h,n] for j in range(h,H)]
        nodes=spectrum(h,n,F,G)
        physical(h,n,F,G,nodes)
        m=sum(nodes.values())
        if n==N:
            assert m==plain+2**33*(Q15**h-1)
        elif h<=4:
            assert m==small[h]
            if a.extended or h<=3:
                assert nodes==direct(h,depths[h],n)
        summary.append((h,*metrics(n,nodes)))
        records.extend((h,n,j,e,t) for (j,e),t in sorted(nodes.items()))
        print(h,n,m,len(nodes),flush=True)
    compare(a.out/"marked_counts.csv",COUNTS,records,a.write)
    compare(a.out/"marked_mass.csv",RESULTS,summary,a.write)
    if a.extended:
        literal()
    print("Verified",len(summary),"counts,",len(records),"mass classes.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
