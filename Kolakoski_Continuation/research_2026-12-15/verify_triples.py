#!/usr/bin/env python3
"""Finite and tail checks for the three-copy problem in the smooth language."""
import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import csv
from fractions import Fraction as F
import gzip
from math import ceil, floor
from pathlib import Path

from interval_bounds import bounds
from triple_example import EXAMPLES, check_smooth, guarded
from verify_complexity import DATA, compare, log_bounds, rows


LO,HI = F("1.499984389662743"),F("1.500015600271525")
Y = F("6.663905")
EXP = 19487
N0 = 74438
INPUTS = [
    ("threes24","cases","lag,seed,phase,inside,first,mass,word"),
    ("raised24","lift","id,h,phase,inside,first"),
    ("length3","images","id,h,phase,a,b,a1,b1,a2,b2"),
    ("windows3","windows","id,h,phase,left,singleton,pair")
]


@dataclass(frozen=True)
class Search:
    lag: int
    lower: F
    ratio: F
    nodes: tuple

    @property
    def last(self):
        return 23+len(self.nodes)

    def path(self, suffix):
        prefix="triple" if self.lag==1024 else f"triple{self.lag}"
        return DATA/f"{prefix}_{suffix}"


FIRST=Search(1024,F("1007.191875"),F("151.14"),
             (5880,2864,1364,576,312,160,124,64,12,8))
LONG=Search(1536,F("1513.405563"),F("227.10"),
            (40480,20436,10084,5004,2472,1320,620,236,108,48,20,8))


def read(args, search=FIRST):
    for raw,tag,header in INPUTS:
        path=search.path(f"{tag}.csv.gz")
        if args.raw:
            buf=(args.raw/(raw+".csv")).read_bytes()
            if args.write:
                path.write_bytes(gzip.compress(buf,compresslevel=6,mtime=0))
            assert buf==gzip.decompress(path.read_bytes())
        with gzip.open(path,"rt") as stream:
            assert next(stream).strip()==header
            yield list(csv.reader(stream))


def histogram():
    maximum=[0]*31
    for file in ("strong","single"):
        count=Counter()
        with gzip.open(DATA/f"{file}_hist.csv.gz","rt") as stream:
            assert next(stream).strip()=="j,length,words"
            for r in csv.reader(stream):
                j,n,c=map(int,r)
                if j<=30:
                    count[j]+=c
                    maximum[j]=max(maximum[j],n)
        for j in range(31):
            assert count[j]==2<<j
    assert sorted(maximum)==maximum
    assert (maximum[23],maximum[-1])==(N0-1,1272567)
    assert all(n<=Y*HI**j for j,n in enumerate(maximum))
    return maximum


def tail(maximum,search):
    X,R=search.lower,search.ratio
    m=maximum[30]+6
    v,=bounds({0:{m:(1,m,m)}},True)
    assert v[-1]==1278209429659
    assert F(v[-1],10**6)/HI**30<=Y
    assert floor(Y*HI**33)==4314091
    # Positive-prefix charge at height 17. Each step adds
    # 990*3^17 - 1000*2^17*length. The largest surviving score is M.
    row,=(r for r in rows(DATA/"image_charge.csv") if r["k"]=="17" and r["slope"]=="990")
    k,d,t,z,vis,pos,M,longest=map(int,row.values())
    assert (k,d,t,z,vis,pos,M,longest)==(17,11,990,65536,781031961,763891510,532729814330,1015)
    m=search.lag+2
    low=ceil(F(m*t*3**k-M,1000*2**k))
    v,=bounds({k:{m:(1,low,m*2**k)}},True,k)
    assert F(v[-2],10**6)==X and X/Y>R
    lo,_=log_bounds(LO)
    _,hi=log_bounds(HI)
    assert (EXP-1)*hi<EXP*lo
    print("17-step minimum >=",low,"all later lower",v[-2],"per million")
    print("p >",R,"n^((19487-1)/19487) for lag >=",m,", n >=",N0)


def driver_audit(src,search,raw,write):
    # The first enumeration is ordered by batches. Check a second prefix
    # traversal against the number of smooth inputs at every even lag.
    path=search.path("audit.csv")
    if raw:
        buf=(raw/"driver.audit").read_bytes()
        if write:
            path.write_bytes(buf)
        assert path.read_bytes()==buf
    strong=Counter({0:1})
    with gzip.open(DATA/"strong_hist.csv.gz","rt") as f:
        next(f)
        for j,n,c in csv.reader(f):
            if int(n)<=search.lag+1:
                strong[int(n)]+=int(c)
    sizes=[]
    words=right=1
    for n in range(search.lag+2):
        sizes.append(words)
        words,right=words+right,right+strong[n]
    counts=Counter(int(r[0]) for r in src)
    d=0
    for row in rows(path):
        assert list(row)==["lag","words","equal_ends"]+[f"triples{j}" for j in range(10,25)]
        d+=2
        n,w,a,*v=map(int,row.values())
        assert d==n and sizes[d+1]==w and 0<a<=w
        assert all(0<=t<=2*s for s,t in zip(v,v[1:]))
        assert counts[d]==v[-1]
    assert d==search.lag
    print("Audited all",d//2,"driver sizes and counts.")


def case_table(src,search=FIRST):
    mass=Counter()
    unique=set()
    drivers=set()
    t=[None]
    for row in src:
        d,x,phi,c,f,m=map(int,row[:6])
        w=row[6].encode("ascii")
        assert set(w)=={49,50} and len(w)==d+1
        assert x+48==w[0]==w[f]==w[d] and not (d%2 or f%2)
        assert 0<f<d<=search.lag and c==1 and 0<=phi<1<<22
        h,e=check_smooth(w)
        assert h<=24 and m*2**e==2*3**(24-h)
        assert (w,phi) not in unique
        unique.add((w,phi))
        drivers.add(w)
        mass[d]+=4*m
        other=99-w[0]
        two=w[1]==w[f+1]==other
        if two:
            try:
                check_smooth(w+bytes([other]))
            except ValueError:
                two=False
        t.append((w,f,phi,two))
    count=0
    for r in rows(DATA/"returns.csv"):
        if int(r["h"])!=24:
            continue
        count+=1
        assert int(r["lag"])==2*count
        assert mass[2*count]==int(r["cut_return"])-int(r["cut_first"])
    assert count==512 and sum(d<=1024 for d in mass)==242
    sizes=len(mass),len(drivers),len(unique),sum(r[3] for r in t[1:])
    assert sizes==((242,2348,5880,1640) if search==FIRST else (498,15920,40480,11644))
    assert min(mass)==292
    print("All 512 earlier masses agree,",len(mass),"lags with triples,",len(unique),"pairs.")
    return t


def literal(seed,h,phi):
    for b in (1,2):
        w=bytes([seed,99-seed])[:b]
        left=0
        for j in range(h):
            color=((phi>>j)&1)^(left&1)
            left+=1+w.count(b"2",0,left)
            w=guarded(w,color)
        if b==1:
            ref=left
            single=len(w)
        else:
            assert ref==left
    return left,single,len(w)


def candidates(t,lift,images,windows,ext,search=FIRST):
    assert len(lift)==len(images)==sum(search.nodes) and len(windows)==2*len(images)
    todo={(i,24,phi):None for i,(_,_,phi,_) in enumerate(t[1:],1)}
    count=Counter()
    odd=Counter()
    chosen=set()
    out=[]
    for j,(hit,g) in enumerate(zip(lift,images)):
        i,h,phi,a,b,a1,b1,a2,b2=map(int,g)
        w,f,z,two=t[i]
        assert tuple(map(int,hit))==(i,h,phi,1,f)
        assert 24<=h<=search.last and 0<=phi<1<<(h-2) and phi%(1<<22)==z
        assert a>0 and b>0 and a<=a1<=2*a and b<=b1<=2*b
        assert a1<=a2<=2*a1 and b1<=b2<=2*b1
        assert not ((a|b|a1|b1)&1)
        prev=todo.pop((i,h,phi))
        if h>24:
            assert prev==(a,b,a1,b1)
        if h==search.last:
            odd[a2%2+b2%2]+=1
            assert (a2|b2)&1
        count[h]+=1
        for c in range(2):
            p=phi+(c<<(h-2))
            s,r=(a2,b2) if c==0 else (3*a1-a2,3*b1-b2)
            if ((s|r)&1)==0:
                assert (i,h+1,p) not in todo
                todo[i,h+1,p]=(a1,b1,s,r)
            i0,h0,p0,x,n,m=map(int,windows[2*j+c])
            assert (i0,h0,p0)==(i,h,p) and 0<x<n<m
            if ext and (h,c) not in chosen:
                assert literal(w[0],h,p)==(x,n,m)
                chosen.add((h,c))
            out.append((s+r,m if two else n,s,r,i,h,p,x,int(two)))
    assert odd==({1:6,2:2} if search==FIRST else {1:8})
    assert not todo and tuple(count[h] for h in range(24,search.last+1))==search.nodes
    assert len(set(out))==len(out)
    print("Both lift methods agree at",len(lift),"nodes,",len(out),"length cases.")
    return out

def decade(k,R):
    # Compute floor(EXP*log10(R/k)) with integer comparisons only.
    q=(R/k)**EXP
    a=q.numerator//q.denominator
    e=a.bit_length()*30103//100000
    while a<10**e:
        e-=1
    while a>=10**(e+1):
        e+=1
    assert 10**e<q<10**(e+1)
    return e


def collect(t,out,maximum,write,search):
    X,R=search.lower,search.ratio
    by_h=[]
    for h in range(24,search.last+1):
        g=[r for r in out if r[5]==h]
        least=min(g,key=lambda r:F(r[0],r[1]))
        top=max(r[1] for r in g)
        assert top<=floor(Y*HI**h)
        by_h.append((h,len(g),min(r[0] for r in g),top,*least[:2]))
    compare(search.path("spans.csv"),"j,cases,min_span,max_length,span_best,length_best",by_h,write)
    best=N0-1
    records=[]
    caps=maximum+[floor(Y*HI**j) for j in range(31,search.last+1)]
    exact=0
    # For every n in this record, a smaller span would require outer
    # lag above the search limit. Such a lag has span at least X*LO^j.
    for span,n,s,r,i,h,p,x,two in sorted(out,key=lambda v:(v[0],-v[1])):
        if n<=best:
            continue
        cut=best+1
        for a,cap in enumerate(caps):
            if span>X*LO**a:
                cut=max(cut,cap+1)
        if cut<=n:
            exact+=n-cut+1
        else:
            cut=0
        records.append((best+1,n,span,s,r,i,h,p,x,two,cut))
        best=n
    assert (len(records),best)==((76,3656792) if search==FIRST else (95,9312237))
    print("Exact for",exact,"of",best-N0+1,"lengths in",len(records),"records")
    compare(search.path("records.csv"),"from_n,to_n,span,gap1,gap2,id,j,phase,left,pair,exact_from",records,write)
    # For a fixed gap pair keep only the largest possible length.
    table=defaultdict(int)
    for span,n,s,r,*_ in out:
        if n>=N0 and R.denominator*span<=R.numerator*n:
            table[s,r]=max(table[s,r],n)
    by_gap=sorted((s+r,s,r,m) for (s,r),m in table.items())
    assert all(table[r,s]==m for _,s,r,m in by_gap)
    compare(search.path("gaps.csv"),"span,gap1,gap2,max_n",by_gap,write)
    limits=[]
    ratios=(46,47,50,55,58,59,60,70,80,90,100,110,120,130,139,140,143,145,146,149,150,151)
    if search==LONG:
        ratios+=(152,155,160,165,170,175,180,185,190,195,200,210,220,225,226)
    for k in ratios:
        feasible=[r for r in out if r[1]>=N0 and r[0]<=k*r[1]]
        best=max(feasible,key=lambda r:r[1]) if feasible else (0,)*9
        span,n,s,r,i,h,p,x,two=best
        gaps={(r[2],r[3]) for r in feasible}
        spans={s+r for s,r in gaps}
        e=decade(k,R)
        assert 10**e>=max(N0,n)
        limits.append((k,e,len(feasible),len(gaps),len(spans),n,span,s,r,i,h,p))
        if k in EXAMPLES:
            w,f,_,_=t[i]
            assert (w+bytes([99-w[0]])*two).decode()==EXAMPLES[k][0]
            assert (p,h,f,len(w)-1,n,s,span)==EXAMPLES[k][1:]
        print(f"k={k} through 10^{e} with {len(spans)} spans, last n={n} at {span}")
    compare(search.path("limits.csv"),"k,exponent,cases,gaps,spans,last_n,span,gap1,gap2,id,j,phase",limits,write)
    assert min(F(r[0],r[3]) for r in by_gap)==F(4919783,105228)
    last=max(r[3] for r in by_gap)
    assert (last,exact)==((1070159,2674033) if search==FIRST else (5222188,8799357))
    print("Last n with p <=",R,"*n in search",last)
    if search==LONG:
        earlier=[list(map(int,r.values())) for r in rows(FIRST.path("limits.csv"))]
        for before,after in zip(earlier,limits):
            assert before[0]==after[0] and before[1]<after[1]
            assert before[2:]==list(after[2:])
        prior=[tuple(map(int,r.values())) for r in rows(FIRST.path("gaps.csv"))]
        low=[r for r in by_gap if 100*r[0]<=15114*r[3]]
        assert low==prior
        print("Earlier ratio tests and gap pairs agree.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,help="directory of uncompressed C++ outputs")
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true",help="integrate samples with both guards at every height")
    p.add_argument("--long",action="store_true",help="use all outer lags through 1536")
    a=p.parse_args()
    search=LONG if a.long else FIRST
    src,lift,images,windows=read(a,search)
    if a.long:
        driver_audit(src,search,a.raw,a.write)
        for raw,tag,header in INPUTS:
            name=f"{tag}.csv.gz"
            with gzip.open(FIRST.path(name),"rb") as old, gzip.open(LONG.path(name),"rb") as new:
                prefix=old.read()
                assert prefix==new.read(len(prefix))
    t=case_table(src,search)
    out=candidates(t,lift,images,windows,a.extended,search)
    del src,lift,images,windows
    maximum=histogram()
    tail(maximum,search)
    collect(t,out,maximum,a.write,search)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
