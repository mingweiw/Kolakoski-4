#!/usr/bin/env python3
"""Check both gap censuses and extract the exact large spacings."""
from argparse import ArgumentParser
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
from verify_complexity import rows,compare,DATA,extend
from verify_coverage import realize,identify
from verify_spacing import counts

BANNER="lag,words,"+",".join(f"h{i}" for i in range(16,25))+",max_h,ties"
HITS="lag,height,phase,seed,offset,through,distances"
MEDALS="h,cutoff,count,minimum,lag,ties,from_lag,tail_min,exact,driver"


@lru_cache(maxsize=None)
def step(h,c,p):
    if not h:
        return 1,0
    i=p&1
    x,q=step(h-1,i,p>>1)
    if c:
        y,q=step(h-1,i,q)
        x+=y
    return x,2*q+1-i


def word(coordinates):
    d,h,f,s,i=coordinates
    v,g=realize(h,f,s,True,True)
    w=v[i:i+d+1]
    assert len(w)==d+1 and w[0]==w[-1]==2
    assert identify(w)==(h,f,s,g-i)
    return w[:-1]


def check_distance(v,h,m):
    # Integrate literally down to the last 16 levels. Evaluate the
    # remaining expansion with unshifted bits and a short dictionary.
    k=min(16,h)
    for j in range(h-k):
        assert len(v)%2==0
        v=extend(v,2)
    assert len(v)%2==0
    phase=(1<<k)-1
    n=0
    for c in v:
        length,phase=step(k,c-1,phase)
        n+=length
    assert phase==(1<<k)-1 and n==m,(h,n,m,phase)


def read_sweep(path,through):
    table={}
    for r in rows(path):
        assert ",".join(r)==BANNER
        d,n,*a=map(int,r.values())
        assert d==2*len(table)
        best,ties=a[-2:]
        p=a[:-2]
        assert n>=p[0]>=0 and all(x>=y>=0 for x,y in zip(p,p[1:]))
        assert (best==0 and ties==0 and p[0]==0) or (
            best>=16 and 1<=ties<=p[min(best,24)-16])
        if 16<=best<=24:
            assert p[best-16]==ties
            assert best==24 or p[best+1-16]==0
        table[d]=(n,p,best,ties)
    cap=max(table)
    assert cap>=through
    full=counts(cap+1)
    for d,(n,p,h,k) in table.items():
        assert n==full[d+1],(d,n,full[d+1])
    highest=max(int(r["height"]) for r in rows(DATA/"height_counts.csv")
                if int(r["minimum"])<=cap+1)
    print(f"Full word counts agree at {len(table)} lengths. Required height {highest}.")
    return table


def read_matches(path,table,sample=False):
    pool=defaultdict(list)
    maximizers=defaultdict(list)
    counts=Counter()
    seen=set()
    for r in rows(path):
        assert ",".join(r)==HITS
        d,h,f,s,i,H=map(int,list(r.values())[:6])
        coord=(d,h,f,s,i)
        assert d in table and 24<=H<48 and coord not in seen and 0<=f<2<<h and f%2==0
        assert 0<=s<=2 and i>=0 and d>0
        seen.add(coord)
        count=table[d]
        assert H<=count[2]
        values=list(map(int,r["distances"].split()))
        assert len(values)==H-23
        assert values[-1]%2==1 and all(n%2==0 for n in values[:-1])
        assert all(4*x<=3*y<=5*x+2 for x,y in zip(values,values[1:]))
        if sample and counts[d]==0 and (d%128==0 or H>=34):
            word(coord)
        for j,n in enumerate(values,24):
            pool[j].append((n,coord))
        counts[d]+=1
        if H==count[2]:
            maximizers[d].append(coord)
    for d,(n,p,h,t) in table.items():
        assert counts[d]==p[-1] and (h<24 or len(maximizers[d])==t)
    if not pool:
        return pool,maximizers
    print(f"{len(seen):,} drivers with 24 or more matching colors. Longest match {max(pool)}.")
    return pool,maximizers


def crosscheck(table,maximizers,cut):
    ref=list(rows(DATA/"initial_spacing.csv"))
    a=0
    for r in ref:
        d=int(r["lag"])
        if d>cut:
            break
        n,p,h,t=table[d]
        assert n==2*int(r["starts2"]) and p[1]==int(r["deep"])
        if int(r["max_h"])>=16:
            assert h==int(r["max_h"]) and t==int(r["ties"]),(d,h,t)
        else:
            assert not h
        if h>=24:
            best=sorted(word(coord) for coord in maximizers[d])
            code=0
            for u in best:
                b=0
                for x in u[-24:]:
                    b=2*b+(x-1)
                code=(1000000007*code+b)%(1<<64)
            assert code==int(r["hash"]) and "".join(map(str,best[0]))==r["driver"]
            a+=len(best)
    print(f"Matched the prefix search through {d if d<=cut else cut}, including {a} high witnesses.")


def results(cap,pool,extended):
    from verify_distance import inputs,lower
    const=inputs()
    for h,items in sorted(pool.items()):
        best=min(n for n,_ in items)
        winners=[c for n,c in items if n==best]
        d=min(c[0] for c in winners)
        limit=lower(cap+2,h,const)
        assert winners and d==min(c[0] for n,c in items)
        selected=sorted((word(c),c) for c in winners)
        v=selected[0][0]
        if extended:
            for u,_ in selected:
                check_distance(u,h,best)
        yield h,cap,len(items),best,d,len(winners),cap+2,limit,int(best<limit),"".join(map(str,v))


def refine():
    # Sufficient for producing the joint bounds in verify_distance.
    table={int(r["lag"]):int(r["max_h"]) for r in rows(DATA/"spacing_boxes.csv")}
    records={int(r["h"]):r for r in rows(DATA/"spacing_large.csv")}
    assert max(table)>=2048 and max(records)==max(table.values())
    return table,records


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    p.add_argument("--sweep",type=Path,default=DATA/"spacing_boxes.csv")
    p.add_argument("--hits",type=Path,default=DATA/"spacing_hits.csv")
    p.add_argument("--out",type=Path,default=DATA/"spacing_large.csv")
    a=p.parse_args()
    table=read_sweep(a.sweep,512)
    cap=max(table)
    pool,best=read_matches(a.hits,table,a.extended)
    crosscheck(table,best,cap)
    output=list(results(cap,pool,a.extended))
    old={int(r["h"]):r for r in rows(DATA/"spacing_distance.csv")}
    for r in output:
        h,_,n,m,d,k,_,L,b,w=r
        if h<=27:
            t=old[h]
            assert (m,d,k,w)==(int(t["minimum"]),int(t["lag"]),int(t["ties"]),t["driver"])
            assert int(t["count"])==sum(c[0]<=512 for z,c in pool[h])
        print(f"h={h} count={n} best={m} lag={d} ties={k} tail>={L} exact={b}",flush=True)
    compare(a.out,MEDALS,output,a.write)


if __name__=="__main__":
    main()
