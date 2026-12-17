#!/usr/bin/env python3
"""Canonical cells and W counts after stopping at min(n, length of C_N)."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from pathlib import Path
import csv
from verify import size
from verify_coverage import identify
from verify_squares import layers
from verify_observations import word_and_integral
from verify_complexity import DATA,rows,compare
from verify_renyi import hinges,spectrum
from predict import Predictor

COLUMNS="N,scale,n,j,split,multiplicity,words"
SUMMARY=("N,scale,n,sites,classes,distinct,unique,peak,pairs,"
         "reach_C_sites,reach_C_cells,canonical_pairs,absolute_error")


def read(path):
    out=defaultdict(dict)
    with path.open() as f:
        it=csv.reader(f)
        assert next(it)==COLUMNS.split(",")
        for r in it:
            N,s,n,j,b,m,u=map(int,r)
            assert 1<=s<=6 and n==(s*3**N)>>N
            assert 0<=j<=N and b in (0,1) and j+b<=N and m>=0 and u>0
            assert (j,b,m) not in out[N,s]
            out[N,s][j,b,m]=u
    return out


def direct(N,observed):
    D=size(N)
    ns=[s*3**N>>N for s in range(1,7)]
    w,_=word_and_integral(D+max(ns)+3*2**N)
    raw=[Counter() for _ in ns]
    for x in range(D):
        p=Predictor()
        l=0
        while l==0 or p.height<N or p.terminal!=1:
            p.push(w[x+l])
            l+=1
        assert (p.height,p.terminal)==(N,1)
        for n,c in zip(ns,raw):
            c[bytes(w[x:x+min(l,n)])]+=1
    for s,c in enumerate(raw,1):
        tab=Counter()
        for v,m in c.items():
            j,_,a,_=identify(v)
            tab[j-int(not a),int(not a),m]+=1
        assert tab=={k:u for k,u in observed[N,s].items() if k[2]}
    print("Actual strings at all six caps through depth",N,flush=True)


def independent(need):
    # If the cap n was reached before C_N, the mass class is just the
    # ordinary one. All smaller masses merge into classes of mass 1/D_N.
    query=sorted({s*3**N>>N for N,s in need})
    cap=int(list(rows(DATA/"strong_levels.csv"))[-1]["minimum"])+1
    query=[n for n in query if n<=cap]
    F=hinges("strong",query,0)
    G=hinges("single",query,0)
    out={}
    for N,s in need:
        n=(s*3**N)>>N
        if n>cap:
            assert s>=5
            # Reaching C_N at every site is verified separately by the
            # count of cells in the C_N row, and by the uncapped histogram.
            out[N,s]=Counter({(N,0):size(N)})
            continue
        a=spectrum(n,F[n],G[n])
        b=Counter()
        rest=size(N)
        for (j,e),m in a.items():
            if j>N or (j==N and e==1):
                continue
            assert j>=1 or e==1
            b[j+e-1,1-e]+=m
            rest-=m*(1<<(1-e))*3**(N-j)
        assert rest>=0
        if rest:
            b[N,0]=rest
        out[N,s]=b
    return out


def check(data,top,direct_to):
    observed=read(data)
    assert set(observed)=={(N,s) for N in range(top+1) for s in range(1,7)}
    for z in layers(15):
        assert max(identify(w)[0] for w in z)<=4
    for N in range(direct_to+1):
        direct(N,observed)
    expect=independent(observed)
    ref={int(r["depth"]):list(map(int,r["histogram"].split()))
         for r in rows(DATA/"stopping_counts.csv") if int(r["kind"])==2}
    arrival=[r for r in rows(DATA/"appearance.csv") if r["word"]=="W"]
    result=[]
    for N,s in sorted(observed):
        D=size(N)
        n=s*3**N>>N
        cells=Counter()
        number=distinct=unique=peak=pairs=sites=reach=cp=delta=0
        hist=Counter()
        for (j,b,m),u in observed[N,s].items():
            cells[j,b]+=u
            v=(1<<b)*3**(N-j-b)
            number+=u
            distinct+=u*(m>0)
            unique+=u*(m==1)
            peak=max(peak,m)
            pairs+=u*m*m
            sites+=u*m
            if j==N:
                reach+=m*u
            hist[m]+=u
            cp+=u*v*v
            delta+=u*abs(v-m)
        assert cells==expect[N,s], (N,s,cells,expect[N,s])
        assert sites==sum(c*(1<<b)*3**(N-j-b) for (j,b),c in cells.items())==D
        assert 0<distinct<=number<=D and delta%2==0
        assert pairs>=D and 0<=delta<=2*D
        if cells[N,0]==D:
            assert hist==Counter(dict(enumerate(ref[N]))), (N,s)
        if s==1 and N>=1:
            assert not cells[N,0]
        if cells[N,0]==0:
            # Same raw word at every start, including those very near the end.
            a=next(z for z in arrival if n<=int(z["through_length"]))
            assert n>=int(a["from_length"])
            assert (number==distinct)==(int(a["last_start"])<D)
        result.append((N,s,n,D,number,distinct,unique,peak,pairs,reach,cells[N,0],cp,delta))
        if s==1 and N>=18:
            print("Uncapped digits",N,n,"distinct",distinct,"of",number,
                  "mean %.8f, peak %d"%(pairs/D,peak),flush=True)
    return result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path)
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--through",type=int,default=28)
    p.add_argument("--direct",type=int)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    assert not a.write or a.raw
    path=a.out/"capped_hist.csv"
    direct_to=a.direct if a.direct is not None else (9 if a.extended else 6)
    assert 0<=direct_to<=a.through
    result=check(a.raw or path,a.through,direct_to)
    compare(a.out/"capped_words.csv",SUMMARY,result,a.write)
    if a.raw:
        if a.write:
            path.write_bytes(a.raw.read_bytes())
        else:
            assert path.read_bytes()==a.raw.read_bytes()
    print("Verified",len(result),"capped histograms.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
