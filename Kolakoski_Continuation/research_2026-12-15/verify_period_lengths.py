#!/usr/bin/env python3
"""Check smooth period maxima, lift the exceptional cases, and locate optima."""
import argparse
from collections import defaultdict
from fractions import Fraction as F
from gzip import open as gzopen
from pathlib import Path
from subprocess import run

from early_cuts import Sums
from verify_complexity import DATA, compare, log_bounds, rows
from verify_coverage import complexity, identify
from verify_squares import smooth, extend

PATHS="level,states,least,greatest,best_lag,best_match,last_half,last_match,even_continuing"
HITS="lag,max_match,root_id,h,phase,seed,left_gap,driver,cut,first_W"
BEST="lag,max_match,attaining,first_W,first_K,last_W"
TR=bytes.maketrans(b"\1\2",b"\2\1")
DIG=bytes.maketrans(b"\1\2",b"12")
P1=bytes.maketrans(b"\1\2",b"\0\1")
P2=bytes.maketrans(b"\1\2",b"\0\2")


def read_roots(raw):
    for line in raw.splitlines():
        w,n=line.split()
        assert w.startswith(b"1") and not w.strip(b"12")
        yield w.translate(bytes.maketrans(b"12",b"\1\2")),int(n)


def factor(w,n):
    return (w*(1+(len(w)+n-1)//len(w)))[:len(w)+n]


def include(table,w,n):
    p=len(w)
    if p not in table or n>table[p][0]:
        table[p]=(n,set())
    if n==table[p][0]:
        table[p][1].update((w,w.translate(TR)))


def direct(path,extended):
    a=list(rows(path/"period_lengths.csv"))
    N=len(a)
    assert N in (256,512,1024)
    peaks={}
    with gzopen(path/"period_peaks.txt.gz","rb") as f:
        raw=f.read()
    roots=list(read_roots(raw))
    assert len(roots)==len(set(w for w,n in roots))
    for w,n in roots:
        if extended or len(w)<=55:
            assert smooth(factor(w,n)) and not smooth(factor(w,n+1))
        include(peaks,w,n)
    assert len(roots)*2==sum(len(z) for n,z in peaks.values())
    assert sorted(peaks)==list(range(1,N+1))
    nn=complexity(DATA,range(1,N+1))
    short=list(rows(DATA/"short_periods.csv"))
    for j,r in enumerate(a,1):
        m,words=peaks[j]
        assert j==int(r["lag"]) and nn[j]==int(r["roots"])
        assert m==int(r["max_match"]) and len(words)==int(r["attaining"])
        assert min(words).translate(DIG).decode()==r["root"]
        if j<=55:
            assert all(r[k]==v for k,v in short[j-1].items())
        else:
            assert r["squares"]==r["overlaps"]=="0"
        if j>=28:
            assert 57*m<=32*j and (57*m==32*j)==(j==57)
        if 154<=j<=256 and not j%2:
            assert (20*(m+6)>7*j)==(j==180)
    print("Direct search through",N,"agrees with the complexity histogram and short table.")
    return peaks,raw


def integrate(w):
    # One integration with color 1 at the first letter. The displacement is even.
    p=len(w)
    assert not p%2
    z=bytearray(b"\1\0\2\0"*(p//2))
    z[1::4]=w[::2].translate(P1)
    z[3::4]=w[1::2].translate(P2)
    x=bytes(z).replace(b"\0",b"")
    assert x[-1]==2 and len(x)==p+w.count(2)
    return x[-1:]+x[:-1]


def lifts(path,peaks,extended,write):
    states={}
    raw=(path/"exception180.txt").read_bytes()
    for w,n in read_roots(raw):
        assert len(w)==180 and n>=58 and w not in states
        if extended:
            assert n==extend(w)
        states[w]=states[w.translate(TR)]=n
    assert len(states)==972
    report=[]
    high={}
    for i in range(12):
        if not states:
            break
        nxt={}
        top=max((F(n,len(w)),len(w),n) for w,n in states.items())
        last=max(((len(w),n) for w,n in states.items() if len(w)<=2*n),default=(0,0))
        live=0
        for w,n in states.items():
            p=len(w)
            assert 0<n<p and 57*n<32*p
            if 100*n>=41*p:
                include(high,w,n)
            if p%2 or 20*(n+6)<=7*p:
                continue
            live+=1
            x=integrate(w)
            b=2+n+w[:n].count(2)
            if extended and w[0]==1:
                # Literal run expansion with one guard added on either side.
                y=bytearray([2])
                for j,a in enumerate(w+w[:n]):
                    y.extend(bytes([1+j%2])*a)
                y.append(1+(n%2))
                assert y==x+x[:b] and y[:b]==y[len(x):]
            for u in (x,x.translate(TR)):
                nxt[u]=max(nxt.get(u,0),b)
        lengths=list(map(len,states))
        report.append((i,len(states),min(lengths),max(lengths),*top[1:],*last,live))
        states=nxt
    assert not states and len(report)==11 and report[-1][3]==10389
    assert max((p,m) for p,(m,_) in high.items() if 2*m>=p)==(4633,2513)
    assert max((F(m,p),p,m) for p,(m,_) in high.items())==(F(2510,4619),4619,2510)
    compare(path/"period_lifts.csv",PATHS,report,write)
    N=max(peaks)
    assert {p:r for p,r in high.items() if p<=N}=={
        p:r for p,r in peaks.items() if p>256 and 100*r[0]>=41*p or p==180}
    peaks.update(high)
    print("Stopped after",len(report),"rows of lifts.",len(high),"exceptional lags at or above 41%.")
    return raw


def compact(path):
    # Only the small h=12 slope search is needed for the 10^31 cutoff.
    q=F(3,2)
    table=list(rows(path/"small_cuts.csv"))
    a,b,c=F(719,480),F(721,480),F(4291,480)
    sample=next(r for r in rows(DATA/"slope_summary.csv") if r["h"]=="12")
    assert int(sample["q"])==240 and int(sample["max_charge"])==4291
    d={(int(r["h"]),int(r["n"])):(int(r["minimum"]),int(r["maximum"]))
       for r in table}
    for h in range(13):
        for m in range(28,56):
            x,y=d[h,m]
            if m>=37:
                assert x>=F(".925")*m*q**h
            assert y<=F("1.094")*m*q**h
    assert c/(a-1)<F(".005")*100*q**12
    assert c/(b-1)<F(".006")*53*q**12
    assert F(".92")*100*q**12*a**158>10**31
    assert 13*F(".92")*a**158>7*F("1.1")*b**158
    print("Compact check through 10^31 uses heights through 12.")


def estimates(path):
    a=list(rows(path/"interval_bounds.csv"))
    assert [int(r["n"]) for r in a]==list(range(1,56))
    for r in a:
        n=int(r["n"])
        if n>=37:
            assert int(r["lower_x1e6"])>=900000*n
        if n>=28:
            assert int(r["upper_x1e6"])<=1114000*n
    assert 13*900*2 > 3*7*1114
    lower,_=log_bounds(F("1.499984389662743"))
    _,upper=log_bounds(F("1.500015600271525"))
    assert lower>F(".999948")*upper
    for e,c in [(140,41),(700,45),(1500,50)]:
        # (60 / (100-c)) > 10^(52 e / 10^6), checked with integers.
        r=F(52*e,10**6)
        assert 60**r.denominator>(100-c)**r.denominator*10**r.numerator
    print("Checked growth constants and all three finite cutoffs by rational arithmetic.")


def emit(path,peaks,binary,word_index,write):
    # For each optimal period word, request its first possible terminal cut.
    codes={}
    for p,(n,words) in sorted(peaks.items()):
        for i,w in enumerate(sorted(words),1):
            v=factor(w,n)
            codes[p,n,i]=identify(v)
    if binary:
        text="".join(" ".join(map(str,vals))+"\n" for vals in codes.values())
        result=run([binary,str(1<<29)],input=text,text=True,check=True,
                   capture_output=True).stdout.splitlines()
        hits=[(*k,*c,*map(int,s.split())) for (k,c),s in zip(codes.items(),result)]
        assert len(hits)==len(result)==len(codes)
        compare(path/"period_hits.csv",HITS,hits,write)
    else:
        assert not write
        hits=[tuple(map(int,r.values())) for r in rows(path/"period_hits.csv")]
    assert len(hits)==len(codes)
    w=Sums()
    w.generate(1<<21)
    prefix=bytes(w.letters[:1<<21])
    ranges=defaultdict(list)
    req=[]
    seq=[]
    order={p:sorted(words) for p,(n,words) in peaks.items()}
    for r,(k,c) in zip(hits,codes.items()):
        assert r[:3]==k and r[3:7]==c
        p,n,i=k
        j,cut,a=r[7:]
        assert j>=0 and cut==a+c[3] and a>=0
        v=factor(order[p][i-1],n)
        ranges[p].append(a)
        if word_index:
            req.append(f"digits {a} {p+n}\n")
            seq.append(v.translate(DIG))
        if a+len(v)<=len(prefix) and (p<=55 or i==1):
            assert prefix.find(v)==a
    if word_index:
        got=run([word_index,"--depth","16","batch"],input="".join(req).encode(),
                capture_output=True,check=True,cwd=DATA.parent).stdout.splitlines()
        assert got==seq
        print("Independently read",sum(map(len,got)),"digits at",len(got),"starts.")
    summary=[]
    for p,items in sorted(ranges.items()):
        n,words=peaks[p]
        assert len(items)==len(words)==len(set(items))
        K=b"\1"+prefix[:p+n-1]
        assert len(K)==p+n
        f=0 if K[:n]==K[p:] else min(items)+1
        summary.append((p,n,len(items),min(items),f,max(items)))
    compare(path/"period_optima.csv",BEST,summary,write)
    half=[r for r in summary if 2*r[1]>=r[0]]
    compare(path/"three_halves.csv",BEST,half,write)
    assert max((F(n,p),p,n) for p,n,*_ in half if p>=28)==(F(32,57),57,32)
    assert len(half)==75 and half[-1][:5]==(4633,2513,4,2696406246,2696406247)
    print(len(half),"lags at or above half. Last",half[-1])
    print(len(summary),"lags with",len(hits),"attainers. Last origin",max(r[-1] for r in summary))
    print("Last pairs for each percentage",[(c,max((p,n) for p,n,*_ in summary if 100*n>=c*p)) for c in (41,45,50)])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--binary",type=Path,help="first_codes binary to recompute earliest cuts")
    p.add_argument("--index",type=Path,help="word_index binary to reread attaining words")
    p.add_argument("--search",type=Path,help="period_lengths binary to replay every root")
    a=p.parse_args()
    compact(a.data)
    estimates(a.data)
    peaks,raw=direct(a.data,a.extended)
    N=len(peaks)
    small=lifts(a.data,peaks,a.extended,a.write)
    if a.search:
        actual=run([a.search,"180","58"],capture_output=True,check=True).stdout
        assert actual==small
        command=[a.search,str(N)]
        actual=run(command,capture_output=True,check=True).stdout
        assert actual==(a.data/"period_lengths.csv").read_bytes()
        spec="".join(f"{p} {peaks[p][0]}\n" for p in range(1,N+1))
        actual=run(command+["--peaks"],input=spec.encode(),capture_output=True,check=True).stdout
        assert actual==raw
    emit(a.data,peaks,a.binary,a.index and a.index.resolve(),a.write)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
