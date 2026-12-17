#!/usr/bin/env python3
"""Audit the period descent, finite lists, and length inequalities for four-thirds powers."""
from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from subprocess import run,PIPE

from growth import price,coefficients,roots,Q
from verify_complexity import DATA,compare,rows,log_bounds
from verify_period_lengths import (read_roots,integrate,direct,TR,DIG,extend,identify,
                                   factor,estimates,compact)

HEAD="level,root,colors,lag,a,b,match"
LEVELS="level,states,least,greatest,best_lag,best_match,qualifying,last_third,last_match,even_continuing"
TARGETS="h,height,phase,seed,left,match,id"
RANGES="fraction,exponent,count,last,match"


def reduced(raw,extended=False):
    a={}
    for w,n in read_roots(raw):
        p=len(w)
        assert 154<=p<=256 and not p%2 and 25*(n+6)>7*p
        assert w not in a and 0<n<p
        if extended:
            assert extend(w)==n
        a[w]=a[w.translate(TR)]=n
    # Rotating one place and matching one more site dominates this pair.
    return [(w,n) for w,n in sorted(a.items(),key=lambda z:(len(z[0]),z[0]))
            if a.get(w[-1:]+w[:-1],0)<=n]


def as_text(roots):
    return b"".join(w.translate(DIG)+b" "+str(n).encode()+b"\n" for w,n in roots)


def replay(path,source,search,binary,depth):
    raw=(path/"third_roots.txt").read_bytes()
    if search:
        s=run([search,"256","--thirds"],check=True,stdout=PIPE).stdout
        assert s==raw
    start=reduced(raw)
    assert len(raw.splitlines())==1192 and len(start)==152
    if binary:
        cap=max(int(r["level"]) for r in rows(source))
        s=run([binary,str(cap),str(depth)],input=as_text(start),check=True,stdout=PIPE).stdout
        assert s==source.read_bytes()
    return start


def states(start,source):
    all_rows=defaultdict(list)
    for r in rows(source):
        assert ",".join(r)==HEAD
        i,root,x,p,a,b,n=map(int,r.values())
        assert 0<=root<len(start) and 0<=x<1<<i and 0<b<a<=p and n==p-a+b
        all_rows[i].append((i,root,x,p,a,b,n))
    assert list(all_rows)==list(range(len(all_rows))) and max(all_rows)>=50
    return all_rows


def audit(start,all_rows,limit):
    # Before the literal cutoff integrate unshifted whole periods directly.
    # After it check the combinatorics, the two colors, and the interval constraints.
    words={(r,0):w for r,(w,n) in enumerate(start)}
    active=[(r,0) for r in range(len(start))]
    parents={}
    for i,y in all_rows.items():
        assert [(r,x) for _,r,x,*_ in y]==active
        passed=lastp=lastn=0
        best=(0,0,1)
        nxt=[]
        newwords={}
        forward={}
        for _,r,x,p,a,b,n in y:
            if not i:
                assert (p,a,b)==(len(start[r][0]),len(start[r][0]),start[r][1])
            else:
                P,A,B,N=parents[r,x%(1<<(i-1))]
                assert (4*P-2)<=3*p<=(5*P+2)
                for t,u in ((A,a+1),(B,b-1),(N,n-2),(P-N,p-n+2)):
                    assert 4*t-2<=3*u<=5*t+2
                if x>>(i-1):
                    assert (p,a,b,n)==forward[r,x-(1<<(i-1))]
            if i<limit:
                w=words[r,x]
                assert p==len(w)
                if p%2==0 and 25*(n+6)>7*p:
                    u=integrate(w)
                    u=u[1:]+u[:1]
                    for c in (0,1):
                        k=x+(c<<i)
                        if i+1 in all_rows:
                            newwords[r,k]=u if not c else u.translate(TR)
            if 0<i<=limit:
                wp=prior[r,x%(1<<(i-1))]
                assert a==A+wp[:A].count(2)-1 and b==B+wp[:B].count(2)+1
                assert len(words[r,x])==p
            if p%2==0 and 25*(n+6)>7*p:
                nxt.extend(((r,x),(r,x+(1<<i))))
            forward[r,x]=p,a,b,n
            if 3*n>=p:
                passed+=1
                lastp,lastn=max((lastp,lastn),(p,n))
            if n*best[2]>best[1]*p:
                best=(r,n,p)
            if p>592669:
                assert 4000*n<1327*p   # 0.33175
        if i<limit:
            prior=words
            words=newwords
        parents=forward
        active=nxt
        yield (i,len(y),min(z[3] for z in y),max(z[3] for z in y),
               best[2],best[1],passed,lastp,lastn,len(nxt)//2)


def length_constants():
    row,=(s for s in rows(DATA/"fixed_summary.csv")
          if s["mode"]=="final_fixed" and s["h"]=="35")
    q=int(row["q"])
    e=int(row["complete_error_xq"])+q*int(row["boundary_error_ceil"])
    assert (q,e)==(28000,4601590283+28000*26308)
    a,b,c=Q-F(1,2*q),Q+F(1,2*q),F(e,2*q)
    stack,=(s for s in rows(DATA/"fixed_summary.csv")
            if s["mode"]=="stack_fixed" and s["h"]=="33")
    h=33
    beta,error=price(stack)
    l,u=roots(h,beta,int(stack["q"]))
    assert (l,u)==(F("1.499984389662743"),F("1.500015600271525"))
    def factors(z):
        coeff=coefficients(h,z)
        A=sum(x/(b if x>=0 else a)**j for j,x in enumerate(coeff))
        B=sum(x/(a if x>=0 else b)**j for j,x in enumerate(coeff))
        D=c/(a-1)*sum(abs(x) for x in coeff)
        assert 0<A<=B
        return A,B,2*D+error/(z-1)
    A,B,D=factors(l)
    C,E,G=factors(u)
    assert A/B*(a/l)**h>=F(".9999")
    assert E/C*(b/u)**h<=F("1.0001")
    assert c/(a-1)+D/(A*a**h)<190990
    assert c/(b-1)+G/(E*b**h)<190990
    assert a<l<u<b
    lo,_=log_bounds(l)
    _,hi=log_bounds(u)
    assert 19486*hi<19487*lo
    print("Uniform interval multipliers and the exponent 19486/19487 checked.")


def prove(y,R):
    # Everywhere else (including odd lags at the last depth) the finite
    # test has already checked the actual ratio. Only further lifts matter.
    length_constants()
    X=[]
    Y=[]
    for i,r,x,p,a,b,n in y:
        if p%2==0 and 25*(n+6)>7*p:
            X.append(F(".9999")*(p-n-191000))
            Y.append(F("1.0001")*(n+191000))
    assert min(X)>1
    m=max(y/x for x,y in zip(X,Y))
    assert (m/R)**19486<min(X)
    # Earlier exits use the length multipliers for shorter intervals.
    assert 7*1114 < 18*900*R
    # Transfer n/g <= R*g^(1/19486) to a uniform power lower bound for g.
    assert 1>(1+R)*F(".6687")
    assert F(".6687")**19487 < F(".66825")**19487 * 592670
    print("Terminal height",y[0][0],"minimum X above",int(min(X)),
          "largest Y/X below",str(ceil(10**10*m))+" / 10^10")
    print("Verified tail coefficient",R)


def harvest(start,states):
    # Only the qualifying lifted words need to be written out.
    peaktab=defaultdict(list)
    for j,r,x,p,a,b,n in states:
        if p>256 and n*3>=p:
            peaktab[p].append((n,r,j,x,a,b))
    actual,_=direct(DATA,False)
    d={p:(n,words) for p,(n,words) in actual.items() if p<=256 and 3*n>=p}
    codes={}
    for p,v in sorted(peaktab.items()):
        n=max(u[0] for u in v)
        words=set()
        for t,r,j,x,a,b in v:
            if n!=t:
                continue
            w,m=start[r]
            H,phase,seed,L=identify(factor(w,m))
            assert L<=len(w)
            for i in range(j):
                c=x>>i&1
                phase|=(c^(L&1))<<(H+i+1)
                L+=w[:L].count(2)
                assert len(w)%2==0
                z=integrate(w)
                w=z[1:]+z[:1]
                if c:
                    w=w.translate(TR)
            assert len(w)==p and p-a+b==n
            W=w[a:]+w[:a]
            words.add(W)
            code=H+j,phase,seed,L+p-a
            if p<1600:
                assert code==identify(factor(W,n))
            if (p,W) in codes:
                assert codes[p,W]==code
            codes[p,W]=code
        if p<=1024:
            assert (n,words)==actual[p]
        d[p]=(n,words)
    assert {p:z for p,z in d.items() if p<=1024}=={
        p:(n,words) for p,(n,words) in actual.items() if n*3>=p}
    return d,codes


def targets(d,codes,extended=False):
    for p,(n,words) in sorted(d.items()):
        for i,w in enumerate(sorted(words),1):
            z=codes[p,w] if p>256 else identify(factor(w,n))
            if extended:
                assert z==identify(factor(w,n))
            h,ph,s,l=z
            yield p,h,ph,s,l,n,i


def thresholds(peaks,R):
    for q in (F(1,3),F(335,1000),F(34,100),F(35,100),F(2,5),
              F(41,100),F(45,100),F(1,2),F(135102,394987),F(32,57)):
        # p >= g/(1-q) and g > (q/((1-q)*R))^19486 at a qualifying lag.
        bound=(q/((1-q)*R))**19486/(1-q)
        lo,hi=0,16000
        while hi-lo>1:
            mid=(lo+hi)//2
            if 10**mid<=bound:
                lo=mid
            else:
                hi=mid
        assert 10**lo<=bound<10**hi
        z=[p for p,(n,_) in peaks.items() if n>=p*q]
        p=max(z)
        yield str(q),lo,len(z),p,peaks[p][0]


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,default=DATA)
    p.add_argument("--search",type=Path,help="period_lengths binary")
    p.add_argument("--binary",type=Path,help="guarded binary")
    p.add_argument("--depth",type=int,default=21)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    path=a.out
    source=path/"third_states.csv"
    start=replay(path,source,a.search,a.binary,a.depth)
    if a.extended:
        assert start==reduced((path/"third_roots.txt").read_bytes(),True)
    y=states(start,source)
    report=list(audit(start,y,20 if a.extended else 10))
    compare(path/"third_levels.csv",LEVELS,report,a.write)
    assert len(report)>=51
    R=F(".49528121")
    estimates(DATA)
    compact(DATA)
    prove(y[max(y)],R)
    table,codes=harvest(start,(z for t in y.values() for z in t))
    v=list(targets(table,codes,a.extended))
    assert len(table)==347 and len(v)==1422
    assert max(table)==592669 and table[max(table)][0]==202631
    for floor,q,target in ((10390,F(135102,394987),394987),(28,F(32,57),57)):
        assert [p for p,(n,_) in table.items() if p>=floor and F(n,p)>=q]==[target]
        assert F(table[target][0],target)==q
    compare(path/"third_targets.csv",TARGETS,v,a.write)
    result=list(thresholds(table,R))
    compare(path/"third_ranges.csv",RANGES,result,a.write)
    print(len(start),"reduced roots,",sum(map(len,y.values())),"states,",len(v),"targets")
    print(len(table),"lags. Last lag and longest match",max(table),table[max(table)][0])
    for line in result:
        print(*line)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
