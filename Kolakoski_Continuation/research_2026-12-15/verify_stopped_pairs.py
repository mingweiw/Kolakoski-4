#!/usr/bin/env python3
"""Stopped strings in aligned ternary blocks. Use --extended for literal checks."""
from argparse import ArgumentParser
from collections import Counter
import csv
from pathlib import Path
from verify_complexity import compare,DATA,rows
from verify_single_count import generate,terminal
from predict import Predictor

HEADER="N,height,block,pairs"
SUMMARY=("N,sites,pair_sum,baseline,energy,minimum,independent,"
         "top,all_heights,below_diagonal,on_diagonal,above_diagonal")


def D(b):
    return 2*3**b


def check(table):
    top=max(n for n,b,k in table)
    assert len(table)==sum((n+1)**2 for n in range(top+1))
    diag={int(r["depth"]):int(r["pairs"]) for r in rows(DATA/"stopping_counts.csv")
          if r["kind"]=="2"}
    out=[]
    for n in range(top+1):
        t=D(n)
        cost=0
        portions=[0]*3
        for b in range(n+1):
            for k in range(n+1):
                q=table[n,b,k]
                assert t<=q<=t*D(k) and (q-t)%2==0
                x=q-t*D(k)//D(b)
                assert x>=max(0,t-t*D(k)//D(b))
                portions[1+(b>k)-(b<k)]+=x
                cost+=q
                if k:
                    assert table[n,b,k-1]<=q<=3*table[n,b,k-1]
                if b:
                    assert table[n,b-1,k]>=q and 3*q>=table[n,b-1,k]
                if max(b,k)<n:
                    assert q>=table[n-1,b,k]+2*t//3
        if n in diag:
            assert table[n,n,n]==diag[n]
        base=(3**(n+1)-1)**2//2
        least=sum((n+1-j)*(t-t//3**j) for j in range(1,n+1))
        expected=(n+1)*(t*(n+1)-(3**(n+1)-1)//2)
        energy=cost-base
        assert energy==sum(portions) and portions[2]>=least
        assert energy>=least
        up=table[n,n,n]-t
        root=sum(table[n,b,n]-t*t//D(b) for b in range(n+1))
        out.append((n,t,cost,base,energy,least,expected,up,root,*portions))
    return out


def literal(n,table,extended,energy):
    t=D(n)
    w=generate(t+3*2**(n+1)+64)[0]
    keys=[]
    for i in range(t):
        p=Predictor()
        r=i
        key=[]
        for b in range(n+1):
            while p.height<b or p.terminal!=1:
                p.push(w[r])
                r+=1
            assert p.height==b and p.terminal==1
            key.append(w[i:r])
        keys.append(key)
    for b in range(n+1):
        for k in range(n+1):
            step=D(k)
            q=0
            for j in range(0,t,step):
                c=Counter(r[b] for r in keys[j:j+step])
                q+=sum(x*x for x in c.values())
            assert q==table[n,b,k],(n,b,k,q,table[n,b,k])
    if not extended:
        return
    if n<=5:
        # Literal pair sum. Only one copy of the common prefix is differentiated.
        s=t*(n+1)**2
        for i in range(t):
            for j in range(i):
                h=0
                while h<len(keys[i][n]) and w[i+h]==w[j+h]:
                    h+=1
                b,e=terminal(w[i:i+h])
                l=b+e
                assert l==sum(x==y for x,y in zip(keys[i],keys[j]))
                r=sum(i//D(k)==j//D(k) for k in range(n+1))
                s+=2*r*l
        assert s-(3**(n+1)-1)**2//2==energy
    if n<=6:
        # Every cutoff, including partial blocks and the final pair of sites.
        # One leftover site has at most n+1 squared error across all heights.
        from math import isqrt
        v=(2*n+1)*energy
        exact_limit=v+2*isqrt(v*(n+1))+n+1
        totals=[Counter() for _ in range(n+1)]
        sq=[0]*(n+1)
        for i,row in enumerate(keys):
            for b,key in enumerate(row):
                sq[b]+=1+2*totals[b][key]
                totals[b][key]+=1
            m=i+1
            err=t*sum(sq)-m*m*(3**(n+1)-1)//2
            assert err<=t*(exact_limit+2)
    if n<=5:
        # All ordinary raw word lengths 1..24, including absent words.
        # Sum of squared canonical probabilities is computed on the whole tree.
        from fractions import Fraction as Q
        layer=[(b"",Q(1))]
        for length in range(1,25):
            raw={}
            for v,p in layer:
                q=Predictor()
                for a in v:
                    q.push(a)
                for a,r in ((1,6-q.p2),(2,q.p2)):
                    if r:
                        z=v+bytes([a])
                        h,e=terminal(z)
                        raw[z]=p*Q(r,6)
                        assert raw[z]==Q(1,3**h*2**e)
            assert sum(raw.values())==1
            layer=list(raw.items())
            second=sum(x*x for x in raw.values())
            counts=Counter()
            mass=Q(0)
            square=0
            for i in range(t):
                z=w[i:i+length]
                mass+=raw[z]
                square+=2*counts[z]+1
                counts[z]+=1
                m=i+1
                error=square-2*m*mass+m*m*second
                bound=3*(exact_limit+2)+Q(2*m*m,t)
                assert 0<=error<=bound


VISIBLE="N,height,block,pairs,visible,unfinished"
CORR="N,sites,full,visible,lost,H_numerator,H_denominator,G,completed_energy"


def check_visible(path,table,out,extended):
    from fractions import Fraction as Q
    from verify_observations import word_and_integral
    values={}
    tail={}
    with path.open() as f:
        it=csv.reader(f)
        assert next(it)==VISIBLE.split(",")
        for row in it:
            n,b,k,q,v,r=map(int,row)
            assert (n,b,k) not in values and table[n,b,k]==q
            assert 0<=r<D(n) and (D(n)-r)<=v<=q and (v-D(n)+r)%2==0
            assert tail.setdefault((n,b),r)==r
            values[n,b,k]=v
    top=max(n for n,b,k in values)
    assert len(values)==sum((n+1)**2 for n in range(top+1))
    result=[]
    from pair_score import compute, generate as prefix_digits
    for n in range(top+1):
        t=D(n)
        full=out[n][4]
        assert not tail[n,0]
        loss=sum(table[n,b,k]-values[n,b,k] for b in range(n+1) for k in range(n+1))
        H=sum(Q((3**(n+1)-1)*tail[n,b],3**b) for b in range(n+1))
        if n<=(9 if extended else 6):
            sample=prefix_digits(t+3*2**n)
            assert compute(sample,n)==full-loss
            assert compute(sample,n,True)==full
        completed=full-loss+H
        assert completed>=0 and loss>=0
        # Read every unfinished suffix and its stopped words to measure G.
        # Only the largest 3*2^b possible sites need inspecting.
        w=bytes(word_and_integral(t+3*2**n+80)[0])
        G=0
        for b in range(n+1):
            r=tail[n,b]
            assert r<=3*2**b
            assert not b or tail[n,b-1]<=r
            if n<=(8 if extended else 4):
                lo=0
            else:
                lo=t-r-1
            labels={}
            for i in range(lo,t):
                p=Predictor()
                j=i
                while p.height<b or p.terminal!=1:
                    p.push(w[j])
                    j+=1
                assert (j>t)==(i>=t-r)
                labels[i]=w[i:j]
            for k in range(n+1):
                gap=D(k)
                gapcounts=Counter((i//gap,labels[i]) for i in range(t-r,t))
                G+=sum(x*x for x in gapcounts.values())
                if not lo:
                    c=Counter((i//gap,labels[i]) for i in range(t-r))
                    assert values[n,b,k]==sum(x*x for x in c.values())
        assert (full+G-completed)**2<=4*full*G
        assert abs(loss-H)<=G or (abs(loss-H)-G)**2<=4*full*G
        result.append((n,t,full,full-loss,loss,H.numerator,H.denominator,G,
                       str(completed)))
    ordered=[(*k,table[k],v,tail[k[:2]]) for k,v in sorted(values.items())]
    return ordered,result


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,nargs="+")
    p.add_argument("--visible",type=Path)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--out",type=Path,default=DATA)
    a=p.parse_args()
    assert a.raw or not a.write
    dest=a.out/"stopped_pairs.csv"
    table={}
    for path in a.raw or [dest]:
        with path.open() as f:
            r=csv.reader(f)
            assert next(r)==HEADER.split(",")
            for line in r:
                n,b,k,q=map(int,line)
                assert 0<=b<=n and 0<=k<=n
                assert (n,b,k) not in table
                table[n,b,k]=q
    out=check(table)
    for n,t,p,u,e,m,ind,*_ in out:
        if n<=(9 if a.extended else 5):
            literal(n,table,a.extended,e)
        print(n,t,e,m,f"{e/ind:.8f}",flush=True)
    f=a.out/"visible_pairs.csv"
    visible,correction=check_visible(a.visible or f,table,out,a.extended)
    compare(f,VISIBLE,visible,a.write)
    compare(a.out/"stopped_endpoints.csv",CORR,correction,a.write)
    print("Compared",len(visible),"independent counts, with and without lookahead.")
    compare(dest,HEADER,[(*k,v) for k,v in sorted(table.items())],a.write)
    compare(a.out/"stopped_energy.csv",SUMMARY,out,a.write)
    print("Checked",len(table),"block counts and",len(out),"pair sums.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
