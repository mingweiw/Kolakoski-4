#!/usr/bin/env python3
"""Count changes in the entire smooth language and check endpoint identities."""
import argparse
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path

from verify_coverage import direct_words
from verify_single_count import terminal,types

DATA=Path(__file__).parent/"data"
X,Y=b"\1",b"\2"
HEAD="n,words,changes,residual,right_term,strong_term,right_short,strong_short"


def children(v):
    for c in (1,2):
        core=b"".join(bytes([c if i%2==0 else 3-c])*d for i,d in enumerate(v))
        u=core+bytes([3-core[-1]])
        yield bytes([3-c])+u
        if v[0]==2:yield u


def chambers(level,h):
    # Each fully padded descendant represents every suffix starting in
    # the shifted image of the original first letter.
    groups=[(w,w[:1]) for w in level]
    all_words=list(level)
    for j in range(h+1):
        expand=[w[i:] for w,t in groups for i in range(len(t))]
        assert sorted(expand)==sorted(all_words) and len(set(expand))==len(expand)
        if j==h:return all_words
        all_words=[w for v in all_words for w in children(v)]
        nxt=[]
        for w,t in groups:
            assert w.startswith(t)
            for c in (1,2):
                def image(u):
                    return b"".join(bytes([c if i%2==0 else 3-c])*d
                                    for i,d in enumerate(u))
                a=image(w)
                z=bytes([3-c])+a+bytes([3-a[-1]])
                u=bytes([3-c])+image(t)[:-1]
                nxt.append((z,u))
        groups=nxt


def slots(h):
    words=chambers([X,Y],h)
    assert len(chambers([X+Y,Y+X],h))==len(words)==2*3**h
    stops={w[i:] for t,w,d in types(h).values() for i in range(len(t))}
    assert len(stops)==len(words)
    # The canonical stopped words form an antichain.
    lengths=sorted(set(map(len,stops)))
    for w in words:
        t=next((k for k in lengths if k<=len(w) and w[:k] in stops),None)
        assert t is not None and terminal(w[:t])==(h,1)
        if t>1:assert terminal(w[:t-1])!=(h,1)
        stops.remove(w[:t])
    assert not stops
    print("Checked",len(words),"first-window slots at height",h)


def hist(words,k):
    f,p,q=Counter(),Counter(),Counter()
    for w in words:
        if len(w)<k:continue
        p[w[:k]]+=1
        q[w[-k:]]+=1
        f.update(w[i:i+k] for i in range(len(w)-k+1))
    return f,p,q


def rates(end):
    L=[{b""}]+list(direct_words(end+2))
    R=[{v for v in a if v+X in b and v+Y in b} for a,b in zip(L,L[1:])]
    B=[{v for v in a if X+v in b and Y+v in b} for a,b in zip(R,R[1:])]
    generated={X,Y,X+Y,Y+X}
    for n in range(1,end+1):
        assert len(L[n+1])-len(L[n])==len(R[n])
        assert len(R[n+1])-len(R[n])==len(B[n])
        assert Counter(v[1:] for v in R[n+1])==Counter(R[n])+Counter(B[n])
        for v in R[n]:
            kids=list(children(v))
            assert len(kids)==2*v[0]
            assert [len(w) for w in kids if w[0]!=w[1]]==[sum(v)+2]*2
            for w in kids:
                if len(w)<=end:
                    assert w not in generated
                    generated.add(w)
    assert generated==set().union(*R[1:end+1])
    for k in range(1,7):
        old=None
        for n in range(1,end+1):
            f,p,q=hist(L[n],k)
            g,u,v=hist(R[n],k)
            b=hist(B[n],k)[0]
            if old:
                f0,p0,g0,u0,b0=old
                assert g==g0+b0+u
                assert f==f0+g0+q
                if n>k:assert p==p0+u0
            old=f,p,g,u,b
    # (s+2)(q c -1) cancellation at rational parameter 2.
    r=F(1,84000)
    C=F(232,100)
    assert F(171*271,20000)+r*r*(5-3*r*r)/(1-r*r)**2<C
    assert F(459,100)**2>F(129,100)**2*(1+3*r)**10*C**3
    assert F(459,100)>F(1,56)*32*8
    for i in range(257):
        x=F(i,768)
        H=lambda s:((1-x)**(-s)+(1+x)**(-s))/2
        deriv=(1-x)**-3-(1+x)**-3
        assert x*deriv==2*(H(3)-H(2))
        J=x*deriv-2*(H(2)-1)
        assert J>=2*x**4 and 0<=H(2)-1<=4*x**2 and 8*J>=(H(2)-1)**2
    print("All three extension identities for windows 1 to 6 through order",end)
    return [change(n,L,R,B) for n in range(1,end+1)]


def change(n,L,R,B):
    cnt=len(L[n])
    tot=sum(sum(a!=b for a,b in zip(w,w[1:])) for w in L[n])
    pairs=right=strong=x=y=0
    for m in range(1,n):
        for w in R[m]:
            j=n-2-sum(w)
            right+=max(0,j)
            x+=j>0
        for w in B[m]:
            j=n-3-sum(w)
            pairs+=max(0,j)
            strong+=(1+m)*max(0,j)
            y+=j>0
    assert cnt==2*n+2*max(0,n-3)+2*pairs
    assert tot==2*(n-1)+4*max(0,n-2)+2*max(0,n-3)+4*right+2*strong
    assert 2*(3*tot-2*(n-1)*cnt)==branches(n,R,B)
    return n,cnt,tot,3*tot-2*(n-1)*cnt,right,strong,x,y


def hinge(n,w,right):
    x=2*n-(4 if right else 6)-3*len(w)
    return max(0,abs(2*sum(w)-3*len(w))-abs(x))


def branches(n,R,B):
    # A new, disjoint left-extension path is born at each strong word.
    old={}
    fresh=set()
    for m in range(1,n):
        for w in R[m]:
            a=[c+w for c in (X,Y) if c+w in R[m+1]]
            assert len(a)==1+(w in B[m])
            if len(a)>1:
                u=(Y if 2*sum(w)>=3*len(w) else X)+w
                a.remove(u)
                fresh.add(u)
            old[w]=a[0]
    energy=sum(hinge(n,v,True) for k in range(1,n) for v in R[k])
    pay=cost=loss=0
    seen=set()
    for m in range(1,n):
        y=2*n-6-3*m
        for w in B[m]:
            e=hinge(n,w,False)
            cost+=(y+1)*e
            if y<0 or not e:continue
            v=(Y if 2*sum(w)>=3*m else X)+w
            assert v in fresh
            loss+=(y+1)*e
            for i in range(1,2+y//3):
                assert v not in seen and hinge(n,v,True)>=e
                seen.add(v)
                pay+=hinge(n,v,True)
                if i<=y//3:v=old[v]
    assert loss<=3*pay<=3*energy and cost<=loss
    correction=2*len(R[2*(n//3)]) if n%3==2 else 0
    return 6*energy-cost-2*correction


def audit(table):
    # Independent multiplicities. R_k is the first difference of P(k),
    # B_k the second. Only a small set of partial sums is needed.
    from array import array
    import gzip
    end=max(table)
    assert end<=1000000
    B=array('q',[0])*(end+1)
    with (DATA/"strong_levels.csv").open() as f:
        levels=[int(row["minimum"]) for row in csv.DictReader(f)]
        assert levels[-1]>end and all(i<j for i,j in zip(levels,levels[1:]))
    with gzip.open(DATA/"strong_hist.csv.gz","rt") as f:
        assert next(f).strip()=="j,length,words"
        for u in csv.reader(f):
            m=int(u[1])
            if m<=end:B[m]+=int(u[2])
            elif levels[int(u[0])]>end:break
    needed={0}
    for n in table:
        needed.update([n,n-1,2*(n//3),max(0,(2*n-5)//3),max(0,(2*n-7)//3)])
    h={0:(1,1,0,0,0,0,0)}
    words=right=2
    r0=r1=b0=b1=b2=0
    for m in range(1,end+1):
        r0+=right
        r1+=right*m
        b0+=B[m]
        b1+=B[m]*m
        b2+=B[m]*m*m
        if m in needed:h[m]=(words,right,r0,r1,b0,b1,b2)
        words+=right
        right+=B[m]
    negatives=[]
    for n,values in table.items():
        _,p,a,d,r,b,x,y=values
        assert h[n][0]==p and d==3*a-2*(n-1)*p
        assert 2*y==h[n-1][1]-1-(n>1)-2*(n>=4)
        pairs=(p-2*n-2*max(0,n-3))//2
        assert p==2*n+2*max(0,n-3)+2*pairs
        assert a==2*(n-1)+4*max(0,n-2)+2*max(0,n-3)+4*r+2*b
        assert (r>0)==(x>0) and (b>0)==(y>0)
        assert x<=h[n][2]
        if n+1 in table:assert table[n+1][4]-r==table[n+1][6]
        c,l=h[max(0,(2*n-5)//3)][2:4]
        q,m,t=h[max(0,(2*n-7)//3)][4:]
        right4=4*r-2*((2*n-4)*c-3*l)
        hinge4=4*pairs-2*((2*n-6)*q-3*m)
        weight4=4*b-2*((2*n-6)*(q+m)-3*(m+t))
        cost=(2*n-2)*hinge4-3*weight4
        loss=2*h[2*(n//3)][1] if n%3==2 else 0
        assert min(right4,hinge4,weight4)>=0
        assert 2*(d+loss)==6*right4-cost
        assert 2*(d+loss)>=3*right4
        if d<0:negatives.append(n)
    print("Word totals and residual decomposition agree in",len(table),"rows")
    print("Negative residual at sampled lengths",negatives)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--table",type=Path)
    a=p.parse_args()
    limit=48 if a.extended else 24
    for h in range(1,1+(8 if a.extended else 6)):slots(h)
    sample=rates(limit)
    print("Last row",sample[-1])
    if a.table:
        with a.table.open() as f:
            assert next(f).strip()==HEAD
            actual={int(t[0]):tuple(map(int,t)) for t in csv.reader(f)}
        assert list(actual)==sorted(actual) and min(actual)>0
        audit(actual)
        for row in sample:
            if row[0] in actual:assert row==actual[row[0]],(row,actual[row[0]])
        print("Compared",len(set(range(1,limit+1))&actual.keys()),"rows")


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
