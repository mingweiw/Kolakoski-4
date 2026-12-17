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
    return n,cnt,tot,3*tot-2*(n-1)*cnt,right,strong,x,y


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
        for row in sample:
            if row[0] in actual:assert row==actual[row[0]],(row,actual[row[0]])
        print("Compared",len(set(range(1,limit+1))&actual.keys()),"rows")


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
