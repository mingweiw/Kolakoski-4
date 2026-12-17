#!/usr/bin/env python3
"""Check the six-state address law, literal rays, and entropy enclosures."""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import permutations, product
from math import prod
from pathlib import Path

HERE=Path(__file__).resolve().parent
P=(16,4,12,4,5,7)
S=(10,8,10,3,1,1)
E=(1,0,0,0,0,0)
WORDS=("1","11","12","112","121","122")
TRITS=((1,1),(1,2),(0,2))
SCALE=1<<52
ERROR=8192


def flip(z):
    return z.translate(str.maketrans("12","21"))


def integrate(s,c):
    a=""
    for d in s:
        a+=str(c)*int(d)
        c=3-c
    return a


def matrices():
    rows=[[[0]*6 for _ in WORDS] for _ in TRITS]
    for t,(left,d) in enumerate(TRITS):
        for j,v in enumerate(WORDS):
            a=v if int(v[-1])==d else flip(v)
            for b in range(2):
                for c in (1,2):
                    out=str(3-c)*b+integrate(a,c)
                    # Ordinary start of last run minus the chosen side.
                    end=len(out)-d-left
                    if 0<=end<=2 and out[0]=="1":
                        i=WORDS.index(out[:end+1])
                        rows[t][i][j]+=1
    return rows


M=matrices()


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def row(u,A):
    return tuple(dot(u,c) for c in zip(*A))


def left(u,w):
    for x in w:
        u=row(u,M[int(x)])
    return u


def col(w):
    v=P
    for x in reversed(w):
        v=tuple(dot(r,v) for r in M[int(x)])
    return v


def determinant(A):
    assert len(A)==6 and all(len(r)==6 for r in A)
    def term(p):
        sg=(-1)**sum(i>j for k,i in enumerate(p) for j in p[k+1:])
        return sg*prod(r[i] for r,i in zip(A,p,strict=True))
    return sum(term(p) for p in permutations(range(6)))


def algebra():
    B=[[sum(a[i][j] for a in M) for j in range(6)] for i in range(6)]
    assert all(dot(r,P)==4*x for r,x in zip(B,P,strict=True))
    assert row(S,B)==tuple(4*x for x in S) and dot(S,P)==336
    assert min(min(row(row(r,B),B)) for r in B)>0
    assert [dot(left(E,w),P) for w in "012"]==[20,28,16]
    assert [dot(left(S,w),P) for w in "012"]==[374,502,468]
    assert determinant(M[1])==-1
    assert determinant([left(E,w) for w in "000 001 002 020 110 111".split()])==-3
    assert determinant([left(S,w) for w in "000 001 002 010 011 012".split()])==-13943930
    assert determinant([col(w) for w in "00 01 02 10 11 12".split()])==-5160960
    assert [col(w)[0] for w in ('0202','00202','10202')]==[16,32,16]
    z=(0,)*6
    assert [left(tuple(int(i==j) for i in range(6)),"0202")
            for j in range(6)]==[E,E,z,z,z,E]
    print("stationary vector, reset, three determinants and invertibility checked",flush=True)


def literal(n):
    """Integrate full strings, then choose parents by their actual cuts."""
    count=[Counter() for _ in range(n+1)]
    roots=Counter()
    for a,m in zip(WORDS[-3:],P[-3:],strict=True):
        for z in (a,flip(a)):
            for k in range(1,4):
                roots[z[:k]]+=m
    assert all(roots[w]==roots[flip(w)]==m for w,m in zip(WORDS,P,strict=True))
    def visit(ray,m,stack):
        j=0
        w=""
        for upper,starts in reversed(stack):
            j0=max(i for i,y in enumerate(starts) if y<=j+1)
            b=starts[j0]-j
            assert j0<=2 and b in (0,1)
            w+=str(TRITS.index((b,int(upper[j0]))))
            j=j0
        h=len(w)
        count[h][ray[0],w]+=m
        if h<n:
            for b,c in product(range(2),(1,2)):
                a=str(3-c)*b+integrate(ray,c)
                # Positions 0,1,2 are the only needed parent sites.
                starts=[b,b+int(ray[0]),b+int(ray[0])+int(ray[1])]
                assert len(ray)>=3 and sum(map(int,ray[:3]))+b>3
                visit(a,m,stack+[(ray,starts)])
    for a,m in roots.items():
        if len(a)==3:
            visit(a,m,[])
    fib,previous=1,0
    for h,d in enumerate(count):
        assert len(d)==2*3**h and sum(d.values())==32*4**h
        for (digit,w),m in d.items():
            assert col(w)[0]==m
        assert min(d.values())==16 and 16*fib<=max(d.values())<=48*fib
        fib,previous=fib+previous,fib
    print("all",sum(map(len,count)),"addresses checked at depths 0 to",n,flush=True)


@lru_cache(None)
def series(x,y):
    assert y<=x<=2*y
    t=(x-y)*SCALE//(x+y)
    a=t*t//SCALE
    z=t
    s=0
    for i in range(1,36,2):
        s+=z//i
        z=z*a//SCALE
    return 2*s


@lru_cache(None)
def approx(v):
    if not v:
        return 0
    j=v.bit_length()-1
    return series(v,1<<j)+j*series(2,1)


def entropy(path,n):
    with path.open() as f:
        rows=list(csv.reader(f))
    assert rows.pop(0)==("length,strings,mass,mixed_log_lo,known_log_lo,"
                         "entropy_lo,entropy_hi").split(",")
    assert n<len(rows)<=23
    low,high=0,2*SCALE
    for h,r in enumerate(rows):
        j,k,total,a,b,lo,hi=map(int,r)
        assert (j,k,total)==(h,3**h,336*4**h)
        if j<=n:
            X=Y=0
            for w in product(range(3),repeat=j):
                v=col(w)
                z=dot(S,v)
                X+=z*approx(z)
                Y+=dot(S,tuple(t*approx(t) for t in v))
            assert (X,Y)==(a,b)
        if j:
            low=max(low,2*approx(2)+(4*old_b-b)//total-ERROR)
            high=min(high,2*approx(2)-(a-4*old_a)//total+3*ERROR)
        assert (lo,hi)==(low,high) and lo<=hi
        old_a,old_b=a,b
    if j>=20:
        assert 10637931*SCALE<low*10**7<=high*10**7<10638007*SCALE
    print("entropy from scratch through",n,"and arithmetic through",j,flush=True)
    print("bounds",low,high,"divided by",SCALE,flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--data",type=Path,default=HERE/"data/walk_entropy.csv")
    p.add_argument("--trits",help="nearest first, e.g. 0202")
    a=p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if a.trits is not None:
        w=a.trits
        if set(w)-set("012"):
            p.error("each trit must be 0, 1, or 2")
        v=col(w)
        print("initial",Fraction(v[0],16*4**len(w)))
        print("stationary",Fraction(dot(S,v),336*4**len(w)))
        return
    algebra()
    literal(7 if a.extended else 5)
    entropy(a.data,9 if a.extended else 6)


if __name__=="__main__":
    main()
