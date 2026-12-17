#!/usr/bin/env python3
"""Exact simultaneous-walk counts in columns with independent fair colors."""
from argparse import ArgumentParser
import csv
from itertools import product
from math import comb,prod
from pathlib import Path
import sys

from verify_cut_walk import child, transport

HERE = Path(__file__).resolve().parent
UNIT = 10**12


def states(s):
    yield ((s,),0)
    for i in range(1,s):
        yield ((i,s-i),0)
    for i in range(1,s):
        for j in range(s-i):
            for k in (0,1):
                yield ((i,j,s-i-j),k)


def kernel(s):
    codes = list(states(s))
    assert len(codes)==len(set(codes))==s*s
    idx = {a:j for j,a in enumerate(codes)}
    rows = []
    for v,t in codes:
        row = {}
        for c in (1,2):
            g = (c,3-c if t else c)[:len(v)-1]
            out = child(g,1)
            starts = [sum(g[:j]) for j in range(len(v))]
            assert len(out)==starts[-1]+1
            for choice in product(*(range(a+1) for a in v)):
                mass=[0]*(len(out)+1)
                w=1
                for m,x,j in zip(v,choice,starts,strict=True):
                    mass[j]+=x
                    mass[j+1]+=m-x
                    w*=comb(m,x)
                i=next(j for j,a in enumerate(mass) if a)
                k=len(mass)-1-next(j for j,a in enumerate(reversed(mass)) if a)
                if k-i<=2:
                    a=tuple(mass[i:k+1])
                    b=int(k-i==2 and out[i]!=out[i+1])
                    j=idx[a,b]
                    row[j]=row.get(j,0)+w
        assert 0<sum(row.values())<=2**(s+1)
        rows.append(row)
    assert rows[0][0]==4
    return rows


def multiply(rows,x):
    return [sum(w*x[j] for j,w in r.items()) for r in rows]


def live(rows):
    # Remove states that cannot occur in a path from zero back to zero.
    def reach(mat):
        seen={0}
        stack=[0]
        while stack:
            i=stack.pop()
            for j in mat[i]:
                if j not in seen:
                    seen.add(j)
                    stack.append(j)
        return seen
    rev=[[] for _ in rows]
    for i,r in enumerate(rows):
        for j in r:
            rev[j].append(i)
    keep=sorted(reach(rows)&reach(rev))
    order={i:j for j,i in enumerate(keep)}
    assert keep[0]==0
    return [{order[j]:a for j,a in rows[i].items() if j in order} for i in keep]


def bracket(rows):
    v=[1]*len(rows)
    for it in range(1,1001):
        a=multiply(rows,v)
        lo=min(UNIT*x//y for x,y in zip(a,v,strict=True))
        hi=max((UNIT*x+y-1)//y for x,y in zip(a,v,strict=True))
        if hi-lo<=1:
            return lo,hi,it
        v=a
    raise ArithmeticError("increase the iteration count")


def powers(last,smax):
    # Literal profiles for one origin. Each possible series of first
    # digits appears exactly once, including the unused final color.
    values=[[0]*(smax+1) for _ in range(last+1)]
    def visit(h,g,v):
        for w in v:
            z=w
            for s in range(2,smax+1):
                z*=w
                values[h][s]+=z
        if h<last:
            nxt=transport(g,v)
            for color in (1,2):
                visit(h+1,child(g,color),nxt)
    visit(0,b'',[1])
    return values


def census(smax,last):
    literal=powers(last,smax)
    for s in range(2,smax+1):
        A=live(kernel(s))
        if s==2:
            assert A==[{0:4,1:4},{0:1,1:3,2:1,3:2},{1:1,3:2},{2:1,3:1}]
        v=[1]+[0]*(len(A)-1)
        for h in range(last+1):
            assert v[0]==literal[h][s]
            v=multiply(A,v)
        lo,hi,it=bracket(A)
        assert 4*UNIT<=lo<=hi<=UNIT*2**(s+1)
        yield (s,len(A),sum(map(len,A)),it,lo,hi)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=8)
    p.add_argument("--literal",type=int,default=7)
    p.add_argument("--check",type=Path)
    a=p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if a.through<2 or a.literal<1:
        p.error("use at least two walks and one literal layer")
    if a.check:
        with a.check.open() as f:
            rows=list(csv.reader(f))[1:]
        assert [int(r[0]) for r in rows]==list(range(2,len(rows)+2))
        assert a.through<=len(rows)+1
        for r in rows:
            s,n,e,k,lo,hi=map(int,r)
            assert 0<n<=s*s and n<=e<=n*n and 0<k<=1000
            assert 0<=hi-lo<=1 and 4*UNIT<=lo<=hi<=UNIT*2**(s+1)
        for row in census(a.through,a.literal):
            assert row==tuple(map(int,rows[row[0]-2]))
        print("direct moments through",a.through,"literal depth",a.literal,flush=True)
        return
    csvout=csv.writer(sys.stdout,lineterminator="\n")
    csvout.writerow(("walks","states","entries","products","lower_e12","upper_e12"))
    for row in census(a.through,a.literal):
        csvout.writerow(row)
        sys.stdout.flush()


if __name__=="__main__":
    main()
