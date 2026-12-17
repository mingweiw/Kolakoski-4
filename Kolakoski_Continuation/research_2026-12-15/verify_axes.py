#!/usr/bin/env python3
"""Reflections, a half-turn and the coordinates with odd multiplicity."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from canonical_cycle import actions
from verify_tree_averages import cyclic,integrate
from verify_complexity import DATA,rows
from verify_coverage import tile


def axes(h):
    assert h>=2
    if h==2:
        return 0,2
    return (0,1<<(h-1),*(u<<(h-3) for u in (1,3,5,7)))


def parity(prev,j,h):
    assert 2<=h<=2*j
    if h==2:
        return 1,0
    v=prev[j-1]
    assert v%2==0
    e=(v//2-1)%2
    return 1,0,0,1-e,0,e


def odd_table(prev):
    for r in rows(DATA/"tree_incidence.csv"):
        j,h,keys,cuts,ones,twos,seen,lo,il,hi,ih,sq=map(int,r.values())
        if h<2:
            continue
        assert lo<hi and seen%2==0 and cuts%2==0 and sq%2==0
        # Both parity classes are present among the key counts.
        if seen==keys:
            assert cuts>=keys+(8 if h>=3 else 2)
        assert (sq-cuts)%4==0
        # Beyond the seam and quarter pairs, equal contributions
        # from length-four orbits and even exceptional pairs.
        if h>=3:
            assert sq%4==0
        assert len(parity(prev,j,h))==len(axes(h))


def checks(prev,j,limit,values):
    assert len(values)==len(axes(limit))
    expected=parity(prev,j,limit)
    assert tuple(a%2 for a in values)==expected,(j,limit,values,expected)


def saved(prev,path):
    amount=0
    with path.open() as f:
        for line in f:
            if line.startswith("axes,"):
                j,h,*values=map(int,line.strip().split(",")[1:])
                checks(prev,j,h,values)
                amount+=1
    assert amount
    print(f"Checked {amount} rows of symmetry counts from {path}.")


def small(prev,last):
    w=bytearray([1])
    transitions=actions(2*last)
    tested=0
    for j in range(1,last+1):
        w=integrate(integrate(w*2,1),1)
        for h,c in cyclic(w,2*j):
            if h<2:
                continue
            flip=3<<(h-1)
            mask=(1<<h)-1
            def R(k):
                i=k&1
                return i+2*(mask^(transitions[i][k//2]&mask))
            for k in c:
                assert c[k]==c[k^flip]==c[R(k)]==c[R(k)^flip]
            special=[]
            for k in range(2<<h):
                t=R(k)
                assert R(t)==k and R(k^flip)==t^flip
                if k<1<<h and t in (k,k^flip):
                    special.append(k)
                tested+=1
            assert sorted(axes(h))==special
            checks(prev,j,h,[c[i] for i in axes(h)])
    print(f"Checked both involutions on {tested:,} keys and every exceptional count through round {last}.")


def missing(path):
    by=defaultdict(set)
    for r in rows(path):
        j,h,k=map(int,r.values())
        assert k not in by[j,h]
        by[j,h].add(k)
    for (j,h),s in by.items():
        assert h>=2
        flip=3<<(h-1)
        # Only a short list needs individual expansions.
        if len(s)>1000:
            print(f"Round {j}, height {h}, {len(s)} missing keys, skipping long reversals.")
            continue
        mask=(2<<h)-2
        parts=set()
        for k in s:
            if k!=min(k,k^flip):
                assert k^flip in s
                continue
            u=(tile(h,k)[1]^mask)|(k&1)
            orbit=tuple(sorted({k,u,k^flip,u^flip}))
            assert set(orbit)<=s and len(orbit) in {2,4}
            parts.add(orbit)
        assert sum(map(len,parts))==len(s)
        print(f"Round {j}, height {h}, {len(s)} absent keys, {len(parts)} orbits.")
        if len(parts)<=8:
            print(sorted(parts))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--log",type=Path,nargs="+",default=[])
    p.add_argument("--missing",type=Path,default=DATA/"tree_lost23.csv")
    a=p.parse_args()
    prev={int(r["j"]):int(r["sum"])-int(r["length"]) for r in rows(DATA/"odd_circles.csv")}
    odd_table(prev)
    small(prev,8 if a.extended else 5)
    missing(a.missing)
    for f in a.log:
        saved(prev,f)
