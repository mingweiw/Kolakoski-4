#!/usr/bin/env python3
"""Independent checks of the parity-list calculation for the boundary walk."""
from argparse import ArgumentParser
from collections import Counter
from csv import DictReader
from pathlib import Path
from verify_cut_walk import word

HERE = Path(__file__).resolve().parent


def sign(m,i):
    return 1-2*((m&i).bit_count()%2)


def advance(i,h,d):
    # Actually expand the single input d in the requested colors.
    w = [d]
    for j in range(h):
        c = 1+((i>>j)&1)
        i ^= (len(w)&1)<<j
        u = []
        for x in w:
            u.extend([c]*x)
            c = 3-c
        w = u
    return i


def pred(k):
    out = [[None]*(1<<k) for _ in range(2)]
    for i in range(1<<k):
        for a in (1,2):
            j=advance(i,k,a)
            assert out[a-1][j] is None
            out[a-1][j]=i
    return out


def index(S,i,h):
    v=0
    for j in range(h):
        v|=(1-i%2)<<j
        i=S[i]
    return v


def literal(last,count):
    w,S=word(120_000)
    for i in range(1,count+1):
        a=Counter({i:1})
        for n in range(last):
            for m in range(1,8):
                h=m.bit_length()
                if n+h<=last:
                    yield (m,n,index(S,i,n+h)),sum(v*sign(m,index(S,j,h)) for j,v in a.items())
            b=Counter()
            for j,v in a.items():
                b[S[j]-1]+=v
                b[S[j]]+=v
            a=b


def check(rows,last,count):
    assert len(rows)==sum(26-m.bit_length() for m in range(1,8))
    literals=list(literal(last,count))
    values={}
    inverse={k:pred(k) for k in range(1,last)}
    group={}
    for m in range(1,8):
        h=m.bit_length()
        v=[sign(m,i) for i in range(1<<h)]
        for n in range(26-h):
            d=n+h
            r=rows[m,n]
            assert r["states"]==1<<d and r["h"]==h
            a,z,j,s=[r[t] for t in ("maximum","signed","first","sum_squares")]
            assert abs(z)==a<=1<<n and 0<=j<1<<(d-1)
            assert 2*a*a<=s<=a*a*(1<<d)
            assert s%(2 if n==0 else 8)==0
            if n:
                prev=rows[m,n-1]
                assert a<=2*prev["maximum"] and s<=8*prev["sum_squares"]
                assert z%2==0
            if m==1 and n:
                assert a==s==0
            if d>last:
                continue
            assert len(v)==1<<d and sum(v)==0
            assert all(v[i]==-v[i+(1<<(d-1))] for i in range(1<<(d-1)))
            assert max(map(abs,v))==a and sum(t*t for t in v)==s
            assert v[j]==z and j==next(i for i,t in enumerate(v) if abs(t)==a)
            values[m,n]=v
            if d<last:
                p=inverse[d]
                v=[v[i]+v[p[b][i]] for i in range(1<<d) for b in (1,0)]
        group[m]=[rows[m,j]["maximum"] for j in range(26-h)]
    for (m,n,i),a in literals:
        assert values[m,n][i]==a
    assert group[2]==group[3]
    print("verified",len(rows),"rows, literal integrations through",last,
          "signed samples",len(literals),flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--data",type=Path,default=HERE/"data"/"walk_phases.csv")
    args=p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    with args.data.open() as f:
        data=[{k:int(v) for k,v in r.items()} for r in DictReader(f)]
    rows={(r["mask"],r["steps"]):r for r in data}
    assert len(rows)==len(data)
    check(rows,13 if args.extended else 9,64 if args.extended else 12)


if __name__=="__main__":
    main()
