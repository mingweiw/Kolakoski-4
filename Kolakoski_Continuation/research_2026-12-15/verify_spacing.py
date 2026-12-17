#!/usr/bin/env python3
"""Cross-check the search for gaps between occurrences of the all-2 key."""
from argparse import ArgumentParser
from collections import Counter
from csv import reader
from gzip import open as gzopen
from pathlib import Path

from canonical_cycle import actions, circle, depth_for
from fixed_stems import smooth
from verify_complexity import DATA, extend

HEADER = "lag,starts2,ends2,deep,max_h,ties,hash,driver"
SHALLOW = 17


def counts(n):
    # Second differences from the independent strong-word tree.
    diff = Counter({0:1})
    with gzopen(DATA/"strong_hist.csv.gz","rt") as stream:
        next(stream)
        for j,m,k in reader(stream):
            if int(m)>n:
                break
            diff[int(m)] += int(k)
    P = [1,2]
    for i in range(n-1):
        P.append(2*P[-1]-P[-2]+diff[i])
    return P


def literal(x):
    t = 0
    while len(x)%2 == 0:
        x = extend(x,2)
        t += 1
        assert t < 31
    return t


def check_circle(table,n):
    k,_ = depth_for(n+1)
    seq = bytes(circle(k,other=True))
    size = len(seq)
    seq += seq[:n]
    trials = 0
    for j in range(2,n+1,2):
        candidates = sorted({seq[i:i+j+1] for i in range(size) if seq[i]==2})
        valid = [(literal(u[:-1]),u[:-1]) for u in candidates if u[-1]==2]
        trials += len(valid)
        best = max(a for a,u in valid)
        ties = [u for a,u in valid if a==best]
        code = 0
        for u in ties:
            v = 0
            for x in u[-24:]:
                v = v*2+x-1
            code = (code*1000000007+v)%(1<<64)
        x = "".join(map(str,ties[0]))
        assert table[j] == (len(candidates),len(valid),sum(a>=SHALLOW for a,u in valid),
                            best,len(ties),code,x)
    print(f"All fields through gap {n}, {trials:,} literal expansions from a canonical circle.")


def witnesses(table,cap):
    # Read each reversed word, with every initial color 1. This computes
    # the inverse of phase transport conjugated by complementation.
    bit = 16
    fast = actions(bit)

    def drive(x,h,d):
        if h<=bit:
            return fast[d][x]&((1<<h)-1)
        a = x&1
        y = drive(x>>1,h-1,a)
        if d:
            y = drive(y,h-1,a)
        return (1-a)+2*y

    P = counts(max(table)+1)
    with (DATA/"returns.csv").open() as f:
        next(f)
        old = {int(r[0]):tuple(map(int,r[2:4])) for r in reader(f) if r[1]=="1"}
    records = []
    for j in range(2,max(table)+1,2):
        start,end,deep,h,ties,code,s = table[j]
        assert 1<=ties<=end<=start and 0<=code<2**64
        assert len(s)==j and set(s)<={"1","2"} and s[0]=="2" and smooth(s+"2")
        assert 2*start==P[j+1], (j,start,P[j+1])
        if j in old:
            assert old[j]==(2*start,2*end)
        assert 1<=h<cap and 0<=deep<=end and bool(deep)==(h>=SHALLOW)
        assert h<SHALLOW or ties<=deep
        if ties==1:
            assert code==int(s[-24:].translate(str.maketrans("12","01")),2)
        x = 0
        for c in s[::-1]:
            x = drive(x,h+1,int(c)-1)
        # Exactly the first h colors are fixed, and bit h is changed.
        assert x==1<<h, (j,h,x)
        if not records or h>records[-1][1]:
            records.append((j,h))
    print(f"Reversed all {len(table):,} witnesses. Records",records)
    print(f"{sum(r[1] for r in table.values()):,} candidates, {sum(r[2] for r in table.values()):,} deep.")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--path",type=Path,default=DATA/"initial_spacing.csv")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--cap",type=int,default=46)
    a = p.parse_args()
    table = {}
    with a.path.open() as f:
        assert next(f).strip()==HEADER
        for r in reader(f):
            j = int(r[0])
            assert j==2*len(table)+2 and len(r)==8
            table[j] = (*map(int,r[1:-1]),r[-1])
    witnesses(table,a.cap)
    check_circle(table,min(86 if a.extended else 32,max(table)))


if __name__=="__main__":
    main()
