#!/usr/bin/env python3
"""Rebuild intervals and the remaining colors without phase permutations."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from csv import DictReader
from itertools import accumulate
from pathlib import Path

from verify_complexity import direct_counts, extend

DATA = Path(__file__).resolve().parent / "data"
LENGTHS = [0,1,3,6,10,16,25,38,58,88]


def observed(k,n,f,keys):
    # The right endpoint follows ordinary cuts. Record the letters
    # strictly to its left, beginning at the leftmost reachable site.
    w = b""
    for i in range(n):
        c = 1 + ((f >> i)&1)
        left = 3-c if len(w)%2 else c
        w = bytes([3-left]) + extend(w,left)
    pos = range(len(w)+1)
    if keys:
        assert n>=1
        out = [d-1 for d in w] + [c-1]
    else:
        out = [0]*len(pos)
    for j in range(int(keys),k):
        c = 1+((f >> (n+j-int(keys)))&1)
        for s,p in enumerate(pos):
            out[s] |= ((c-1)^((len(w)-p)&1)) << j
        if j+1<k:
            starts = list(accumulate(w,initial=0))
            pos = [starts[p] for p in pos]
            w = extend(w,3-c if len(w)%2 else c)
    return set(out)


def rows(path):
    with path.open() as src:
        for r in DictReader(src):
            yield tuple(map(int,r.values()))


def check_group(records,k,keys,targets,exhaustive):
    prev = None
    for i,(depth,n,N,bad,pairs,least,witness,missing) in enumerate(records):
        assert depth==k and n==i+int(keys) and N==1<<(k+i)
        assert 0<=bad<=N and 0<=least<=len(targets)
        assert bad<=pairs<=bad*(len(targets)-least)
        assert (bad==0)==(least==len(targets))
        assert witness < N and 0<=witness
        if prev:
            b,p,l = prev
            assert b>0 and bad<=2*b and pairs<=2*p and least>=l
        prev = bad,pairs,least
        miss = targets-observed(k,n,witness,keys)
        assert min(miss,default=0)==missing and len(miss)==len(targets)-least
        if not bad:
            assert witness==0
        if exhaustive:
            tally = Counter()
            first = {}
            for f in range(N):
                omitted = targets-observed(k,n,f,keys)
                tally[len(omitted)] += 1
                first.setdefault(len(omitted),(f,min(omitted,default=0)))
            assert N-tally[0]==bad and sum(j*t for j,t in tally.items())==pairs
            assert len(targets)-max(tally)==least and first[max(tally)]==(witness,missing)
    assert prev and prev[0]==0
    return records[-1][1]


def check_file(data,keys,limit):
    groups = defaultdict(list)
    for r in rows(data/("walk_keys.csv" if keys else "walk_reach.csv")):
        groups[r[0]].append(r)
    assert list(groups)==list(range(3 if keys else 1,9))
    out = {}
    for k,rs in groups.items():
        out[k] = check_group(rs,k,keys,set(range(1<<k)),k<=limit)
    print("First full steps", "with seed" if keys else "colors only", out)
    return groups


def check_parts(data,keys):
    parts = defaultdict(list)
    for low,count,*r in rows(data/("walk_key_parts9.csv" if keys else "walk_parts9.csv")):
        assert count==16 and r[0]==9
        parts[low].append(r)
    assert list(parts)==list(range(0,128,16))
    last = []
    for low,rs in parts.items():
        targets = {i for i in range(512) if low<=i%128<low+16}
        last.append(check_group(rs,9,keys,targets,False))
    print("First full steps for each group of 64 targets", "with seed" if keys else "colors only", last)
    totals = Counter()
    for rs in parts.values():
        for _,n,_,_,m,*_ in rs:
            totals[n] += m
    assert totals[max(last)]==0 and totals[max(last)-1]>0
    print("Missing pairs one step earlier", totals[max(last)-1])
    return max(last)


def blocks(data,colors,keys,ninth,limit):
    # Enumerate all padded outputs and the words inside each separately.
    sizes = list(direct_counts(LENGTHS[limit]))
    maxima = {h:M for h,_,_,M,*_ in rows(data/"single_levels.csv")}
    for h,_,_,M,*_ in rows(data/"single31.csv"):
        maxima[h] = M
    assert maxima[31]==1694147
    strong = {h+1:m for h,_,m,*_ in rows(data/"strong_levels.csv")}
    strong[0] = 0
    a,b = [b""],[b"\1",b"\2"]
    for k in range(1,limit+1):
        a = [extend(s,c,True) for s in a for c in (1,2)]
        if k>1:
            b = [extend(s,c,True) for s in b for c in (1,2)]
        L = LENGTHS[k]
        assert L==strong[k-1]+1
        for words,r in [(a,2),(b,1)]:
            assert len(set(words))==len(words)==1<<k
            counts = Counter()
            for w in words:
                counts.update({w[i:i+L] for i in range(len(w)-L+1)})
            assert len(counts)==sizes[L][0] and min(counts.values())==r
        if k<3:
            steps = next(n for n in range(1,5) if all(
                len(observed(k,n,f,True))==1<<k for f in range(1<<(n+k-1))))
        elif k<=8:
            steps = keys[k][-1][1]
        else:
            steps = ninth
        if k<=8:
            suffices = min(row[1]+1 for row in colors[k] if row[5]>=(1<<k)-1)
            assert steps<=suffices
        h = k+steps-1
        print("colors",k,"length",L,"words",sizes[L][0],
              "height",h,"interval",maxima[h]-1)


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--data",type=Path,default=DATA)
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    limit = 4 if args.extended else 3
    colors = check_file(args.data,False,limit)
    keys = check_file(args.data,True,limit)
    ordinary = check_parts(args.data,False)
    ninth = check_parts(args.data,True)
    assert ninth==23 and ordinary==23
    blocks(args.data,colors,keys,ninth,9 if args.extended else 8)


if __name__=="__main__":
    main()
