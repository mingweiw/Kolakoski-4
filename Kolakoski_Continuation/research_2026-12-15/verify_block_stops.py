#!/usr/bin/env python3
"""Check equal stopping strings in aligned blocks, with a raw prefix check."""
import argparse
import csv
from collections import Counter
from pathlib import Path
from verify_single_count import generate, terminal, types

HERE=Path(__file__).resolve().parent
HEAD="N,h,sites,blocks,pairs,distinct,site_histogram"
def size(h):
    return 2*3**h


def literal(n,h,w):
    # Read each forward string directly. Cache only facts about the
    # derivative of a string. No phase, offset, or tiling is used.
    cap=6*3**h>>h
    good={}
    hist=Counter()
    for b in range(0,size(n),size(h)):
        counts=Counter()
        for x in range(b,b+size(h)):
            for l in range(1,cap+1):
                v=w[x:x+l]
                if v not in good:
                    good[v]=terminal(v)==(h,1)
                if good[v]:
                    break
            assert len(v)==l and good[v]
            counts[v]+=1
        hist.update(counts.values())
    return [hist[j]*j for j in range(1,max(hist)+1)]


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--path",type=Path,default=HERE/"data/block_stops.csv")
    ap.add_argument("--extended",action="store_true")
    a=ap.parse_args()
    with (HERE/"data/capped_words.csv").open() as f:
        global6={int(r["N"]):r for r in csv.DictReader(f) if r["scale"]=="6"}
    with (HERE/"data/stopped_pairs.csv").open() as f:
        pair={(n,h):p for n,h,b,p in (map(int,r.values()) for r in csv.DictReader(f)) if b==h}
    with a.path.open() as f:
        assert next(f).strip()==HEAD
        rows=list(csv.reader(f))
    top=max(int(r[0]) for r in rows)
    assert 10<=top<=min(max(global6),32)
    through=10 if a.extended else 8
    maxh=top//3
    w,_=generate(size(through)+(6*3**maxh>>maxh)+4)
    for h in range(1,maxh+1):
        tv=types(h)
        cap=6*3**h>>h
        assert max(len(f) for _,f,_ in tv.values())<=cap
        # Check that every shifted slot decodes to a different stopping word.
        words={f[j:] for v,f,_ in tv.values() for j in range(len(v))}
        assert len(words)==size(h)
        if a.extended:
            # No earlier prefix reaches the singleton. A longer prefix
            # cannot lose an already retained top digit.
            assert all(terminal(s)==(h,1) and terminal(s[:-1])!=(h,1) for s in words)
    seen={}
    ref=direct=0
    print("N, h, mean global, mean local, local distinct fraction, global peak, local peak")
    for row in rows:
        n,h,d,b,p,u=map(int,row[:6])
        z=list(map(int,row[6].split()))
        assert (n,h) not in seen and d==size(n) and b*size(h)==d
        assert z[-1]>0 and all(t>=0 and t%i==0 for i,t in enumerate(z,1))
        assert sum(z)==d and sum(t*i for i,t in enumerate(z,1))==p
        assert sum(t//i for i,t in enumerate(z,1))==u
        if (n,h) in pair:
            assert p==pair[n,h]
            ref+=1
        if n==h:
            c=global6[n]
            assert [p,u,z[0],len(z)]==[int(c[k]) for k in ("pairs","distinct","unique","peak")]
        if n<=through and (n<=7 or h<=3):
            assert z==literal(n,h,w),(n,h)
            direct+=1
        if n//3==h:
            g=global6[n]
            print(n,h,f"{int(g['pairs'])/d:.9f}",f"{p/d:.9f}",f"{u/d:.9f}",g["peak"],len(z))
        seen[n,h]=(d,p,u,z)
    assert list(seen)==[(n,h) for h in range(1,maxh+1) for n in range(h,min(top,3*h+2)+1)]
    assert ref and direct
    # Cumulative samples for the same h are nested, with the same blocks.
    for (n,h),(_,p,u,z) in seen.items():
        if n>h:
            _,p0,u0,z0=seen[n-1,h]
            assert p>=p0 and u>=u0 and len(z)>=len(z0)
            assert all(i>=j for i,j in zip(z,z0))
    print("Rows",len(rows),"literal",direct,"pair table",ref,"through N",top)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O")
    main()
