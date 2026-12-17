#!/usr/bin/env python3
"""Encode a shortest span of two initial blocks as one marked cut in W."""
from argparse import ArgumentParser
from itertools import product
from fixed_stems import smooth
from verify_complexity import DATA, rows, compare, extend
from verify_coverage import identify
from verify_returns import expand

HEADER = "h,height,phase,seed,left,width,lag,distance,letters"


def drivers(r):
    h,m = int(r["h"]),int(r["minimum"])
    if int(r["ties"])==1:
        yield r["driver"]
        return
    assert h==2 and m==9
    # Each of the two expansions grows length by at least 4/3.
    tied = []
    for d in range(2,m+1,2):
        for tail in product((1,2),repeat=d-1):
            v = (2,)+tail
            if not smooth(v+(2,)):
                continue
            z,end = expand(v,[2]*h)
            if end==(2,)*h and len(z)==m:
                tied.append("".join(map(str,v)))
    assert len(tied)==int(r["ties"]) and tied[0]==r["driver"]
    yield from tied


def targets(extended=False):
    sizes = {int(r["t"]):int(r["match"]) for r in rows(DATA/"odd_matches.csv")}
    initial = bytes([2])
    for r in rows(DATA/"spacing_distance.csv"):
        h = int(r["h"])
        width = sizes[h+1]-1
        initial = extend(initial,2)+bytes([2-len(initial)%2])
        assert len(initial)==width
        m = int(r["minimum"])
        for v in drivers(r):
            word = bytes(map(int,v+"2"))
            t,phase,seed,gap = identify(word)
            left = word[:gap]
            # Compute parities on a possibly much shorter left margin.
            # At large h, lengths and signs repeat across rows for fixed v.
            for j in range(h):
                phase |= (1-len(left)%2)<<(t+1+j)
                left = extend(left,2)
            H = h+t
            if extended or m<=200_000:
                distance = word[:-1]
                for _ in range(h):
                    assert len(distance)%2==0
                    distance = extend(distance,2)
                span = distance+initial
                assert len(distance)==m and span[:width]==initial
                assert identify(span)==(H,phase,seed,len(left))
            yield h,H,phase,seed,len(left),width,len(v),m,v


if __name__=="__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    records = list(targets(args.extended))
    compare(DATA/"spacing_targets.csv",HEADER,records,args.write)
    print(f"Encoded {len(records)} minimum spans, up to height {max(z[1] for z in records)}.")
