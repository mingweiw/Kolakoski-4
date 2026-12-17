#!/usr/bin/env python3
"""Finite square classification, maximum match for each lag and W,K witnesses."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import groupby, product
from pathlib import Path

from early_cuts import Sums
from verify_complexity import DATA, compare


BOUND = 55
HEAD = "lag,roots,max_match,root,squares,overlaps"
ROOTS = "lag,root,max_match,first_W,first_K"
LIMIT = 1 << 22


@lru_cache(160000)
def smooth(word):
    while len(word)>1:
        d = [sum(1 for _ in g) for _,g in groupby(word)]
        if max(d)>2:
            return False
        word = bytes(d[int(d[0]==1):len(d)-int(d[-1]==1)])
    return True


def layers(stop):
    layer = [b""]
    for n in range(1,stop+1):
        layer = [w+c for w in layer for c in (b"\1",b"\2") if smooth(w+c)]
        assert layer and len(layer)==len(set(layer))
        yield layer


def digits(word):
    return "".join(map(str,word))


def extend(w):
    # For a positive p two matching copies of length n at distance p
    # force the entire p+n word from its initial p letters, even for n>p.
    p=len(w)
    def check(n):
        return smooth((w*((n+p-1)//p+1))[:p+n])
    lo,hi = 0,3*p
    assert not check(hi)
    while hi-lo>1:
        m=(lo+hi)//2
        if check(m):
            lo=m
        else:
            hi=m
    assert check(lo) and not check(lo+1)
    return lo


def test_windows(known,limit):
    # Scan actual letters without using derivatives or periodic extension.
    seq=Sums()
    seq.generate(limit+2*BOUND+8)
    w=seq.letters[:limit+2*BOUND+8]
    lengths=[]
    for lag,_,n,*_ in known:
        prev=0
        largest=0
        for i in range(limit+2*BOUND+8-lag):
            prev=prev+1 if w[i]==w[i+lag] else 0
            assert prev<=n
            largest=max(largest,prev)
        lengths.append(largest)
    assert all(a<=b[2] for a,b in zip(lengths,known))
    return sum(a==b[2] for a,b in zip(lengths,known))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--words",type=int,help="only emit all sorted words at this length")
    args = p.parse_args()
    if args.words:
        assert 1<=args.words<=BOUND
        for layer in layers(args.words):
            pass
        for w in layer:
            print(digits(w))
        return
    seq=Sums()
    seq.generate(LIMIT+2*BOUND)
    W=bytes(seq.letters)
    K=b"\1"+W
    result,examples=[],[]
    for k,layer in enumerate(layers(BOUND),1):
        if k<=12 and args.extended:
            assert layer==[bytes(t) for t in product((1,2),repeat=k) if smooth(bytes(t))]
        values=[extend(x) for x in layer]
        best=max(values)
        root=layer[values.index(best)]
        count=sum(n>=k for n in values)
        more=sum(n>k for n in values)
        assert 3*best<=5*k
        if k>=28:
            assert best<=k-15
        result.append((k,len(layer),best,digits(root),count,more))
        for w,n in zip(layer,values):
            if n<k:
                continue
            a,b=W.find(2*w),K.find(2*w)
            assert 0<=a<LIMIT and b in (0,a+1)
            assert W[a:a+2*k]==K[b:b+2*k]==w+w
            examples.append((k,digits(w),n,a,b))
    assert Counter(x[0] for x in examples)=={1:2,2:2,3:6,9:12,27:24}
    assert result[2][2]==5 and W.find(b"\1\2\1\1\2\1\1\2")>=0
    compare(args.data/"short_periods.csv",HEAD,result,args.write)
    compare(args.data/"smooth_squares.csv",ROOTS,examples,args.write)
    print("Exhausted",sum(x[1] for x in result),"roots at lags 1 through",BOUND)
    print("All 46 squares occur by prefix sizes",
          max(x[3]+2*x[0] for x in examples),max(x[4]+2*x[0] for x in examples))
    print("Minimum gap for lags 28 through 55",min((r[0]-r[2],r[0]) for r in result[27:]))
    if args.extended:
        print("Literal prefix attains the maximum for",test_windows(result,1<<17),"lags.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
