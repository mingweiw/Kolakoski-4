#!/usr/bin/env python3
"""Certify resets by concatenating shifted tiles as bit sets."""
from argparse import ArgumentParser
from csv import reader
from functools import lru_cache
from itertools import product
from pathlib import Path
from verify_cut_walk import child, transport
from verify_walk_law import E, WORDS, flip, left

HERE=Path(__file__).resolve().parent


def advance(before,d):
    pattern="2020"  # Read in the expansion direction.
    if before==4:
        return 4
    s=pattern[:before]+str(d)
    return max(j for j in range(5) if s.endswith(pattern[:j]))


AUTO=[[advance(st,t) for t in range(3)] for st in range(5)]


@lru_cache(None)
def tile(d,f):
    # Also return the next tile's list of entering colors. The five
    # integers are hit sets for each initial pattern-matching state.
    if not f:
        return (),1,(0,0,0,0,1)
    c=f[0]
    g,width,a=tile(3-c,f[1:])
    masks=[a[AUTO[k][d-1]] for k in range(5)]
    if d==2:
        g,m,b=tile(c,g)
        for k in range(5):
            masks[k]|=b[AUTO[k][2]]<<width
        width+=m
    return (3-c,)+g,width,tuple(masks)


def profile(f):
    v=[1]
    gaps=b""
    for c in f:
        v=transport(gaps,v)
        gaps=child(gaps,3-c)
    masks={}
    for i,x in enumerate(v):
        masks[x]=masks.get(x,0)|(1<<i)
    return v,masks


def total(masks,flags):
    return sum(k*(v&flags).bit_count() for k,v in masks.items())


def matrix_check(h):
    # The count from the first site to every endpoint of the three
    # tiles is an entry of e M_w. Build the addresses without matrices.
    @lru_cache(None)
    def entries(w):
        return left(E,w)
    n=0
    for f in product((1,2),repeat=h):
        v,_=profile(f)
        for u in range(1,7):
            s="".join(str(1+((u>>i)&1)) for i in range(3))
            a=[(int(d),"",j) for j,d in enumerate(s)]
            for c in f:
                out=[]
                for d,w,j in a:
                    out.append((3-c,str(d-1)+w,j))
                    if d==2:
                        out.append((c,"2"+w,j))
                    c=3-c
                a=out
            assert len(a)>=len(v)+2
            ids=[WORDS.index(s[:i] if s[0]=="1" else flip(s[:i])) for i in (1,2,3)]
            for i,(_,w,j) in enumerate(a):
                assert entries(w)[ids[j]]==(v[i] if i<len(v) else 0)
                n+=1
    print("depth",h,"matrix counts",n,flush=True)


def count(h):
    positive=direct=mass=mass1=maximum=0
    minimum=lowest=2**h+1
    first=7<<h
    for index,f in enumerate(product((1,2),repeat=h)):
        v,masks=profile(f)
        for seed in range(1,7):
            g=f
            width=bits=0
            for i in range(3):
                g,k,hit=tile(1+((seed>>i)&1),g)
                bits|=hit[0]<<width
                width+=k
            assert len(v)+2<=width
            triple=bits&(bits>>1)&(bits>>2)
            a=total(masks,triple)
            b=total(masks,bits)
            assert 0<=a<=b<=2**h
            maximum=max(maximum,a)
            number=(seed<<h)+index
            if (a,number)<(minimum,first):
                minimum,first=a,number
            lowest=min(lowest,b)
            positive+=int(a>0)
            direct+=int(b>0)
            mass+=a
            mass1+=b
    return h,6<<h,positive,minimum,first,maximum,mass,direct,lowest,mass1


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=HERE/"data/walk_fixed.csv")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    with a.data.open() as f:
        lines=list(reader(f))[1:]
    rows=[tuple(map(int,r)) for r in lines]
    assert 15<=len(rows)<=19
    for j,r in enumerate(rows):
        h,n,k,l,i,u,m,t,y,b=r
        assert h==j and n==6<<h and 0<=k<=t<=n and 1<=i>>h<=6
        assert 0<=l<=u<=2**h and l<=y<=2**h and l*n<=m<=u*n and m<=b<=t*2**h
        assert (l>0)==(k==n) and (y>0)==(t==n)
    assert rows[14]==(14,98304,98304,5,27846,2060,37785456,98304,173,60526722)
    matrix_check(8 if a.extended else 5)
    for h in range(15 if a.extended else 8):
        assert count(h)==rows[h]
        if h>=10:
            print("depth",h,"cases",6<<h,"minimum",rows[h][3],flush=True)
    print("bit sets through",h,"all table bounds through",len(rows)-1,flush=True)


if __name__=="__main__":
    main()
