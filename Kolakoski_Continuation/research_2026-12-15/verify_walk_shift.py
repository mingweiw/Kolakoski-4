#!/usr/bin/env python3
"""Move one site in a coded smooth ray and compute the walk-law density."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
from verify_walk_law import TRITS, E, P, col, left, dot
from verify_walk_words import guarded, trim

RESET="0202"


def move(d,w,step):
    """Carry to the first parent with another child in the given direction."""
    assert d in (1,2) and step in (-1,1)
    k=w.find("1" if step==1 else "2")
    if k<0:
        raise ValueError("the supplied digits stop before the next sibling")
    digits=[d]+[TRITS[int(t)][1] for t in w[:k]]
    t=list(w)
    t[k]="2" if step==1 else "1"
    dest=3-digits[k]
    for j in range(k-1,-1,-1):
        side,p=TRITS[int(w[j])]
        assert digits[j+1]==p
        color=3-digits[j] if side else digits[j]
        # The adjacent run has opposite color. Its first shifted child
        # therefore has the old run color, and a possible second the other.
        first=step==1 or dest==1
        t[j]=str(dest-1) if first else "2"
        dest=color if first else 3-color
    return dest,"".join(t),k+1


def density(d,w,step):
    new,after,k=move(d,w,step)
    end=w.find(RESET,k)
    if end<0:
        raise ValueError("supply the higher trits through a reset 0202 after the carry")
    h=end+len(RESET)
    a=left(E,w[:h])
    b=left(E,after[:h])
    assert a[0]>0 and b[0]>0 and not any(a[1:]+b[1:])
    return new,after,Fraction(b[0],a[0]),h


def raw_code(z,h):
    start=z[0]
    w=""
    for _ in range(h):
        side=int(z[0]!=z[1])
        z=trim(z)
        w+=str(TRITS.index((side,z[0])))
    assert len(z)==1
    return start,w


def all_tiles(h):
    for key in product((1,2),repeat=h+1):
        tile=[(key[0],"")]
        raw=[key[0]]
        for c in key[1:]:
            raw=guarded(raw,c)
            g=[]
            for d,w in tile:
                g.append((3-c,str(d-1)+w))
                if d==2:
                    g.append((c,"2"+w))
                c=3-c
            tile=g
        yield tile,raw


def verify(n):
    total=edges=0
    for h in range(n+1):
        seen=set()
        mass=0
        for tile,raw in all_tiles(h):
            subtotal=0
            weights=[]
            for i,(d,w) in enumerate(tile):
                assert (d,w)==raw_code(raw[i:],h) and (d,w) not in seen
                seen.add((d,w))
                subtotal+=col(w)[0]
                weights.append(col(w+RESET)[0])
            mass+=subtotal
            assert subtotal<=48*2**h
            for i,(d,w) in enumerate(tile):
                for step in (-1,1):
                    j=i+step
                    if not 0<=j<len(tile):
                        assert ("1" if step==1 else "2") not in w
                        continue
                    d1,w1=tile[j]
                    x,t,r,k=density(d,w+RESET,step)
                    assert (x,t)==(d1,w1+RESET)
                    assert r==Fraction(weights[j],weights[i]) and k<=h+4
                    assert dot(left(E,t),P)*r.denominator==dot(left(E,w+RESET),P)*r.numerator
                    edges+=1
        assert len(seen)==2*3**h and mass==32*4**h
        total+=len(seen)
    assert density(2,"100202",1)==(1,"200202",Fraction(2,3),6)
    assert density(1,"200202",-1)==(2,"100202",Fraction(3,2),6)
    print("depth",n,"addresses",total,"directed shifts",edges,flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--digit",type=int,choices=(1,2))
    p.add_argument("--trits",help="nearest first")
    p.add_argument("--step",type=int,choices=(-1,1),default=1)
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    if a.trits is not None or a.digit is not None:
        if not a.digit or not a.trits or set(a.trits)-set("012"):
            p.error("provide --digit 1 or 2 and --trits using symbols 012")
        try:
            d,w,r,k=density(a.digit,a.trits,a.step)
        except ValueError as e:
            p.error(str(e))
        print("image digit",d,"trits",w,"density",r,"using",k,"trits")
    else:
        verify(9 if a.extended else 5)


if __name__=="__main__":
    main()
