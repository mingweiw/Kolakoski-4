#!/usr/bin/env python3
"""Integer certificate for a lower edge of the absolute phase spectrum.

The denominator of each transition is a power of two. All matrix-vector
products below use unbounded integers with no rounding. To test a different
witness pass its path to --input.
"""
import argparse
import gzip
import json
from fractions import Fraction as Q
from itertools import product
from operator import mul
from pathlib import Path

from verify_returns import expand

HERE = Path(__file__).resolve().parent
DEFAULT = HERE/"data"/"phase_edge.json.gz"
INVERSE = (1,0,2)  # X, inverse X, flip


def arcs(k):
    """The true k-step sections, written over X, X^-1, F using Z=X F X."""
    words = list(product((1,2),repeat=k))
    keys = {w:i for i,w in enumerate(words)}
    for i,phi in enumerate(words):
        for a in (1,2):
            seq,end = expand((a,),phi)
            w = tuple(t for s in seq for t in ((0,) if s==1 else (0,2,0)))
            assert all(INVERSE[g]!=u for g,u in zip(w,w[1:]))
            yield i,keys[end],w


def dot(a,b):
    return sum(map(mul,a,b))


def norm_bound(blocks,scale):
    """Check scale^2 I - J*J > 0 using row sums in the integer Gram matrix."""
    cols = list(zip(*(row for block in blocks for row in block)))
    sums = [0]*len(cols)
    for i,v in enumerate(cols):
        sums[i]+=dot(v,v)
        for j in range(i):
            d = abs(dot(v,cols[j]))
            sums[i]+=d
            sums[j]+=d
    assert max(sums)<scale**2
    return scale**2-max(sums)


def load(path):
    with gzip.open(path,"rt") as f:
        x = json.load(f)
    k,b,sizes = x["height"],x["bits"],x["sizes"]
    assert type(k) is int and k>=1 and type(b) is int and b>=1
    assert len(sizes)==3 and all(type(r) is int and r>0 for r in sizes)
    vectors = x["vectors"]
    assert len(vectors)==2**k and len(x["operators"])==3
    for v in vectors:
        assert len(v)==3 and list(map(len,v))==sizes
        assert all(type(t) is int for block in v for t in block)
    for g,blocks in enumerate(x["operators"]):
        assert len(blocks)==3
        for j,block in enumerate(blocks):
            assert len(block)==(0 if j==INVERSE[g] else sizes[j])
            assert all(len(row)==sizes[g] and all(type(t) is int for t in row) for row in block)
    return k,b,vectors,x["operators"]


def step(t,u,ops):
    v = u[t]
    assert v
    return [[dot(row,v) for row in block] for block in ops[t]]


def inner(x,y):
    # An empty component is a zero block of the requisite dimension.
    return sum(dot(a,b) for a,b in zip(x,y) if a and b)


def correlation(w,x,y,ops):
    """Numerator of the sum over all splits of the geodesic word."""
    right = [y]
    for t in reversed(w):
        right.append(step(t,right[-1],ops))
    score = inner(x,right.pop())
    for g in w:
        x = step(INVERSE[g],x,ops)
        score += inner(x,right.pop())
    assert not right
    return score


def verify(path):
    k,b,vec,ops = load(path)
    print("Depth",k,"dimensions",list(map(len,vec[0])),"denominator 2^"+str(b),flush=True)
    for g,blocks in enumerate(ops):
        margin = norm_bound(blocks,1<<b)
        print("Gram margin",g,margin,flush=True)
    mass = sum(inner(x,x) for x in vec)
    assert mass>0
    total = Q()
    for i,j,w in arcs(k):
        total += Q(correlation(w,vec[i],vec[j],ops),1<<(b*len(w)))
    ratio = 2*total/mass
    assert 0<ratio<=4
    print("Unnormalized lower bound times 10^12, rounded down",int(10**12*ratio))
    if path.resolve()==DEFAULT:
        assert ratio>4*Q(90489,100000)
    return ratio


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,default=DEFAULT)
    verify(p.parse_args().input)
