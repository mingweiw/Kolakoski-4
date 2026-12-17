#!/usr/bin/env python3
"""Finite checks of the before-expansion probability and the two path estimates."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import verify_marked_letter as t

ETA=F(1,8)
# 1+2c is a rational upper bound on exp(c) here.
WEIGHT=1+ETA**2/32


@lru_cache(None)
def test(bits,i,m):
    entries,at=t.local(bits,i)
    p=Counter(entries)
    d=m+1
    q=Counter(v[:-d] for v in entries)
    fail={v:p[v]*(1<<d)>q[v[:-d]]*(1+ETA) for v in p}
    return tuple(fail[entries[j]] for j,_ in at)


def compare(bits,m,indices,tallies):
    """Directly count the target types at pre-expansion positions and output slots."""
    symbols,at=t.local(bits,m)
    n=len(symbols)
    whole=len(at)
    d=m+1
    z=F(whole,n)/t.Q**m
    success=[False]*n
    for i in indices:
        passing={}
        row=test(bits,i,m)
        for x,(j,_) in enumerate(at):
            assert passing.setdefault(j,not row[x])==(not row[x])
        for j,s in passing.items():
            success[j]|=s
    good=Counter(y for y,s in zip(symbols,success) if s)
    assert all(count*(1<<d)<=n*(1+ETA) for count in good.values())
    tallies["target_tests"]+=1<<d
    labels=Counter(symbols)
    tv=sum(max(0,F(count,whole)-F(1,2*3**m))*t.length(y) for y,count in labels.items())
    small=z<1-ETA
    joint=tuple(small or not success[j] for j,_ in at)
    if not small:
        assert all(count*2*3**m<=whole*(1+ETA)/(1-ETA) for count in good.values())
    assert tv<=3*ETA+F(sum(joint),whole)
    tallies["small_ratios"]+=small
    tallies["slot_checks"]+=whole
    return joint


def path(bits,k,m,indices,tallies):
    vals,ordinals=t.local(bits,k)
    mult=Counter(vals)
    n=len(vals)
    h=len(bits)-1
    first=bits[:h-k+1]
    assert t.length(first)==n
    z=t.X(bits,h)/t.X(bits,h-k)
    assert z==F(t.length(bits),n)/t.Q**k
    # Path tests computed from the prefixes of the type counts.
    d=m+1
    count=Counter()
    small=0
    used=set()
    for i in indices:
        reduced=bits[:h-k+i+1]
        row,_=t.local(reduced,i)
        assert row==tuple(v[:i+1] for v in vals)
        p=Counter(row)
        q=Counter(v[:-d] for v in row)
        for v in mult:
            count[v]+=p[v[:i+1]]*(1<<d)>q[v[:i-m]]*(1+ETA)
        ratio=t.X(bits,h-k+i)/t.X(bits,h-k+i-m)
        small+=ratio<1-ETA
        span=set(range(i-m+1,i+1))
        assert not used.intersection(span)
        used.update(span)
    # Compare the score using upward dyadic square roots. The constant
    # 1 on the right is scaled by t.UNIT, including the equality cases.
    moment=sum(t.upward(F(c,n*(1<<(k+1))))*WEIGHT**count[v]
               for v,c in mult.items())
    assert moment<=t.UNIT
    tallies["inner"]+=1
    tallies["length_events"]+=small
    outer_summand=t.upward(z)*t.X(bits,h-k)*WEIGHT**small
    return tuple(count[vals[j]] for j,_ in ordinals),small,outer_summand


def experiment(n,k,m,tallies):
    d=m+1
    full=tuple(range(k,m-1,-d))
    S=min(k-m,n-k)
    # The finite argument works for any such S, so also allow longer
    # suffix tests than the asymptotic choice k//4 in the paper.
    subset=tuple(i for i in full if i>=k-S)
    records={}
    for h in range(n-S,n+1):
        outer=0
        for bits in t.words(h+1):
            joint=compare(bits,m,subset,tallies)
            counts,small,term=path(bits,k,m,full,tallies)
            outer+=term
            trits=t.hierarchy(bits)[2]
            for j,a in enumerate(trits):
                val=(joint[j],counts[j],small)
                assert records.setdefault(a,val)==val
        assert outer<=(1<<(h+1))*t.UNIT
        tallies["outer"]+=1
    assert len(records)==sum(3**h for h in range(n-S,n+1))
    for r in product(range(3),repeat=n):
        for s in range(S+1):
            ok,one,two=records[r[s:]]
            later=[records[r[u:]] for u in range(s,S+1,d)]
            if ok:
                assert sum(v[0] for v in later)<=one+two
                tallies["charges"]+=len(later)
        for L in range(len(full)+1):
            def event(s):
                joint,one,two=records[r[s:]]
                return joint and max(one,two)<=L
            hits=sum(event(s) for s in range(S+1))
            assert hits<=2*d*L
        tallies["strings"]+=1


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    args=p.parse_args()
    pairs=[(4,2),(5,3),(6,4)]
    if args.extended:
        pairs.extend([(7,5),(8,5),(9,6)])
    for ordinary in (False,True):
        t.ORDINARY=ordinary
        for f in (test,t.hierarchy,t.length,t.X,t.local,t.smaller):
            f.cache_clear()
        tallies=Counter()
        for n,k in pairs:
            for m in range(min(3,k)+1):
                experiment(n,k,m,tallies)
        assert all(tallies[z]>0 for z in ("charges","length_events","small_ratios"))
        print("ordinary" if ordinary else "shifted",dict(tallies),flush=True)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
