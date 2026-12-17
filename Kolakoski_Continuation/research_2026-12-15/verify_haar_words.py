#!/usr/bin/env python3
"""Local flip, polynomial, and fixed-vertex tests in the phase groups."""
import argparse
from fractions import Fraction as Q
from random import Random

from verify_conjugacy import alphabet, mul, exp, pair, read
from verify_group import decoder
from verify_trace import DATA, by_height, moments


def polynomials(D, end):
    # coefficients in increasing powers
    q = [[1],[0,1]]
    p = [[2],[0,1]]
    for t in range(2,end+1):
        for out in [p,q]:
            x = [0]+out[-1]
            for i,a in enumerate(out[-2]):
                x[i] -= a*(D+int(out is q and t==2))
            out.append(x)
        if t%2==0:
            x = p[-1].copy()
            for row in q[:-1:2]:
                for i,a in enumerate(row):
                    x[i]+=(D-1)*a
            assert x==q[-1]
        x = D+1
        assert sum(v*x**i for i,v in enumerate(q[-1]))==(D+1)*D**(t-1)
        assert sum(v*x**i for i,v in enumerate(p[-1]))==D**t+1
    return q


def reduced(length):
    if length==0:
        yield ()
    else:
        for w in reduced(length-1):
            for i in (1,2,-1,-2):
                if not w or w[-1]!=-i:
                    yield w+(i,)


def traversal(start,w,perm):
    z = [start]
    for x in w:
        z.append(perm[x][z[-1]])
    return z


def direct_trace(h,length):
    p = {a:tuple(decoder(h,a,1,2)) for a in (1,2)}
    p.update({-a:exp(p[a],-1) for a in (1,2)})
    return sum(sum(i==j for i,j in enumerate(mul(*(p[v] for v in w))))
               for w in reduced(length))


def traces(literal):
    raw = by_height(DATA/"phase_trace.csv")
    t = len(next(iter(raw.values())))-1
    q = polynomials(3,2*t)
    full = [2*16**i for i in range(t+1)]  # height one
    out = ["h,length,words,vertices,fixed,odd_trace"]
    for h,record in raw.items():
        odd = [2*b for b in moments(record)]
        assert len(full)==len(odd)
        full = [x+y for x,y in zip(full,odd)]
        for l in range(2,2*t+1,2):
            count = 4*3**(l-1)
            def trace(x):
                return sum(b*a for b,a in zip(q[l][::2],x))
            fixed, signed = trace(full),trace(odd)
            assert 0<=fixed<=count*2**h and abs(signed)<=count*2**(h-1)
            if h<=5 and l<=literal:
                assert fixed==direct_trace(h,l)
            out.append(f"{h},{l},{count},{2**h},{fixed},{signed}")
    return "\n".join(out)+"\n"


def toggles(P,h,n,rng):
    # h+1 bits, integer addresses with first bit low.
    y = pair(*alphabet(P,1))
    v = pair(y,exp(y,-1))
    u = pair(v,exp(v,-1))
    assert u == tuple(i^8 for i in range(16))
    generators = alphabet(P,h+1)
    mask = (1<<(h-3))-1
    good,close,inverse = 0,0,0
    for _ in range(n):
        p = {}
        for i in (1,2):
            p[i]=mul(*(rng.choice(generators) for _ in range(rng.randint(1,9))))
            p[-i]=exp(p[i],-1)
        w=[]
        for _ in range(rng.randint(1,14)):
            w.append(rng.choice([a for a in p if not w or w[-1]!=-a]))
        z=traversal(rng.randrange(1<<(h+1)),w,p)
        j=c=len(w)//2
        assert max(j,len(w)-j)<=(len(w)+1)//2
        if any(k!=j and (x^z[j]) & mask==0 for k,x in enumerate(z)):
            continue
        g=tuple(i^(1<<h) if not ((i^z[j])&mask) else i for i in range(1<<(h+1)))
        assert read(P,g) == (0,0,0)
        a=w[c]
        p[a]=mul(g,p[a])
        p[-a]=exp(p[a],-1)
        expect=[x^((1<<h) if k>c else 0) for k,x in enumerate(z)]
        assert traversal(z[0],w,p)==expect
        good+=1
        inverse+=w[c]<0
        close+=((z[0]^z[-1]) % (1<<h)==0)
    return good,close,inverse


def checks(extended):
    for d in range(3,22,2):
        polynomials(d,90)
    rng=Random(711823)
    samples = [toggles(P,h,600 if extended else 100,rng)
               for P in ((1,2),(4,1),(3,8)) for h in range(4,10 if extended else 8)]
    counts = [sum(row) for row in zip(*samples)]
    assert min(counts)>0
    print("Separated middle letters, closes and inverse occurrences",counts)
    v=Q(99999998,100000000)
    assert Q(3,4)*v**2>Q(74999997,100000000)>Q(1,3)
    assert (3*v+1/v)/4<1-Q(9,10**9)
    v=Q(778,1000)
    assert (3*v+1/v)/4<Q(90489,100000)
    assert v**2==Q(605284,10**6) and v**114>Q(3,4)**100
    return traces(8 if extended else 6)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    args=p.parse_args()
    result=checks(args.extended)
    path=DATA/"reduced_returns.csv"
    if args.write:
        path.write_text(result)
    assert path.read_text()==result
    print("Fixed and signed trace rows",len(result.splitlines())-1)
