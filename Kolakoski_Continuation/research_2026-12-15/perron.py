#!/usr/bin/env python3
"""Exact small-degree and short power tests for the conditional growth rate."""
import argparse
from fractions import Fraction as F
from math import comb, gcd
from pathlib import Path
import subprocess
from verify_coverage import integers
from verify_complexity import DATA, compare, rows

Q = 32000
A, E = F(3, 2), F(1, 2*Q)
L, U = A-E, A+E
HEAD = "scaled,a1,a2,a3,a4,a5,a6,a7,a8"
CLASS = HEAD+",floor_x1e13,norm,trace"


def disk(coeff, radius):
    """Schur's strict unit disk test after rescaling. Highest coefficient first."""
    a, b = radius.numerator, radius.denominator
    t = [x*a**(len(coeff)-1-i)*b**i for i,x in enumerate(coeff)]
    while len(t)>1:
        if abs(t[-1]) >= abs(t[0]):
            return False
        z = [t[0]*t[i]-t[-1]*t[-1-i] for i in range(len(t)-1)]
        d = gcd(*z)
        t = [v//d for v in z]
    return True


def evaluate(a, x):
    y = 0
    for c in a:
        y = y*x+c
    return y


def power(s, d, high=U):
    """All possibilities for the minimal polynomial of the s-th power."""
    center, top = A**s, high**s
    num, den = center.numerator, center.denominator
    limit = int(den**d*(top-center)*(top+center)**(d-1))
    # The scaled value at num/den is odd. Each prefix fixes its
    # residue modulo the next power of den.
    def descend(p, total, target):
        j = len(p)
        if (target-total) % den**j:
            return
        bound = int(comb(d,j)*top**j)
        if j < d:
            for v in range(-bound, bound+1):
                add = v*den**j*num**(d-j)
                yield from descend(p+[v],total+add,target)
        else:
            constant = (target-total)//den**j
            if 0 < abs(constant) <= bound:
                q = p+[constant]
                if disk(q,top):
                    yield q
    for target in range(-limit,limit+1):
        if target % 2:
            yield from descend([1],num**d,target)


def degree_seven(high):
    """The remaining trace -5 at radius 3/2+1/56000."""
    base = 3**6
    limit = [int(7*high**i) for i in range(7)]
    assert base*sum(8*((high/A)**j-1) for j in range(1,7))<3
    def extend(a, sums, values, D, B, w, scaled, goal):
        j = len(a)
        if j == 7:
            assert (goal-scaled)%128 == 0
            c = (goal-scaled)//128
            if 0 < abs(c) <= int(high**7):
                yield a+[c]
            return
        off = -sum(sums[i]*a[j-i] for i in range(1,j))
        pred = sum(w[i]*values[j-i] for i in range(1,j))
        choices = range((off-limit[j])//j,(off+limit[j])//j+1) if j>1 else (5,)
        for v in choices:
            total = scaled+v*2**j*3**(7-j)
            if (goal-total)%2**(j+1):
                continue
            s = off-j*v
            if abs(s)>limit[j]:
                continue
            t = 2**j*3**(6-j)*s-base
            delta = D*t-pred
            if abs(delta)>=B:
                continue
            u = [0]+[(B*w[i]-delta*w[j-i])//D for i in range(1,j)]+[delta]
            assert (B*B-delta*delta)%D == 0
            assert all(D*u[i] == B*w[i]-delta*w[j-i] for i in range(1,j))
            yield from extend(a+[v],sums+[s],values+[t],B,(B*B-delta*delta)//D,
                              u,total,goal)
    head = 6*base+3
    for goal in (-1,1):
        yield from extend([1],[0],[head],1,head,[0],3**7,goal)


def short():
    # The direct norm bound through degree six even at the old precision.
    old = F(1, 2*8192)
    assert all(2**d*old*(3+old)**(d-1)<1 for d in range(1,7))
    assert 2**7*E*(3+E)**6 < 2
    # If the trace were >= -5, AM-GM would contradict the product >=500.
    mean = A*A+U*U-2*A*(-5-U)/6
    assert mean**3 < 500
    # Thus the trace is <= -6, so |p(-1)|<2. The scaled value mod 5 excludes 1.
    mean = 1+U*U+2*(-6-L)/6
    assert (1+U)*mean**3 < 2
    assert all((i-2**7*j)%5 for i in (-1,1) for j in (-1,1))
    # The slightly larger interval from the smooth-language bound.
    hi, lo = A+F(1,56000), A-F(1,56000)
    assert 2**7*(hi-A)*(A+hi)**6 < 2
    assert (A*A+hi*hi-2*A*(-4-hi)/6)**3 < F(56000,128)
    assert (1+hi)*(1+hi*hi+2*(-6-lo)/6)**3 < 2
    choices = list(degree_seven(hi))
    assert all(not disk(a,hi) or disk(a,lo) for a in choices)
    print(f"Extra trace -5 at Q=28000, {len(choices)} candidates all excluded")
    for s in range(2,10):
        for d in range(1,9//s+1):
            assert all(disk(p,lo**s) for p in power(s,d,hi)), (s,d)
    for s,d in ([(5,2),(6,2)] + [(s,1) for s in range(10,18)]):
        assert all(disk(p,L**s) for p in power(s,d)), (s,d)
    print("Excluded degrees through 7 and powers s>=2 with s times the degree at most 9")


def multiply(p, q):
    w = [a*b for a in p for b in q]
    return min(w),max(w)


def inside(a, interval):
    """Interval synthetic division by the isolated root, then a strict disk test."""
    # Enclose coefficients of the quotient in fixed-point integer intervals.
    # Use 64 fractional bits throughout, rounding outwards after products.
    unit = 1 << 64
    lo, hi = interval
    root = int(unit*lo), int(unit*hi)+1
    q = [(unit,unit)]
    for c in a[1:-1]:
        x, y = multiply(root,q[-1])
        q.append((x//unit+c*unit,-((-y)//unit)+c*unit))
    # For all roots other than the isolated one, demand modulus below L.
    n = len(q)-1
    r = [tuple(v*L.numerator**(n-i)*L.denominator**i for v in b)
         for i,b in enumerate(q)]
    while len(r)>1:
        assert r[0][0]>max(map(abs,r[-1]))
        t = []
        for i in range(len(r)-1):
            x,y = multiply(r[0],r[i])
            z,w = multiply(r[-1],r[-1-i])
            t.append((x-w,y-z))
        # Rescale by a common exact positive factor.
        norm = max(1,t[0][1]//unit)
        r = [(x//norm,-((-y)//norm)) for x,y in t]


def classify(candidates):
    assert int(2**8*E*(3+E)**7)==8
    assert int(U**8)==25
    assert [int(8*U**j) for j in range(1,8)]==[12,18,27,40,60,91,136]
    assert 81*sum(9*((U/A)**j-1) for j in range(1,8))+F(3,2) < 3
    assert Q*2**7*E*E*56*(2*U)**6<50
    assert 2*570**12 < 2**127
    found = []
    for k,*poly in candidates:
        a = [1,*poly]
        assert abs(k)<=7 and 256*evaluate(a,A)==k
        if not disk(a,U):
            continue
        lo, hi = L,U
        # Nonzero derivative of fixed sign throughout the test interval.
        der = [(8-i)*x for i,x in enumerate(a[:-1])]
        assert abs(evaluate(der,A))>E*56*(2*U)**6
        if evaluate(a,lo)*evaluate(a,hi)>0:
            continue
        assert evaluate(a,lo)<0<evaluate(a,hi)
        for _ in range(60):
            mid = (lo+hi)/2
            if evaluate(a,mid)<0:
                lo=mid
            else:
                hi=mid
        inside(a,(lo,hi))
        x=int(lo*10**13)
        assert x==int(hi*10**13)
        found.append((k,*poly,x,poly[-1],-poly[0]))
    assert len(set(found))==len(found)
    assert all(abs(row[-2])>1 and row[-1]<0 for row in found)
    return sorted(found,key=lambda r:r[-3])


def main(opt):
    short()
    if not opt.arithmetic:
        r, = (x for x in rows(DATA/"fixed_summary.csv")
              if x["mode"]=="stack_fixed" and int(x["h"])==33)
        assert int(r["q"])==Q and int(r["roots"])==2**33
        r, = (x for x in rows(DATA/"fixed_summary.csv")
              if x["mode"]=="final_fixed" and int(x["h"])==35)
        assert int(r["q"])==28000 and int(r["roots"])==2**34
    input_table = DATA/"perron_candidates.csv"
    if opt.bin:
        value = subprocess.check_output([str(opt.bin.resolve())])
        if opt.write:
            input_table.write_bytes(value)
        else:
            assert value==input_table.read_bytes()
    options = list(integers(input_table,HEAD))
    assert len(options)==len(set(options))==7126
    good = classify(options)
    assert len(good)==38 and min(abs(x[-3]-15*10**12) for x in good)>75_000_001
    compare(DATA/"perron_eight.csv", CLASS, good, opt.write)
    print(f"Degree eight, {len(good)} possibilities, all nonunits of negative trace")
    print(f"Closest scaled absolute distance from 3/2 exceeds "
          f"{min(abs(x[-3]-15*10**12)-1 for x in good)} / 10^13")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--arithmetic",action="store_true",help="test the specified interval alone")
    parser.add_argument("--bin",type=Path,help="executable perron to rerun the enumeration")
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    assert not args.write or args.bin
    main(args)
