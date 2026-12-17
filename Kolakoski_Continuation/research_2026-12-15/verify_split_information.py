#!/usr/bin/env python3
"""Rational enclosures for log-loss scores and independent-draw tail bounds."""
import argparse
import csv
from functools import lru_cache
from itertools import groupby
from math import factorial

from verify_complexity import DATA, compare

B = 10**40
TILT = 10**12
HEAD = ("depth,sites,score,per_site_floor_x1e15,poisson_floor_x1e15,"
        "tilt_x1e12,exponent10")


def mul(r,n):
    a,b = r
    return (a*n,b*n) if n >= 0 else (b*n,a*n)


def add(*args):
    return sum(a for a,b in args),sum(b for a,b in args)


def div(r,n):
    assert n>0
    return r[0]//n,-((-r[1])//n)


def fixed(n):
    return n,n


def log_unit(a,b):
    # log((1+a/b)/(1-a/b)), 0 <= a/b <= 1/3
    assert 0 <= a*3 <= b
    lower = sum((2*B*a**i)//(i*b**i) for i in range(1,101,2))
    return lower,lower+51


@lru_cache(None)
def ln(n):
    assert n >= 1
    k = n.bit_length()-1
    v = 1 << k
    return add(mul(log_unit(1,3),k),log_unit(n-v,n+v))


def exp_box(z):
    # e^z for z given on the integer scale B. Degree 64 and
    # e^4*4^65/65! < 1/B. Signed Horner evaluation with interval endpoints.
    assert abs(z) <= 4*B
    r = fixed(B)
    for k in range(64,0,-1):
        r = add(fixed(B),div(mul(r,z),k*B))
    return r[0]-1,r[1]+1


@lru_cache(None)
def f(k):
    return mul(ln(k),k) if k else (0,0)


def g(a,b):
    return add(f(a),f(b),mul(f(a+b),-1),mul(ln(3),a+b),mul(ln(2),-b))


def score(row):
    return add(*(mul(f(i),int(n)) for i,n in enumerate(row["histogram"].split())))


@lru_cache(None)
def terms(which):
    for_power = []
    for k in range(48):
        if which == 0:
            for_power.append((k,1,factorial(k),f(k)))
        else:
            for b in range(k+1):
                den = 3**k*factorial(k-b)*factorial(b)
                for_power.append((k,2**b,den,g(k-b,b)))
    return for_power


@lru_cache(None)
def means(which):
    # The tail of k log k / k! from k=48 also costs < 1/B.
    lo = hi = 0
    e,factor = exp_box(-B)
    for k,num,den,r in terms(which):
        a,b = r
        a = max(a,0)
        lo += (e*num*a)//(den*B)
        hi += -((-factor*num*b)//(den*B))
    return lo,hi+1


def upper(which,theta,center):
    slope = (1050,236)[which]*(B//1000)
    z = 0
    assert 0 < abs(theta) <= TILT//100 and 0 < center < B
    for k,num,den,r in terms(which):
        r = add(r,fixed(-center-slope*(k-1)))
        q = div(mul(r,theta),TILT)[1]
        z += -((-exp_box(q-B)[1]*num)//den)
    return z+1  # k>=48


def rounded_down(r):
    a,b = r
    assert a <= b
    assert b-a < B//10**22
    # Use this as a lower bound, also within one last displayed unit.
    n = a//(B//10**15)
    assert b <= (n+1)*(B//10**15)
    return n


def bounds(which,n,Y):
    center = (5734,4056)[which]*(B//10000)
    avg = means(which)
    # The tilt is only a choice of test. Its optimality is not needed.
    scale = (339,198)[which]*(B//1000)
    theta = (Y[0]-avg[0])*TILT//scale
    theta = max(-TILT//100,min(TILT//100,theta))
    assert theta and theta*(Y[0]-avg[1]) > 0 and theta*(Y[1]-avg[0]) > 0
    M = upper(which,theta,center)
    obs = div(mul(add(Y,fixed(-center)),theta),TILT)[0]
    exponent = n*(obs-M+B)-B-div(ln(n),2)[1]
    return rounded_down(Y),rounded_down(avg),theta,max(0,exponent//ln(10)[1])


def records():
    with (DATA/"stopping_counts.csv").open() as stream:
        for key,group in groupby(csv.DictReader(stream),lambda r:int(r["depth"])):
            a,b,c = group
            assert (a["kind"],b["kind"],c["kind"]) == ("0","1","2")
            n = 2*3**key
            assert int(a["starts"])+int(b["starts"]) == int(c["starts"]) == n
            if key<17:
                continue
            y = score(c)
            z = add(score(a),score(b),mul(y,-1),mul(ln(3),n),
                    mul(ln(2),-int(b["starts"])))
            for which,r in enumerate((y,z)):
                yield (key,n,which,*bounds(which,n,div(r,n)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    assert 2*B*9 < 8*101*3**101
    assert 81*4**65*B < factorial(65)
    assert 36**100 < 48**99
    assert 12*B < 11*12**48
    assert 2*48**2*B < factorial(48)
    assert 0 < exp_box(-B)[0] and exp_box(0)[0] <= B <= exp_box(0)[1]
    results = list(records())
    assert len(results) >= 20
    compare(DATA/"split_information.csv",HEAD,results,args.write)
    for r in results:
        print(*r)
    print(len(results),"independent-draw bounds checked by integer arithmetic.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
