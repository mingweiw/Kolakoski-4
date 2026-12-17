#!/usr/bin/env python3
"""Check the two phase contrasts at exact prefix endpoints and within runs."""
import argparse
from collections import Counter
from itertools import groupby

from phase_coverage import generators
from verify_clocks import HEAD, labels, literal
from dyadic import HEADER
from verify_complexity import DATA, compare
from verify_coverage import integers


def check(h, stop):
    # Compare a prefix of the driver with its actual expansion.
    w,s = literal(stop+2,h+1)
    top = list(labels(s,stop+1,h+1))
    bot = list(labels(s,s[stop]+1,h))
    perm = generators(h)
    m = 2 << h
    advance = [(perm[k%2][k//2]<<1)+(k%2) for k in range(m)]
    assert sorted(advance) == list(range(m))
    lower = [2*v+w[i]-1 for i,v in enumerate(bot)]
    x,y,c,a = ([0]*m for _ in range(4))
    jx = [0]*m
    same = start = end = checks = 0
    for i in range(stop):
        key = top[i]
        assert key == lower[s[i]]
        target = advance[key]
        if w[i] == 2:
            x[key] += 1
            jx[target] += 1
            target = advance[target]
        else:
            y[key] += 1
        assert top[i+1] == target^1
        for j in range(s[i],s[i+1]):
            k = lower[j]
            b = int(w[j] == w[j+1])
            same += (3*(a[k]+b)-c[k]-1)**2 - (3*a[k]-c[k])**2
            a[k] += b
            c[k] += 1
            if j+1 < s[i+1]:
                assert b == 1
                # Finishing the run only changes the next coordinate by -1.
                k1 = lower[j+1]
                end = same+1-2*(3*a[k1]-c[k1])
                assert end >= 0 and (same+end-1)**2 <= 4*same*end
                start += 1
        if w[i] == 2:
            assert end == same
        t = i+1
        if t > 50 and t%47 and t != stop:
            continue
        assert a == x and c == [r+z+p for r,z,p in zip(x,y,jx)]
        delta = x[top[0]]+y[top[0]]-x[top[t]]-y[top[t]]-int(top[0]!=top[t])
        assert -t <= delta <= t
        assert delta == sum(z*(r-p) for r,z,p in zip(x,y,jx))
        d = sum((r-z)**2 for r,z in zip(x,y))
        v = sum((r-p)**2 for r,p in zip(x,jx))
        g = sum((3*r-u)**2 for r,u in zip(a,c))
        if h == 1 and t == 6:
            assert (d,delta,v) == (2,2,10)
        if h == 1 and t == 13:
            assert delta == -1
        assert same == g == d+2*v-2*delta
        assert d <= g+2*delta and g <= 9*d+6*delta
        T = s[t]
        # Scale by 2m and 9m^2 respectively, retaining exact integers.
        P = 2*m*sum(r*r+z*z for r,z in zip(x,y))-t*t
        Q = m*sum(u*u for u in c)-T*T
        full = sum(2*(3*m*r-T)**2+(3*m*z-T)**2 for r,z in zip(x,y))
        assert full == 3*m*(Q+m*(2*d+v+2*delta))
        assert d*m <= P and g*m <= 5*P
        assert 3*P <= 2*Q+12*m*(d+delta)
        assert 3*P <= 2*Q+4*m*g+12*m*delta
        checks += 1
    return checks,start


SCORES = "N,height,t,T,edge_correction,P,D,V,G"


def drivers():
    first = integers(DATA/"plain_clocks.csv",HEAD)
    second = integers(DATA/"dyadic.csv",HEADER)
    for a,b in zip(first,second,strict=True):
        n,h,one,two,yy,xx,xy = a[:7]
        N,H,t,T,w,u,e,raw,wei,q,v = b[:11]
        assert (n,h,one+two,one+2*two) == (N,H,t,T)
        assert raw == xx+yy+2*xy and wei == 4*xx+yy+4*xy
        delta = u-e-int(w!=(1<<h)-1)
        d = xx+yy-2*xy
        p = xx+yy-t*t//(2<<h)
        g = d+2*v-2*delta
        assert g >= 0 and v == 3*(2*xx+yy)-q-2*d-2*delta
        assert d-2*delta <= g <= 9*d+6*delta and g <= 10*p
        assert 0 <= d <= 2*p and d*(1<<h) >= (one-two)**2
        assert g*(1<<h) >= (3*two-T)**2
        yield n,h,t,T,delta,p,d,v,g


def dyadic(write,extended):
    rows = list(drivers())
    compare(DATA/"skew_balance.csv",SCORES,rows,write)
    for n,group in groupby(rows,key=lambda r:r[0]):
        scores = {}
        for _,h,t,T,delta,p,d,v,g in group:
            assert h not in scores
            scores[h] = d,p,g
            if n <= (12 if extended else 9):
                w,s = literal(t+1,h)
                driver,c,repeats = Counter(), Counter(), Counter()
                for i,label in enumerate(labels(s,t,h)):
                    driver[label,w[i]] += 1
                for i,label in enumerate(labels(s,T,h-1)):
                    k = label,w[i]
                    c[k] += 1
                    repeats[k] += int(w[i]==w[i+1])
                assert p == sum(x*x for x in driver.values())-t*t//(2<<h)
                assert d == sum((driver[k,1]-driver[k,2])**2 for k in range(1<<h))
                assert g == sum((3*repeats[k]-z)**2 for k,z in c.items())
        assert sorted(scores) == list(range(1,n-3))
        for j in range(1,n-4):
            assert all(2*b >= a for a,b in zip(scores[j],scores[j+1]))
        if n >= 30:
            k = max(scores,key=lambda j:scores[j][0])
            print(n,"deepest",n-4,*scores[n-4],"peak",k,scores[k][0],
                  f"{scores[k][0]/t:.9f}")
        if n == 35:
            assert scores[31] == (34360831976,34359004350,103080740838)
            assert k == 16 and scores[16][0] == 35026617706
    return len(rows)


def raw():
    count = 0
    for n,group in groupby(integers_raw(),key=lambda r:r[0]):
        (j,T,u0,q0),(k,sites,u1,q1),(l,sites2,u2,q2) = group
        assert n == j == k == l and T == sites == sites2 and u0+u1 == u2 == T
        g = 6*q0+3*q1-2*q2
        assert g >= 0 and g%3 == q2%3 and g*T >= (3*u0-T)**2
        if n >= 24:
            print(n,"raw weighted contrast",g,f"{g/T:.9f}")
        count += 1
    return count


def integers_raw():
    import csv
    with (DATA/"stopping_counts.csv").open() as f:
        for i,r in enumerate(csv.DictReader(f)):
            assert int(r["kind"]) == i%3
            yield tuple(int(r[c]) for c in ("depth","sites","starts","pairs"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    exact = partial = 0
    for h in range(13 if args.extended else 8):
        a,b = check(h,4096 if args.extended else 512)
        exact += a
        partial += b
    print("Exact cut tests",exact,"and partial cut tests",partial)
    print("Dyadic records checked",dyadic(args.write,args.extended))
    print("Raw stopping depths checked",raw())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
