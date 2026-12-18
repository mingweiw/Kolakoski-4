#!/usr/bin/env python3
"""Check simultaneous half-depth observations against three other enumerations."""
import argparse
from bisect import bisect_right
from collections import Counter
from fractions import Fraction
from pathlib import Path

from predict import Predictor
from verify_stopping_counts import DATA, read, word_and_integral


def actual(n):
    D = 2*3**n
    k = n//2
    block = 2*3**k
    w,s = word_and_integral(D+3*2**(n+1))
    w = bytes(w)
    records = [[],[],[]]
    for i in range(D):
        a = i
        t = w[i]
        for j in range(n):
            r = bisect_right(s,a)-1
            assert s[r] <= a < s[r+1]
            t = 3*t+(0 if w[r]==1 else a-s[r]+1)
            if j+1 == k:
                short = t
            a = r
        records[0].append((t,short))

        pred = Predictor()
        def consume(i0,h):
            r = i0
            while pred.height < h or pred.terminal != 1:
                pred.push(w[r])
                r += 1
            assert pred.height == h
            q = r
            while pred.height == h:
                pred.push(w[r])
                r += 1
            return q,r
        x,y = consume(i,k)
        a,b = consume(y,n)
        records[1].append((w[i:a],w[i:x]))
        records[2].append((w[i:b],w[i:y]))
    for name,rec in zip("UCV",records):
        g = Counter(a for a,b in rec)
        out = Counter()
        for i in range(0,D,block):
            subset = rec[i:i+block]
            local = Counter(b for a,b in subset)
            out.update((g[a],local[b]) for a,b in subset)
        yield name,out


def marginal(r,first=0):
    return Counter({i:i*x for i,x in enumerate(map(int,r.split()),first) if i*x})


def verify(path,raw,last,direct,show):
    joint = {}
    for r in read(path):
        n,k = int(r["N"]),int(r["k"])
        rule = r["rule"]
        g,h,z = (int(r[x]) for x in ("global","local","sites"))
        assert 2 <= n <= last and k == n//2 and rule in ("U","C","V")
        assert min(g,h,z) > 0
        table = joint.setdefault((n,rule),Counter())
        assert not table[g,h]
        table[g,h] = z
    assert len(joint) == 3*(last-1)

    saved = {(int(r["depth"]),int(r["kind"])):marginal(r["histogram"]) for r in read(raw)}
    benchmark = {int(r["N"]):marginal(r["histogram"]) for r in read(DATA/"global.csv")}
    local = {int(r["N"]):list(map(int,r["site_histogram"].split())) for r in read(DATA/"aligned.csv")}
    for n in range(2,last+1):
        k = n//2
        small = int(Fraction(9,8)**k)
        large = int(Fraction(4547,4000)**k)
        if n <= direct:
            for label,table in actual(n):
                assert joint[n,label] == table, (n,label,joint[n,label]-table,table-joint[n,label])
        for kind,check in (("U",benchmark[n]),("C",saved[n,2]),("V",saved[n,0]+saved[n,1])):
            table = joint[n,kind]
            gg,hh = Counter(),Counter()
            for (g,h),z in table.items():
                gg[g] += z
                hh[h] += z
            assert sum(gg.values()) == 2*3**n
            assert gg == check, (n,kind,gg-check,check-gg)
            assert all(hh[i]%i == 0 for i in hh)
            if kind == "U":
                assert [hh[i] for i in range(1,max(hh)+1)] == local[n]
            if show or n == last:
                good = sum(z for (g,h),z in table.items() if h<=large)
                single = sum(z for (g,h),z in table.items() if g==1 and h<=large)
                alone = table[1,1]
                old = sum(z for (g,h),z in table.items() if g==1 and h<=small)
                distinct = sum(hh[i]//i for i in hh)
                print(f"{n} {k} {kind} {sum(gg.values())} {small} {large} "
                      f"{good} {single} {alone} {old} {max(gg)} {max(hh)} {distinct}")
    print(f"Through depth {last}, all global marginals and the ordinary aligned "
          f"marginal agree. Direct digits through {min(last,direct)}.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA/"joint_stops.csv")
    p.add_argument("--raw",type=Path,default=DATA/"stopping_counts.csv")
    p.add_argument("--through",type=int,default=27)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--show",action="store_true")
    a = p.parse_args()
    print("N k rule sites old new local_pass joint_single joint_unique "
          "old_joint_single max_global max_local distinct_local")
    verify(a.data,a.raw,a.through,9 if a.extended else 7,a.show)
