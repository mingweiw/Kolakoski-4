#!/usr/bin/env python3
"""Direct interval densities, covers, and the selection on a trit string."""
import argparse
from fractions import Fraction as F
from collections import Counter, defaultdict
from itertools import product
from verify_single_count import generate


def all_densities(n,occ,bound):
    hits=set(occ)
    best={}
    for l in range(n):
        inside=[]
        for r in range(l,min(n,l+bound)):
            if r in hits:
                inside.append(r)
            if inside:
                ratio=F(len(inside),r+1-l)
                for x in inside:
                    if x not in best or ratio<best[x][0]:
                        best[x]=(ratio,l,r)
    assert set(best)==hits
    return best


def gap_densities(n,occ,bound):
    # The hits of a witness form a consecutive part of this occurrence list.
    # Maximize its length without taking another hit on either side.
    best={}
    for i in range(len(occ)):
        for j in range(i,len(occ)):
            if occ[j]-occ[i]+1>bound:
                break
            low=0 if not i else occ[i-1]+1
            high=n if j+1==len(occ) else occ[j+1]
            d=F(j-i+1,min(high-low,bound))
            for x in occ[i:j+1]:
                best[x]=min(d,best.get(x,1))
    return best


def test_intervals(data,bound,tallies):
    n=len(data)
    for token in set(data):
        occ=[i for i,c in enumerate(data) if c==token]
        best=all_densities(n,occ,bound)
        direct={x:d for x,(d,l,r) in best.items()}
        assert gap_densities(n,occ,bound)==direct
        for d in set(direct.values()):
            passes=[x for x in occ if direct[x]<=d]
            assert len(passes)<=2*n*d
            # Check all regions by increasing number of accepted starts.
            for i,l in enumerate(passes):
                for j in range(i,len(passes)):
                    length=passes[j]-l+1
                    assert j-i+1<=2*(length+2*bound)*d
            # Build an inclusion-minimal cover and directly check its depth.
            intervals=list(set(best[x][1:] for x in passes))
            cap=Counter(x for l,r in intervals for x in range(l,r+1))
            for l,r in intervals:
                if all(cap[x]>=2 for x in passes if l<=x<=r):
                    cap.subtract(range(l,r+1))
                else:
                    assert sum(l<=x<=r for x in occ)<=d*(r-l+1)
            assert min(cap[x] for x in passes)>=1
            assert max(cap.values())<=2
            tallies["covers"]+=1
        tallies["starts"]+=len(occ)


def schedules(size,ks,m,tallies):
    # Each occupied point can choose its own k. Take the tightest possible
    # failure budget from later selected points within its range. Increasing
    # any of these budgets could only relax the claimed upper bound.
    d=m+1
    assert min(ks)>=2*m
    maxk=max(ks)
    for tasks in product((0,*ks),repeat=size):
        used=sum(x>0 for x in tasks)
        if not used:
            continue
        spent=[0]*size
        for i,k in enumerate(tasks):
            if k:
                spent[i]=sum(v>0 for v in tasks[i:i+k-m+1:d])
        peak=max(F(z,k) for k,z in zip(tasks,spent) if k)
        covered=[]
        for first in range(d):
            i=first
            starts=[]
            while i<size:
                if not tasks[i]:
                    i+=d
                    continue
                k=tasks[i]
                starts.append(k)
                new=[j for j in range(i,min(size,i+k-m+1),d) if tasks[j]]
                assert len(new)==spent[i]
                covered.extend(new)
                i+=((k-m)//d+1)*d
            assert sum(starts[:-1])<=2*(size-1)
        assert sorted(covered)==[i for i,k in enumerate(tasks) if k]
        assert used<=peak*d*(2*(size-1)+maxk)
        tallies["schedules"]+=1


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    args=p.parse_args()
    assert __debug__
    totals=Counter()
    for n in (17,31,57) if args.extended else (16,21):
        w,_=generate(n+25)
        for width in (1,2,3,5,7,11,17):
            labels=[w[x:x+width] for x in range(n)]
            for bound in (1,3,5,9,n):
                test_intervals(labels,bound,totals)
    for v in product((1,2),repeat=7 if args.extended else 5):
        for bound in range(1,len(v)+1):
            test_intervals(v,bound,totals)
    for m in range(3):
        schedules(8 if args.extended else 6,(2*m+1,2*m+3,2*m+5),m,totals)
    print("All minimized counts and greedy selections checked",dict(totals))


if __name__=="__main__":
    main()
