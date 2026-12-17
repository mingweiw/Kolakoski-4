#!/usr/bin/env python3
"""Test the split into independent lengths and verify the actual cut table."""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from verify_band_counts import pieces, sign
from verify_single_count import generate, terminal

DATA = Path(__file__).resolve().parent/"data"
HEADER = ("N,h,sites,tiles,minimum,maximum,sum_squares,under_half,over_two,"
          "over_three,over_four,missing,min_count,max_count")
Q = F(3,2)


def rows(path):
    with path.open() as f:
        for r in csv.DictReader(f):
            yield {k:int(x) for k,x in r.items()}


def split(last, ordinary):
    # Transport colors and decompose actual words without using trit independence.
    widths = []
    masses = []
    atoms = small = splits = omitted = 0
    for n in range(last+1):
        words = {key:pieces(key,0,ordinary)[0][1]
                 for key in product((1,2), repeat=n+1)}
        lengths = Counter(map(len, words.values()))
        weights = {s:c*s for s,c in lengths.items()}
        assert sum(weights.values()) == 2*3**n
        count = 0
        for s in sorted(weights):
            count += weights[s]
            assert F(count,2*3**n) <= F(s)/Q**n
            small += 1
        widths.append(words)
        masses.append(weights)

        for h in range(1,n+1):
            joint = Counter()
            for key,w in words.items():
                row = pieces(key,n-h,ordinary)
                assert b"".join(v for _,v in row) == w
                for child,v in row:
                    assert widths[h][child] == v
                    joint[len(row),child] += len(v)
                    # (8) and both normalizations. All offsets share the ratio.
                    assert F(len(v)*len(row),len(w)) == (
                        F(len(v))/Q**h * (F(len(row))/Q**(n-h)) / (F(len(w))/Q**n))
            assert len(joint) == len(masses[n-h])*len(widths[h])
            for (s,k),num in joint.items():
                assert 2*num == masses[n-h][s]*len(widths[h][k])
                atoms += 1

        # Try every subdivision and every h within each part. For a physical
        # length L, try the largest l with 2*(5/3)^r K l <= L at K=2.
        for key,w in words.items():
            for r in range(1,n):
                j = n-r
                row = pieces(key,r,ordinary)
                assert len(row) <= 2**r
                assert len(row)*3**r <= 2*5**r
                cap = (len(w)*3**r)//(4*5**r)
                if cap:
                    lost = sum(min(cap,len(u)) for _,u in row)
                    assert 2*lost <= len(w)
                    omitted += 1
                for h in range(1,j+1):
                    original = pieces(key,n-h,ordinary)
                    used = 0
                    for child,u in row:
                        group = pieces(child,j-h,ordinary)
                        assert original[used:used+len(group)] == group
                        used += len(group)
                        for _,v in group:
                            assert abs(sign(v)) <= len(v)
                            # A_{H,h} >= q^{-r} A_{j,h}, with exact lengths.
                            assert len(original) >= len(group)
                            splits += 1
                    assert used == len(original)
    print("ordinary" if ordinary else "shifted",
          "joint atoms, lower tails, nested checks, cap checks", atoms, small, splits, omitted)


def mixtures(last, ordinary):
    # Count the whole vector of upper lengths jointly with each possible
    # lower type. Build the partition without assuming independent trits.
    total = cases = 0
    for n in range(1,last+1):
        keys = list(product((1,2), repeat=n+1))
        levels = {k:[pieces(k,n-t,ordinary) for t in range(n+1)] for k in keys}
        mass = 2*3**n
        for h in range(1,n+1):
            joint = Counter()
            upper = Counter()
            lower = Counter()
            for row in levels.values():
                # For each h-piece, count the h-pieces in its successive
                # ancestors. All sites in an h-piece have the same vector.
                items = row[h]
                counts = [[] for _ in items]
                for step in row[h:]:
                    start = 0
                    for _,piece in step:
                        end = start
                        length = 0
                        while length < len(piece):
                            length += len(items[end][1])
                            end += 1
                        assert length == len(piece)
                        for a in range(start,end):
                            counts[a].append(end-start)
                        start = end
                    assert start == len(items)
                for (key,w),seq in zip(items,counts,strict=True):
                    v = tuple(seq)
                    joint[v,key] += len(w)
                    upper[v] += len(w)
                    lower[key] += len(w)
            assert sum(upper.values()) == mass == sum(lower.values())
            assert len(joint) == len(upper)*len(lower)
            for (v,k),count in joint.items():
                assert count*mass == upper[v]*lower[k]
                total += 1
            # In (14) use weights proportional to t-h+1. Include j<n
            # through the possible upper indices ending beyond the slot.
            for r in range(3):
                den = sum(range(1,n-h+2+r))
                mean = 0
                for seq,count in upper.items():
                    inv = [Q**i/s for i,s in enumerate(seq)]
                    vals = inv + [inv[-1]]*r
                    v = 1+inv[-1]+sum((i+1)*x for i,x in enumerate(vals))/den
                    mean += count*v
                    cases += 1
                assert mean == 3*mass
    print("ordinary" if ordinary else "shifted",
          "joint upper vectors and types, mixture checks", total, cases)


def direct(n, height_rows):
    bound = 2*3**n
    _,s = generate(bound+1)
    # Reconstruct all cuts literally by repeated summation and truncation.
    cuts = [list(range(bound+1))]
    for _ in range(n):
        old = cuts[-1]
        end = bisect_right(old, bisect_right(s,bound)-1)
        cuts.append([s[i] for i in old[:end]])
    mass = cuts[-1][-1]
    assert 0 <= bound-mass < 2**n
    tested = 0
    for h,r in height_rows.items():
        a = cuts[h]
        total = bisect_right(a,mass)-1
        assert a[total] == mass
        lengths = Counter(a[i+1]-a[i] for i in range(total))
        assert sum(s*c for s,c in lengths.items()) == mass
        assert (r['sites'],r['tiles']) == (mass,total)
        stats = (min(lengths),max(lengths),sum(c*i*i for i,c in lengths.items()),
                 sum(c*i for i,c in lengths.items() if 2*i*total < mass),
                 *(sum(c*i for i,c in lengths.items() if i*total > j*mass)
                   for j in (2,3,4)))
        assert tuple(r[k] for k in HEADER.split(',')[4:11]) == stats
        # Average of the within-parent multiplier R_h is exactly one.
        inv = [bisect_right(a,b)-1 for b in cuts[-1]]
        assert all(a[i] == b for i,b in zip(inv,cuts[-1]))
        assert sum(j-i for i,j in zip(inv,inv[1:])) == total
        tested += total
    return tested


def endpoints(last):
    tests = 0
    w,s = generate(2*3**last+2**(last+4))
    for h in range(1,last+1):
        bound = 2*3**h
        i = 1
        while True:
            a,b,e = i,i+1,i+1
            for _ in range(h):
                a,b,e = s[a]-1,s[b]-1,s[e-1]+2
            if a >= bound:
                break
            assert a < b <= e <= len(w)
            for x in range(a,min(b,bound)):
                assert terminal(w[x:e]) == (h,1)
                assert terminal(w[x:e-1]) != (h,1)
                tests += 1
            i += 1
    print("literal shifted endpoints", tests)


def table(path, limit):
    reference = {(r['N'],r['h']):r for r in rows(DATA/'paired.csv')}
    top = {r['N']:r for r in rows(DATA/'lengths.csv')}
    prev = {(r['N'],r['h']):r for r in rows(DATA/'moments10.csv')}
    with path.open() as f:
        assert f.readline().strip() == HEADER
    groups = {}
    for r in rows(path):
        n,h,m,t = (r[k] for k in ('N','h','sites','tiles'))
        assert n >= 2 and 1 <= h <= n and h not in groups.get(n,{})
        a = reference[n,h]
        assert all(r[k] == a[k] for k in set(r)&set(a))
        assert 0 <= 2*3**n-m < 2**n
        assert 0 < r['minimum'] <= r['maximum'] <= 2**h
        assert r['maximum']*3**h <= 2*5**h
        assert 0 <= r['over_four'] <= r['over_three'] <= r['over_two'] <= m-r['under_half']
        assert r['under_half'] >= 0 and m*m <= r['sum_squares']*t <= m*t*r['maximum']
        if (n,h) in prev:
            assert r['sum_squares'] == prev[n,h]['sum_squares']
        if n == h:
            u = top[n]
            assert (m,t,r['sum_squares'],r['under_half'],r['over_two']) == (
                u['sites'],u['tiles'],u['sum_squares'],u['mass_under_half'],u['mass_over_twice'])
        groups.setdefault(n,{})[h] = r
    assert list(groups) == list(range(2,max(groups)+1))
    actual = 0
    for n,group in groups.items():
        assert list(group) == list(range(n,0,-1))
        if n <= limit:
            actual += direct(n,group)
        if n in (10,16,20,24,25,26,27,28):
            m = group[n]['sites']
            moments = [F(r['tiles']*r['sum_squares'],m*m) for r in group.values()]
            tails = [F(sum(r[k] for r in group.values()),n*m) for k in ('over_two','over_three','over_four')]
            print(f"N={n} mean {float(sum(moments)/n):.10f} max {float(max(moments)):.10f}",
                  "tail means",*(f"{float(t):.11g}" for t in tails))
    print(sum(map(len,groups.values())), "rows,",actual,"direct tile lengths")


def simultaneous(last, ordinary):
    # Check the maximal inequality at all its jumps. Only complete tiles
    # are counted. Sampling from this shorter interval gives a stronger test.
    checks = heights = 0
    for n in range(1,last+1):
        bound = 2*3**n
        _,s = generate(bound+1)
        start = 0 if ordinary else 1
        cuts = [list(range(start,bound+1))]
        for _ in range(n):
            cuts.append([s[x]-start for x in cuts[-1] if s[x]-start <= bound])
        end = cuts[-1][-1]
        mass = end-start
        for h in range(1,n+1):
            a = cuts[h]
            total = bisect_right(a,end)-1
            assert a[total] == end
            maxima = [F()] * total
            for t in range(h,n+1):
                inv = [bisect_right(a,b)-1 for b in cuts[t] if b <= end]
                assert inv[0] == 0 and inv[-1] == total
                moment = 0
                for i,j in zip(inv,inv[1:]):
                    length = a[j]-a[i]
                    ratio = F(mass*(j-i),length*total)
                    moment += ratio*length
                    for p in range(i,j):
                        L = a[p+1]-a[p]
                        assert (F(length)/Q**t * F(L*total,mass)*ratio ==
                                F(L)/Q**h * F(j-i)/Q**(t-h))
                        maxima[p] = max(maxima[p],ratio)
                assert moment == mass
                heights += 1
            freq = Counter()
            for i,v in enumerate(maxima):
                freq[v] += a[i+1]-a[i]
            count = 0
            for v,c in sorted(freq.items(),reverse=True):
                count += c
                assert count*v <= mass
                checks += 1
            assert count == mass
    print("ordinary" if ordinary else "shifted",
          "parent averages, simultaneous thresholds", heights, checks)


def extra_mean():
    data = list(rows(DATA/'moments31.csv'))
    assert [r['h'] for r in data] == list(range(1,32))
    assert all(r['N'] == 31 and r['sites'] == 1235346792498210 for r in data)
    mean = sum(F(r['tiles']*r['sum_squares'],r['sites']**2) for r in data)/31
    assert round(mean*10**8) == 127470556
    print("N=31 separate mean", f"{float(mean):.10f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    parser.add_argument("--data",type=Path,default=DATA/'relative_lengths.csv')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Assertion checks must be enabled")
    table(args.data,12 if args.extended else 8)
    extra_mean()
    endpoints(7 if args.extended else 5)
    for ordinary in (False,True):
        split(9 if args.extended else 6,ordinary)
        mixtures(9 if args.extended else 6,ordinary)
        simultaneous(7 if args.extended else 5,ordinary)


if __name__ == "__main__":
    main()
