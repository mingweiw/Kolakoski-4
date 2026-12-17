#!/usr/bin/env python3
"""Eliminate finite approximations to the initial infinite key by order."""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from fractions import Fraction as F
from pathlib import Path
import subprocess

DATA = Path(__file__).resolve().parent / "data"


def rows(name):
    with (DATA / (name+".csv")).open() as f:
        next(f)
        for line in f:
            yield tuple(map(int, line.split(",")))


def save(name, header, out, write):
    path = DATA / (name+".csv")
    src = header+"\n"+"".join(",".join(map(str, row))+"\n" for row in out)
    if write:
        path.write_text(src)
    else:
        assert path.read_text() == src


def recover(h, hits, cap, B, counts, chains, requests):
    assert all(p % 2 == 0 and 0 < p < cap and z > p and a >= 1 for p, z, a in hits)
    assert all(p < q and z < w for (p, z, _), (q, w, _) in zip(hits, hits[1:]))
    coords = {p:(z,a) for p,z,a in hits}
    # Images S(p) in the list are exactly the occurrences beginning in 22.
    src = [p for p,z,a in hits if not z%2]
    dst = [p for p,z,a in hits if a >= 2]
    assert len(dst) <= len(src)
    jump = dict(zip(src,dst))
    assert all(p < q and coords[p][1] < coords[q][1] for p,q in jump.items())
    unresolved = []
    conditions = {}
    for p,z,a in hits:
        u, t = p, h
        while not coords[u][0] % 2:
            t += 1
            if u not in jump:
                unresolved.append(p)
                break
            u = jump[u]
        known = int(coords[u][0] % 2 != 0)
        assert known or u in src
        conditions[p] = (t, known)
        chains.append((h,p,z,a,jump.get(p,0),u,t,known,bisect_right(B,p)))
        if h == 31:
            requests.append((p, z, a, jump.get(p), cap))
    for n,x in enumerate(B):
        if x > cap:
            break
        active = [conditions[p] for p in coords if p < x]
        assert len(active) == bisect_left(list(coords), x)
        for t in range(h, 2*h+1):
            # Lower and upper limits with information from this list alone.
            lower = 1 + sum(i >= t for i,done in active)
            upper = lower + sum(i < t and not done for i,done in active)
            if t == h or lower != old_lo or upper != old_hi:
                counts.append((h,n,x,t,lower,upper))
            old_lo,old_hi = lower,upper
            if lower == 1:
                break
    return unresolved


def index_checks(binary, requests, B):
    tasks = []
    for p,z,a,q,cap in requests:
        tasks.extend((f"cut {p}",f"sum {p}",f"digits {p} {a+1}"))
    tasks.append("digits 0 100")
    for x in B[:-1]:
        tasks.append(f"sum {x}")
    result = subprocess.check_output(
        [binary.resolve(),"--depth","20","--data",DATA/"word_index.bin","batch"],
        input="\n".join(tasks)+"\n",text=True).splitlines()
    start = result[3*len(requests)]
    it = iter(result)
    for p,z,a,q,cap in requests:
        assert int(next(it)) == z
        s = int(next(it))
        w = next(it)
        assert w[:a] == start[:a] and w[a] != start[a]
        if not z%2:
            assert (s == q) if q else (s >= cap)
    assert next(it) == start
    assert list(map(int,it)) == B[1:]
    print(f"Index verified {len(requests)} cuts, driver sums, agreements and {len(B)-1} iterates.")


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--bin",type=Path,help="independent queries using word_index")
    p.add_argument("--write",action="store_true")
    opt = p.parse_args()
    S = {x:y for x,y,*_ in rows("scale_orbits")}
    B = [1]
    while B[-1] in S:
        B.append(S[B[-1]])
        assert B[-2] < B[-1] <= 2*B[-2]
    assert len(B) >= 63
    inputs = defaultdict(list)
    cap = {}
    for h,i,z,w,a in rows("repeat_hits"):
        assert h not in cap
        if w:
            assert w == B[h]
            inputs[h].append((i,z,a))
        else:
            cap[h] = i
    counts,chains,requests = [],[],[]
    assert list(inputs) == list(range(13,32)) == list(cap)
    for h,hits in inputs.items():
        survivors = recover(h,hits,cap[h],B,counts,chains,requests)
    # Intersections from different cutoffs must be compatible.
    common = {}
    for h,n,x,t,lo,hi in counts:
        a,b = common.get((n,t),(0,x))
        common[n,t] = max(a,lo),min(b,hi)
        assert max(a,lo) <= min(b,hi)
    assert len(inputs[31]) == 39 and len(survivors) == 12
    first = min(survivors)
    assert B[59] < first == 59646101846 < B[60] < B[61] < cap[31] < B[62]
    assert common[59,37] == (1,1)
    options = Counter(j for h,p,z,a,q,u,t,done,j in chains if h == 31 and not done and a == 1)
    assert options == {60:2,61:7,62:1}, options
    z = F(149998,100000)
    assert 1+59*(1-1/z) > 20
    print(f"{len(chains)} candidates, {len(counts)} count changes, {len(common)} distinct test points.")
    print(f"Height 31 eliminates {39-len(survivors)} of 39. Earliest unresolved {first}.")
    print("Potential first returns above height 1, within scan",sorted(options.items()))
    save("initial_chains","h,p,position,agreement,next_hit,last_hit,even_through_count,odd_found,first_depth",chains,opt.write)
    save("initial_counts","scan,n,Bn,h,lower,upper",counts,opt.write)
    if opt.bin:
        index_checks(opt.bin,requests,B)


if __name__ == "__main__":
    main()
