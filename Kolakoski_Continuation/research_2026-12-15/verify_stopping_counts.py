#!/usr/bin/env python3
"""Check the raw shortest-prefix census and optionally replay all end cuts."""
import argparse
import csv
from collections import Counter
from pathlib import Path
from subprocess import Popen, PIPE

from predict import Predictor
from verify_complexity import DATA
from verify_observations import word_and_integral


def direct(n):
    # Read the digits at every start, with no tile decomposition.
    D = 2*3**n
    w = bytes(word_and_integral(D+3*2**(n+1))[0])
    counts = [Counter(),Counter(),Counter()]
    for start in range(D):
        pred = Predictor()
        i = start
        while pred.height < n or pred.terminal != 1:
            pred.push(w[i])
            i += 1
        assert pred.height == n
        counts[2][w[start:i]] += 1
        while pred.height < n+1:
            pred.push(w[i])
            i += 1
        assert pred.height == n+1
        counts[1-pred.terminal][w[start:i]] += 1
    for c in counts:
        hist = Counter(c.values())
        hist[0] = D-len(c)
        yield [hist[j] for j in range(max(hist)+1)]


def first_keys(max_n):
    # Shift the first cut into the forced left context, carrying the
    # negative-index strip in order from the shifted to the ordinary cut.
    k = 1
    yield k
    strip = bytearray()
    for j in range(max_n):
        c = 1-(len(strip)%2)
        k |= c << (j+1)
        yield k
        if j+1 != max_n:
            v = bytearray([1-c])
            for a in strip:
                v.append(c)
                if a:
                    v.append(c)
                c = 1-c
            strip = v


def check_tail(p,n,t,key,c,tail):
    def ask(*query):
        print(*query,file=p.stdin,flush=True)
        data = p.stdout.readline()
        assert data.endswith("\n")
        return data.strip()

    w = ask("digits",t,2)
    assert len(w) == 2 and int(w[0]) == 1+(key&1) and int(w[1]!=w[0]) == c
    i = t
    for j in range(1,n+1):
        assert (key>>j)&1 == 1-i%2
        i = int(ask("sum",i))-1
    assert i+tail == 2*3**n
    i = t+1
    for j in range(n):
        i = int(ask("sum",i))-1
    assert i > 2*3**n


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def verify(path,direct_limit,last,binary,depth):
    # Nonergodic entropy margin for the relaxed half-depth threshold.
    for den in (24576,84000):
        assert 100000*(3*den-1) > 59999*(5*den-1)
        assert (2*den)**59999 * 3000**100000 > (den+1)**59999 * 4547**100000
    proc = None
    if binary:
        proc = Popen([binary,"--data",DATA/"word_index_long.bin",
                      "--depth",str(depth),"batch"],stdin=PIPE,stdout=PIPE,text=True)
    old = {int(r["N"]):r for r in read(DATA/"global.csv")}
    rows = read(path)
    assert len(rows) == 3*(1+last)
    for n,first in enumerate(first_keys(last)):
        D = 2*3**n
        hist = []
        pairs = count = mass = peak = 0
        saved = None
        for c,row in enumerate(rows[3*n:3*n+3]):
            nums = {k:int(v) for k,v in row.items() if k!="histogram"}
            h = list(map(int,row["histogram"].split()))
            hist.append(h)
            assert (nums["depth"],nums["sites"],nums["kind"]) == (n,D,c)
            cut = tuple(nums[k] for k in ("tail_index","tail_key","tail_class","tail"))
            if saved is None:
                saved = cut
            assert cut == saved
            t,k,b,u = cut
            assert nums["head_key"] == first
            assert 1 <= t <= D and 0 <= k < 2<<n and 0 <= u < 1<<n
            assert b in (0,1) and (not n or k//2%2 != t%2)
            assert sum(h) == D and min(h) >= 0 and h[-1] and nums["peak"] == len(h)-1
            assert nums["starts"] == sum(i*z for i,z in enumerate(h))
            assert nums["pairs"] == sum(i*i*z for i,z in enumerate(h))
            assert nums["distinct"] == D-h[0]
            if c == 2:
                assert nums["starts"] == D
                assert nums["distinct"] <= count <= 2*nums["distinct"]
                assert pairs <= nums["pairs"] <= 2*pairs
                assert peak <= nums["peak"] <= 2*peak
                short = nums
                continue
            mass += nums["starts"]
            count += nums["distinct"]
            pairs += nums["pairs"]
            peak = max(peak,nums["peak"])
        assert mass == D
        if n in old:
            U = old[n]
            for a,b in [("distinct","distinct"),("collision_numerator","pairs"),("max_n","peak")]:
                assert int(U[a]) <= 5*short[b] <= 25*int(U[a])
            for a,v in [("distinct",count),("collision_numerator",pairs),
                        ("max_n",peak)]:
                if a == "distinct":
                    assert int(U[a]) <= 4*v <= 4*7*int(U[a])
                else:
                    assert int(U[a]) <= 7*v <= 7*4*int(U[a])
        if n <= direct_limit:
            assert hist == list(direct(n))
        if proc:
            check_tail(proc,n,*saved)
    if proc:
        proc.stdin.close()
        proc.stdout.close()
        assert proc.wait() == 0
    print(f"Depths 0 to {last}, literal digits through {min(last,direct_limit)}, "
          f"last depth {D:,} starts, {count:,} different words, "
          f"mean {pairs/D:.10f}, maximum {peak}.")
    print(f"One digit and {last} choices, {short['distinct']:,} different words, "
          f"mean {short['pairs']/D:.10f}, maximum {short['peak']}.")
    if binary:
        print("All final partial tiles checked by ordinary prefix sums.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA/"stopping_counts.csv")
    p.add_argument("--through",type=int,default=28)
    p.add_argument("--binary",type=Path)
    p.add_argument("--depth",type=int,default=21)
    p.add_argument("--extended",action="store_true")
    a = p.parse_args()
    verify(a.data,9 if a.extended else 7,a.through,a.binary,a.depth)
