#!/usr/bin/env python3
"""Recover the exact interval thresholds and expand every lower witness."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess

from verify_complexity import compare
from verify_coverage import identify, realize
from verify_observations import word_and_integral
from verify_padded import lift, rows
from verify_walk_eight import actual, lengths

DATA = Path(__file__).resolve().parent / "data"
STEPS = {4: 5, 5: 8, 6: 12, 7: 14, 8: 16, 9: 18, 10: 20}
HEADER = ("first,last,gap,at_last,k,target,offset,word,span_sha256,"
          "height,phase,seed,left,shortest")


def digit_word(v):
    return "".join(map(str, v))


def expand(a, p, f, h):
    for j in range(h):
        a, p = lift(a, p, 1+((f >> j) & 1))
    return a, p


def singles(k):
    return [expand(bytes([1+(f & 1)]), 0, f >> 1, k-1)
            for f in range(1 << k)]


def direct():
    # All length-88 windows are factors of the 512 blocks. Scan all
    # avoidances in those blocks, including both incomplete end gaps.
    words = [a for a, p in singles(9)]
    assert lengths(9)[0] == 88 and min(map(len, words)) >= 88
    for m in range(1, 7):
        language = {w[i:i+m] for w in words for i in range(len(w)-m+1)}
        worst = -1
        for v in sorted(language):
            for a in words:
                i = -1
                while True:
                    j = a.find(v, i+1)
                    end = len(a) if j == -1 else j+m-1
                    if end-i-1 > worst:
                        worst = end-i-1
                        missing = v
                        avoid = a[i+1:end]
                    if j == -1:
                        break
                    i = j
        assert worst+1 <= 88 and len(avoid) == worst and missing not in avoid
        yield m, m, worst+2-m, worst+1, 0, 0, 0, digit_word(missing), \
            sha256(digit_word(avoid).encode()).hexdigest(), 0, 0, 0, 0, 0


def small_cases(k):
    n = STEPS[k]
    for f in range(1 << (k+n-4)):
        for t in sorted(set(range(1 << k))-actual(k, n, f, True)):
            yield k, n, f, t


def check_cases(data, cap, extended):
    # Check the order used by the block traversal as well as pair counts.
    counts = Counter()
    previous = None
    small = []
    actions = set()
    for k, n, f, t in rows(data/"key_omissions.csv.gz"):
        if k > cap:
            break
        assert n == STEPS[k] and f < 1 << (k+n-4) and 0 <= t < 1 << k
        group = t % (1 << (k-3)) // 8 * 8
        if k <= 5:
            small.append((k, n, f, t))
        else:
            key = (k, group, f"{f:0{k+n-4}b}"[::-1], t)
            assert previous is None or key > previous
            previous = key
            counts[k, n, group] += 8
            actions.add((k,t))
            if extended and (counts[k,n,group] == 8 or k == 6):
                assert t not in actual(k, n, f, True)
    assert small == [r for k in (4, 5) for r in small_cases(k)]
    expected = {(k,n,g):pairs for g,b,k,n,z,bad,pairs,*_ in rows(data/"walk_padded.csv")
                if k <= cap and n == STEPS[k] and pairs}
    assert counts == expected
    return {(k, t % (1 << (k-3)) + (s << (k-3)))
            for k, t in actions for s in range(8)} | {
        (k, t % (1 << (k-3)) + (s << (k-3)))
        for k, n, f, t in small for s in range(8)}


def threshold(m, blocks, gaps, bound):
    # Each entry is the best upper bound from any one containing key
    # and, only for a unique realization, its key and offset.
    best = {}
    for t, (a, _) in enumerate(blocks):
        d = gaps[t][4] if t in gaps else 0
        for s in range(len(a)-m+1):
            w = a[s:s+m]
            if w in best:
                best[w] = min(d,best[w][0]), None, None
            else:
                best[w] = d, t, s
    lower = max((d, -t, -s) for d,t,s in best.values() if t is not None)
    upper = max(bound-m, max(d for d,t,s in best.values()))
    assert lower[0] == upper, (m, lower, upper)
    return lower[0], -lower[1], -lower[2], len(best)


def example(row, blocks, s, m):
    k,n,f,t,g,l,r,before,after,x,y = row
    assert x+y == g and 0 <= l < 128 and 0 <= r < 128
    context = bytes(1+((a >> j) & 1) for a in (l,r) for j in range(6,-1,-1))
    identify(context)
    # Follow just the center, entirely by integrating digits. Check
    # both offsets, including the central mark's ordinary images.
    a,p = expand(context, 7, f, n)
    assert 0 <= p-before < p < p+after < len(a)
    cuts = [p-before, p+after]
    keys = [a[q]-1 for q in cuts]
    for j in range(k-1):
        c = 1+((f >> (n+j)) & 1)
        for i,q in enumerate(cuts):
            keys[i] |= ((c-1) ^ ((q-p)&1)) << (j+1)
        cuts = [1+q+a.count(2,0,q) for q in cuts]
        a,p = lift(a,p,c)
    assert keys == [t,t] and cuts == [p-x,p+y]
    b,offset = blocks[t]
    word = b[s:s+m]
    start = cuts[0]-offset+s
    sample = a[start:start+g+m]
    assert len(word) == m and len(sample) == g+m and sample.startswith(word)
    assert sample.find(word,1) == g
    h,phase,seed,left = identify(sample)
    short,_ = realize(h,phase,seed,False,False)
    # If the span is longer than the published appearance range, its
    # shortest realization still occurs. Rule out the initial cuts.
    if len(sample) > 1001871:
        assert h >= 5 and len(short) <= 1001871
        _, sums = word_and_integral(128)
        for first in range(3):
            pos = first
            for i in range(1,6):
                if ((phase >> i) & 1) != 1-pos%2:
                    break
                pos = sums[pos]
            else:
                raise AssertionError("an initial cut may intervene")
    return digit_word(word),sha256(digit_word(sample).encode()).hexdigest(),h,phase,seed,left,len(short)


def ranges(data, cap, extended):
    targets = check_cases(data, cap, extended)
    by = defaultdict(dict)
    for row in rows(data/"key_gaps.csv"):
        k, n, f, t, g, l, r, i, j, x, y = row
        if k > cap:
            continue
        assert n == STEPS[k] and 0 <= f < 1 << (n+k-1) and 0 < i <= x and 0 < j <= y
        assert x+y == g and t not in by[k] and 0 <= l < 128 and 0 <= r < 128
        by[k][t] = row
    assert targets == {(k,t) for k,v in by.items() for t in v}
    maximum = {r[0]:r[3] for r in rows(DATA/"single_levels.csv")}
    yield from direct()
    saved = []
    if not extended:
        with (data/"recurrence.csv").open() as stream:
            saved = list(csv.DictReader(stream))
    for k in range(4, cap+1):
        a = lengths(k-1)[0]+1
        b,total = lengths(k)
        blocks = singles(k)
        bound = maximum[k+STEPS[k]-1]
        bands = []
        if extended:
            for m in range(a,b+1):
                g,t,s,count = threshold(m,blocks,by[k],bound)
                if m == b:
                    assert count == total
                if bands and bands[-1][2] == g:
                    bands[-1][1] = m
                else:
                    bands.append([m,m,g,t,s])
        else:
            # Monotonicity of the maximal gap suffices between the two
            # endpoints. Recheck each endpoint from its literal factors.
            for r in saved:
                if int(r["k"]) != k:
                    continue
                m,end = int(r["first"]), int(r["last"])
                assert a <= m <= end <= b
                g,t,s,_ = threshold(m,blocks,by[k],bound)
                if end > m:
                    assert threshold(end,blocks,by[k],bound)[0] == g
                bands.append([m,end,g,t,s])
        assert bands[0][0] == a and bands[-1][1] == b
        assert all(u[1]+1 == v[0] and u[2] < v[2] for u,v in zip(bands,bands[1:]))
        for first,last,g,t,s in bands:
            assert t not in actual(k,STEPS[k],by[k][t][2],True)
            witness = example(by[k][t],blocks,s,first)
            yield first,last,g,g+last-1,k,t,s,*witness
        print("Checked lengths",a,"to",b,"and",total,"words at the last length.",flush=True)


def native(data,folder):
    with TemporaryDirectory() as d:
        path = Path(d)/"keys.csv"
        args = [str(folder.resolve()/"walk_blocks"),"6","padded","0","8","12",str(path)]
        summary = subprocess.check_output(args,text=True)
        assert [tuple(map(int,s.split(","))) for s in summary.splitlines()[1:]] == [
            r for r in rows(data/"walk_padded.csv") if r[2] == 6]
        assert list(rows(path)) == [r for r in rows(data/"key_omissions.csv.gz") if r[0] == 6]
        args = [str(folder.resolve()/"key_gaps"),"6","12",str(path)]
        result = subprocess.check_output(args,text=True)
        assert [tuple(map(int,s.split(","))) for s in result.splitlines()[1:]] == [
            r for r in rows(data/"key_gaps.csv") if r[0] == 6]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--bin",type=Path)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    p.add_argument("--through",type=int,choices=range(6,11),default=10)
    args = p.parse_args()
    assert __debug__
    if args.bin:
        native(args.data,args.bin)
    records = list(ranges(args.data,args.through,args.extended or args.write))
    name = args.data/"recurrence.csv"
    if args.write or args.through == 10:
        compare(name,HEADER,records,args.write)
    else:
        assert name.read_text().splitlines()[1:1+len(records)] == [
            ",".join(map(str,r)) for r in records]
    print("Checked",len(records),"intervals through length",records[-1][1])


if __name__ == "__main__":
    main()
