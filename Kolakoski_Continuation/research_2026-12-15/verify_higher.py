#!/usr/bin/env python3
"""Extend the first-repeat functions beyond D_33 by scanning only high phases."""
import argparse
from collections import defaultdict
from contextlib import contextmanager
from itertools import groupby
from pathlib import Path
from subprocess import PIPE, Popen, run

from first_repeat import Repetitions, COLUMNS
from verify_collisions import Witness, envelope, maxima, PAIRS
from verify_complexity import DATA, compare, rows
from verify_coverage import integers
from verify_front import FRONT

START = 47
LIMIT = 2*3**33
CAPS = "h,count,q,last,excluded_after"
WIDTHS = "h,t,p,left,gap,reach,bx,by,bar_left,bar_gap,bar_reach"
RESULT = "kind,"+COLUMNS
HEADER = "limit,first_h,last_h"


def widths(binary, depth, requests):
    seq = sorted(set(requests))
    result = run([binary,str(depth)],check=True,capture_output=True,text=True,
                 input="".join(f"{h} {k}\n" for h,k in seq))
    found = {}
    for r,line in zip(seq,result.stdout.splitlines(),strict=True):
        h,k,left,gap,reach = map(int,line.split())
        assert r == (h,k) and left and reach > gap > 0
        found[r] = (left,gap,reach)
    return found


def original(binary, d, last):
    old = [r for r in integers(DATA/"initial_pairs.csv", PAIRS) if r[0] <= last]
    w = widths(binary,d,[(r[0],r[3]) for r in old])
    for h,t,p,k,l,x,y,left,gap,reach in old:
        a,b,c = w[h,k]
        assert (left,gap) == (a,b) and reach == (c if k == l else 0)
    print(f"Both flanks checked on {len(old):,} earlier pairs.")


@contextmanager
def reader(binary,index,depth):
    with Popen([binary,"--data",index,"--depth",str(depth),"batch"],
               stdin=PIPE, stdout=PIPE, text=True) as proc:
        def ask(op,n):
            print(op,n,file=proc.stdin,flush=True)
            return int(proc.stdout.readline())
        try:
            yield ask
        finally:
            proc.stdin.close()
            assert proc.wait() == 0


def high(path):
    answer = {}
    for h,g in groupby(integers(path, FRONT), key=lambda r:r[0]):
        if h < START:
            continue
        *pairs, mark = g
        assert mark[1:5] == (0,0,0,0) and mark[6] == len(pairs)
        assert all(0 < r[1] < r[2] < mark[5] for r in pairs)
        answer[h] = mark[5], pairs
    assert list(answer) == list(range(START,max(answer)+1))
    return answer


def bounds(groups, ask):
    for h,(n,g) in groups.items():
        q = n-1
        for _ in range(h-31):
            q = ask("sum", q)
        x = ask("cut",q)
        assert x >= max((r[-1] for r in g),default=0)
        yield h,n,q,x,x+1


def measure(groups,end,ask,binary,d):
    req = []
    for h,(_,g) in groups.items():
        for _,t,p,a,b,f,x,y in g:
            req.append((h,f+a-1))
            if (x-y)%2 and y < end:
                req.append((h+1,f+a-1+((1-x%2) << (h+1))))
    sizes = widths(binary,d,req)
    images = {}
    for h,(_,g) in groups.items():
        for _,t,p,a,b,f,x,y in g:
            k = f+a-1
            l,r,z = sizes[h,k]
            if (x-y)%2 and y < end:
                for i in (x,y):
                    if i not in images:
                        images[i] = ask("sum",i)
                u,v,w = sizes[h+1,k+((1-x%2) << (h+1))]
                out = (images[x], images[y], u,v,w)
            else:
                out = (0,)*5
            yield h,t,p,l,r,z,*out


def replay(groups, cap, widths_data, end):
    """Every untested pair with terminal height below START is too short."""
    H = max(groups)
    bound = maxima(H+1)
    assert end > LIMIT and len(groups) == len(cap)
    last = []
    all_pairs = defaultdict(list)
    widths_data = iter(widths_data)
    for i,(h,(n,g)) in enumerate(groups.items()):
        j,m,q,z,excluded = cap[i]
        assert (j,m) == (h,n) and q >= m-1 and excluded == z+1
        assert excluded >= LIMIT and (h < H or excluded >= end)
        for _,t,p,a,b,f,x,y in g:
            j,r,s,l,gap,reach,bx,by,u,v,w = next(widths_data)
            assert (h,t,p) == (j,r,s)
            assert l < x < y <= z and reach > gap > 0 and l+reach <= bound[h]
            assert (x-y)%2 or (bx,by,u,v,w) == (0,)*5
            if y >= end:
                continue
            if h == H:
                last.append((x,y))
            length = l+(reach if a == b else gap)
            item = Witness(y-l,x-l,length,h,t,p)
            all_pairs["equal"].append(item)
            if (x-y)%2:
                all_pairs["odd"].append(item)
                assert x <= bx <= 2*x and y <= by <= 2*y and bx < by
                assert u < bx and w > v > 0 and u+w <= bound[h+1]
                L = u+(w if a == b else v)
                assert length+2 <= L <= 2*length+2
                all_pairs["complement"].append(Witness(by-u,bx-u,L,h+1,t,p))
            else:
                assert (bx,by,u,v,w) == (0,)*5
    assert next(widths_data,None) is None
    # Any pair at greater height needs another equal parity and a
    # surviving later cut still before the physical cutoff.
    assert all((x-y)%2 or (y//3)*4 >= end for x,y in last)
    old = {(int(r["h"]),int(r["t"]),int(r["p"])):r
           for r in rows(DATA/"initial_pairs.csv") if int(r["h"]) >= START}
    for row in all_pairs["equal"]:
        if row.second >= LIMIT:
            continue
        if (row.h,row.t,row.p) not in old:
            # A left flank can start before the limit although its cut does not.
            assert next(z[-1] for z in groups[row.h][1]
                        if z[1:3] == (row.t,row.p)) >= LIMIT
            continue
        z = old.pop((row.h,row.t,row.p))
        left = int(z["left"])
        assert row.second == int(z["second"])-left and row.a == int(z["cut"])-left
        assert row.length == left + (int(z["letter"]) or int(z["gap"]))
    assert not old

    records = []
    for kind in ("equal","odd","complement"):
        for delta,name in enumerate(("W","K")):
            legacy = Repetitions(name,kind=kind)
            assert legacy.limit == LIMIT
            small = max(bound[:START+(kind=="complement")])+delta
            assert small < legacy.ends[-1] and legacy.table[-1].second+legacy.ends[-1] < LIMIT
            cand = [Witness(r.second,r.original,r.last,r.h,r.source,r.copy) for r in legacy.table]
            cand += [Witness(z+delta,a+delta,n,h,t,p) for z,a,n,h,t,p in all_pairs[kind]]
            result = envelope(cand,end)
            assert result[:len(legacy.table)] == legacy.table
            # The terminal cut of the actual matching word must be inside
            # the word. For a complementary pair the later cut is moved
            # by S, and S(x) >= 4 floor(x/3) by absence of triples.
            for h,_,_,_,excluded in cap:
                bar = kind=="complement"
                low = 4*(excluded//3) if bar else excluded
                if low<end:
                    size = bound[h+bar]+delta
                    assert size <= result[-1].last,(kind,name,h,size,low)
                    first = next(row for row in result if row.last>=size)
                    assert first.second+size<=low,(kind,name,h,size,low)
            records.extend((kind,name,*r) for r in result)
            r = result[-1]
            print(f"{name} {kind} through {end:,}. Longest {r.last:,} at {r.original:,} "
                  f"and {r.second:,}. Height {r.h}.")
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source",type=Path,default=DATA/"phase_pairs.csv.gz")
    parser.add_argument("--index",type=Path,default=DATA/"word_index_long.bin")
    parser.add_argument("--query",type=Path,help="word_index")
    parser.add_argument("--binary",type=Path,help="phase_widths")
    parser.add_argument("--depth",type=int,default=22)
    parser.add_argument("--out",type=Path,default=DATA)
    parser.add_argument("--limit",type=int)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--pilot",type=int)
    args = parser.parse_args()
    if args.pilot:
        original(args.binary, args.depth, args.pilot)
        return
    groups = high(args.source)
    base = args.out
    if args.write:
        assert args.query and args.binary
        base.mkdir(parents=True,exist_ok=True)
    if args.query:
        with reader(args.query,args.index,args.depth) as ask:
            cap = list(bounds(groups,ask))
            lim = min(r[-1] for r in cap)
            print(f"Full scans or exclusions by last cut through {lim:,}.")
            n = args.limit or (lim if args.write else int(next(rows(base/"repeat_limit.csv"))["limit"]))
            data = list(measure(groups,n,ask,args.binary,args.depth))
    else:
        n = int(next(rows(base/"repeat_limit.csv"))["limit"])
        cap = list(integers(base/"phase_caps.csv",CAPS))
        data = list(integers(base/"phase_widths.csv",WIDTHS))
    records = replay(groups,cap,data,n)
    for stem,header,entries in (("repeat_limit",HEADER,[(n,START,max(groups))]),
                                ("phase_caps",CAPS,cap),("phase_widths",WIDTHS,data),
                                ("higher_collisions",RESULT,records)):
        compare(base/(stem+".csv"),header,entries,args.write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
