#!/usr/bin/env python3
"""First second starts by intrinsic derivative height, with the origin correction."""
import argparse
from collections import defaultdict

from early_cuts import Sums
from first_repeat import Repetitions
from verify_collisions import PAIRS, SPANS
from verify_complexity import DATA, rows, compare
from verify_coverage import integers
from verify_front import FRONT
from verify_higher import WIDTHS

COLUMNS = "h,t,v,correction,first_start,second_start,second_cut,origin_scale,attained_length"


def derivative(word):
    y = []
    for i, v in enumerate(word):
        if i and v == word[i-1]:
            y[-1] += 1
        else:
            y.append(1)
    assert max(y) <= 2
    return bytes(y[int(y[0] == 1):len(y)-int(y[-1] == 1)])


def height(word):
    h = 0
    while len(word) > 1:
        h += 1
        word = derivative(word)
    return h


def direct(s, through, records):
    """Find the first match by actual letters and heights.

    For a given h, a repeated word of height >=h exists from a pair of
    positions iff their whole available common prefix reaches height h.
    """
    if not through:
        return
    limit = records[through-1][5]
    size = limit+max(r[-1] for r in records[:through])+2
    s.generate(size)
    w = bytes(s.letters[:size])
    first = [None]*through
    for b in range(1, limit+1):
        for a in range(b):
            n = 0
            while b+n < size and w[a+n] == w[b+n]:
                n += 1
            if n:
                j = height(w[b:b+n])
                for i in range(min(j, through)):
                    if first[i] is None:
                        first[i] = b
    assert first == [r[5] for r in records[:through]]
    print(f"Checked all starting pairs by literal derivatives through h={through}.")


def run(args):
    s = Sums()
    groups = defaultdict(list)
    for row in integers(DATA/"initial_pairs.csv", PAIRS):
        groups[row[0]].append(row)
    maximum = {int(r["j"]): (int(r["minimum"]), int(r["maximum"]))
               for r in rows(DATA/"strong_levels.csv")}
    entries = []
    prior = 0
    inrc = Repetitions("W")
    for h, count, *_ in integers(DATA/"pair_spans.csv", SPANS):
        data = groups[h]
        v = min((r[2] for r in data if r[1]), default=count)
        if v >= count:
            break
        primary, = (r for r in data if r[1] and r[2] == v)
        _, t, p, _, _, x, y, left, gap, _ = primary
        assert 1 <= t < p and prior <= p <= 2**h+1
        prior = v
        special = [r for r in data if not r[1] and r[2] == p-1 and r[3] == r[4]]
        assert len(special) <= 1
        e = len(special)
        B = y-left-e
        if e:
            a, n = 0, special[0][-1]
            assert special[0][6] == B
        else:
            a, n = x-left, left+gap
        assert 0 <= a < B and B > (entries[-1][5] if entries else 0)
        assert B == min(r[6]-(r[7] if r[1] else 0)
                        for r in data if r[1] or r[3] == r[4])
        b = s.cascade(1, h)
        if h <= 15:
            assert y == s.cascade(p, h) and B+e == s.cascade(p, h, -1)
            u = s.key(t, h)[0]
            assert s.key(p, h)[0]//2 == u//2
            if h <= 11:
                s.generate(B+n+1)
                assert s.letters[a:a+n] == s.letters[B:B+n]
                assert height(s.letters[a:a+n]) == h
        if h-1 in maximum:
            lo, hi = maximum[h-1]
            assert lo <= n
            if lo <= inrc.ends[-1]:
                assert inrc.query(lo).second <= B
            if h > 1 and hi+1 <= inrc.ends[-1]:
                assert B <= inrc.query(hi+1).second
        entries.append((h, t, v, e, a, B, y, b, n))
    # The later census records both exposed widths even for unequal seeds.
    # A phase match suffices, so always use the width for an empty cut.
    start=len(entries)
    later=defaultdict(list)
    for h,t,p,u,v,f,x,y in integers(DATA/"phase_pairs.csv.gz",FRONT):
        if t<p and h>start:
            later[h].append((p,t,x,y))
    widths={(h,t,p):(left,gap) for h,t,p,left,gap,*_
            in integers(DATA/"phase_widths.csv",WIDTHS)}
    for rec in rows(DATA/"phase_front.csv"):
        h=int(rec["h"])
        if h<=start or len(entries)+1!=h or not rec["v"]:
            continue
        p,t,x,y=min(later[h])
        assert p==int(rec["v"]) and t==int(rec["t_v"]) and t>0
        assert len(later[h])==int(rec["pairs"])==int(rec["positive"])
        left,gap=widths[h,t,p]
        a,B=x-left,y-left
        b=s.cascade(1,h)
        assert B>entries[-1][5] and p>=entries[-1][2]
        assert 0<a<B and b>entries[-1][-2]
        entries.append((h,t,p,0,a,B,y,b,left+gap))
    assert len(entries) >= args.direct
    direct(s, args.direct, entries)
    compare(DATA/"height_returns.csv", COLUMNS, entries, args.write)
    h, t, v, correction, a, b, *_ = entries[-1]
    print(f"Through h={h}. First positive phase match {t:,}, {v:,}, physical starts {a:,}, {b:,}.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--direct", type=int, choices=range(8), default=6)
    cli.add_argument("--write", action="store_true")
    run(cli.parse_args())
