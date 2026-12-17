#!/usr/bin/env python3
"""Rebuild signed scores, test the projection identities and verify short maxima."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

from sharp_windows import literal_addresses
from verify import read, size, table
from verify_complexity import DATA, compare
from verify_observations import word_and_integral

HEADER = "paired,h,N,end,value,maximum_num,maximum_at"
POINTS = ("N,height,sites,signed_square,full_square_excess,trit_square_excess,"
          "signed_rate_down_1e12,b_up_1e12")
BANDS = ("N,end,height,position,score,ceiling_h,ceiling_at,ceiling_num,"
         "lower_1e12,upper_1e12")
EDGE = ("N,height,sites,full_deficit,full_square,full_distinct,trit_deficit,"
        "trit_square,trit_distinct,signed_square")
SCALE = 10**12


def words(n, height):
    w, starts = word_and_integral(size(n)+2)
    return w, starts, literal_addresses(w, starts, size(n), height)


def edge(n):
    w, _, labels = words(n, n)
    values = [EDGE]
    for h in (n, n-1):
        m = size(n)
        c = Counter(2*z+w[i]-1 for i, z in enumerate(labels[h]))
        d = Counter(labels[h])
        def score(count, v):
            return (sum(max(x-v, 0) for x in count.values()),
                    sum(x*x for x in count.values()), len(count))
        r = (n, h, m, *score(c, 3**(n-h)), *score(d, 2*3**(n-h)))
        values.append(",".join(map(str, (*r, 2*r[4]-r[7]))))
    return values


def literal(n, height, initial=False):
    """No tile grouping. Both records are considered at each individual site."""
    w, starts, labels = words(n, height)
    if initial:
        w = [1]+list(w)
        starts = [0]+[1+j for j in starts]
        new = literal_addresses(w, starts, size(n)+1, height)
        assert all(b == [0]+a for a, b in zip(labels, new))
        labels = new
    records = {}
    for h, ids in enumerate(labels):
        for paired in ([0, 1] if h == height else [0]):
            state = {}
            start = v = 0
            for k in range(n+1):
                end = size(k)+initial
                best = at = 0
                for i in range(start, end):
                    delta = 1 if paired else 2*w[i]-3
                    z = ids[i]
                    old = state.get(z, 0)
                    v += 1+2*old*delta
                    state[z] = old+delta
                    if not at or v*at > best*(i+1):
                        best, at = v, i+1
                records[paired,h,k] = v, best, at
                start = end
    return records


def identities():
    """Independently identify keys by the words in physical space."""
    w, s, labels = words(9, 8)
    w = bytes(w)
    bar = bytes.maketrans(b"\x01\x02", b"\x02\x01")
    cases = 0
    for t in range(1, 42):
        x = list(range(t+1))
        for h in range(9):
            m = x[-1]
            scores, by = Counter(), Counter()
            for j in range(m):
                scores[labels[h][j]] += 2*w[j]-3
            for start, stop in zip(x, x[1:]):
                word = w[start:stop]
                first = word[0]
                if first == 1:
                    word = word.translate(bar)
                by[word] += 2*first-3
            assert sum(c*c for c in scores.values()) == sum(
                len(a)*c*c for a,c in by.items())
            if h < 8:
                y = [s[u] for u in x]
                assert sum((2*a.count(2)-len(a))*c for a,c in by.items()) == 2*y[-1]-3*m
                x = y
            cases += 1
    # At each full parent prefix check the two-copy estimate. Cut one
    # position into the next run when it has two children.
    for h in range(1, 9):
        for t in list(range(0, 75))+[109, 361, 1000]:
            src = Counter((w[j], labels[h-1][j]) for j in range(t))
            p = F(sum(c*c for c in src.values()))-F(t*t, 2*3**(h-1))
            for extra in range(w[t]):
                m = s[t]+extra
                copies = Counter(labels[h][:m])
                v = F(sum(c*c for c in copies.values()))-F(m*m, 3**h)
                if not extra:
                    assert v == sum(a*c*c for (a,z),c in src.items())-F(m*m, 3**h)
                assert max(v-2*p-extra, 0)**2 <= 8*p*extra
                cases += 1
    print("Literal signed and copied counts", cases)


def check_paired(full, trit, c, n):
    tail = full[n]["tail"]
    excess = trit-c[n]["paired_collisions"]
    if tail:
        assert excess % tail == 0 and excess//tail % 2 == 1
        assert 1 <= excess//tail <= 4*full[n]["max_n"]+1
    else:
        assert not excess


def scan(data, last, write, initial=False):
    full, c = table(data/"global.csv"), table(data/"observed.csv")
    pre = {r["N"]:r for r in read(data/"prefix.csv")}
    stem = "orientation_k" if initial else "orientation"
    result = list(read(data/(stem+".csv")))
    top = max(r["h"] for r in result)
    final = max(r["N"] for r in result)
    assert top == final+1
    keys = [(q, h, n) for q in (0,1) for h in (range(top+1) if not q else [top])
            for n in range(final+1)]
    assert [(r["paired"],r["h"],r["N"]) for r in result] == keys
    raw = literal(last, top, initial)
    by = {}
    for r in result:
        q,h,k = key = r["paired"],r["h"],r["N"]
        m = size(k)+initial
        a,b,p = r["value"],r["maximum_num"],r["maximum_at"]
        assert r["end"] == m and (size(k-1)+initial if k else 0) < p <= m
        assert 0 <= a <= m*m and b*m >= a*p and 0 <= b <= p*p
        assert (a-m)%2 == (b-p)%2 == 0 and abs(b-a) <= (m-p)*(m+p)
        if k <= last:
            assert (a,b,p) == raw[key]
        if not q and not h:
            assert a == (pre[k]["end_sum"]-initial)**2 and isqrt(b)**2 == b
            assert b <= max(abs(pre[k]["min_sum"]-initial),abs(pre[k]["max_sum"]-initial),int(initial))**2
        if not initial and k == h and h >= 2:
            check_paired(full, 2*full[k]["collision_numerator"]-a, c, k)
        v = F(b,p)
        by[key] = a,v,b,p
        if h and not q:
            old = by[0,h-1,k]
            assert old[0] <= 3*a and old[1] <= 3*v
        if q:
            assert v >= by[0,h,k][1] and a >= max(m,by[0,h,k][0])
    out = []
    for k in range(final+1):
        j = max(range(top+1),key=lambda h: by[0,h,k][1])
        _,v,a,p = by[0,j,k]
        _,u,b,q = by[1,top,k]
        out.append((k,size(k)+initial,j,p,a,top,q,b,int(v*SCALE),-int((-max(v,u)*SCALE)//1)))
    assert max(by[0,h,k][1] for h in range(top+1) for k in range(final+1)) >= max(
        by[1,top,k][1] for k in range(final+1))
    if not initial and final >= 25:
        # Signed maximum at the first origin and a bound at the second
        # origin after adding one singleton. The published test stops at 25.
        assert max(r[9] for r in out[18:26]) < 2341*SCALE//1000
        assert max((v for (q,h,k),(a,v,b,p) in by.items() if not q and k<=25)) == F(665284244,230361566)
        assert max((v for (q,h,k),(a,v,b,p) in by.items() if q and k<=25)) <= F(1667,1000)
        assert F(15301,10000)**2 > F(2341,1000) and size(17) > 10000**2
        assert F(1531,1000)**2 < F(2344,1000) < F(665285007,230361567)
    if initial and final>=17:
        assert max(v for (q,h,k),(a,v,b,p) in by.items() if k<=25) == F(665285007,230361567)
        if final>=25:
            assert max(v for (q,h,k),(a,v,b,p) in by.items() if q and k<=25) < F(1667,1000)
    compare(data/(stem+"_maxima.csv"), BANDS, out, write)
    print("K" if initial else "W", "all heights through prefix", size(final)+initial, "literal through", size(last)+initial)
    print("Largest measured ratio", max(out,key=lambda x:F(x[4],x[3])))
    print("Ceiling", max(out,key=lambda x:F(x[7],x[6])))


def points(data, write):
    full, c = table(data/"global.csv"), table(data/"observed.csv")
    if (data/"observed_edge.csv").exists():
        for a in read(data/"observed_edge.csv"):
            assert c.setdefault(a["N"],a)==a
    rows = list(read(data/"window_levels.csv"))+list(read(data/"orientation_edge.csv"))
    n = rows[0]["N"]
    m = size(n)
    digit = next(r["end_sum"] for r in read(data/"prefix.csv") if r["N"] == n)
    square = digit*digit
    tab = [(square,square//2,0)]
    for h,r in enumerate(sorted(rows,key=lambda x:x["height"]),1):
        assert (r["N"],r["height"],r["sites"]) == (n,h,m)
        a,b = r["full_square"],r["trit_square"]
        target = 3**(n-h)
        x,y = a-target*m,b-2*target*m
        o = 2*x-y
        if "signed_square" in r:
            assert r["signed_square"] == o
        prior = tab[-1]
        assert o >= 0 and y >= 0 and all(u<=3*v for u,v in zip(prior,(o,x,y)))
        for name,value,base in [("full",x,target),("trit",y,2*target)]:
            assert 4*r[name+"_deficit"]**2 <= m*value
            assert (value+m*base)*r[name+"_distinct"] >= m*m
        tab.append((o,x,y))
        if h == n:
            assert (r["full_distinct"],a) == (full[n]["distinct"],full[n]["collision_numerator"])
            check_paired(full, b, c, n)
    assert len(tab) == n+1
    out = []
    for h,(o,x,y) in enumerate(tab):
        t = o*3**h*SCALE*SCALE
        r = isqrt(t)//m
        r += (r*m)**2 < t
        assert (r*m)**2 >= t and (r == 0 or ((r-1)*m)**2 < t)
        out.append((n,h,m,o,x,y,o*SCALE//m,r))
    compare(data/"orientation_points.csv", POINTS, out, write)
    print("At",m,"maximum B/n",max(out,key=lambda x:x[3]))
    for a in (100,1000,10000):
        print("Last failing 1/"+str(a),max(h for h,(o,x,y) in enumerate(tab) if abs(m-o)*a>=m))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--data",type=Path,default=DATA)
    parser.add_argument("--scan-only",action="store_true")
    parser.add_argument("--points-only",action="store_true")
    options = parser.parse_args()
    assert not (options.scan_only and options.points_only)
    identities()
    if not options.points_only:
        scan(options.data, 10 if options.extended else 8, options.write)
        scan(options.data, 10 if options.extended else 8, options.write, True)
    if not options.scan_only:
        points(options.data, options.write)
