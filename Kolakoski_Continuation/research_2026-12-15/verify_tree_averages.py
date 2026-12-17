#!/usr/bin/env python3
"""Check paired expansions, cyclic keys, guards, relative errors and the sweep."""
import argparse
from collections import Counter
import csv
from itertools import product
from fractions import Fraction as F
from pathlib import Path

from verify_odd_circles import DATA, integrate, rows, signed_ones
from verify_tree_extensions import trees
from verify_rotations import forward

HEADER = "j,h,keys,cuts,ones,twos,seen,min_count,min_key,max_count,max_key,squares"


def constants():
    a, b = F(1499984389662743, 10**15), F(1500015600271525, 10**15)
    assert 2*(a/b)**2 > F(19999, 10000)
    # (1-1/20000)^25001 >= [(1-1/20000)^3126]^8 > 1/4
    assert 8*3126 >= 25001 and (1-F(3126, 20000))**8 > F(1, 4)
    assert 2*a**4 > 9
    assert (F(4, 3)/F(5, 3))**2*2 == F(32, 25)
    assert F(32, 25)**3 < F(64, 25) and (F(9, 2)) < F(4, 3)**6


def lift(w, t, z):
    for _ in range(t):
        w = integrate(w, 1+z % 2)
        z //= 2
    return w


def aggregate(v, j):
    lists = trees(j)
    total = 0
    bias = 0
    group_means = Counter()
    group_square = Counter()
    for tree in lists:
        leaves = [lift(v, 2*j, z) for z in tree]
        n = sum(map(len, leaves))
        d = 2*sum(map(sum, leaves))-3*n
        total += n
        bias += d
        trunc = tuple(sorted({z % (4**(j-1)) for z in tree}))
        group_means[trunc] += d
        group_square[trunc] += d*d
        for z in trunc:
            t = lift(v, 2*j-2, z)
            i = [k for k, w in enumerate(tree) if w % (4**(j-1)) == z]
            assert len(i) == 2
            x, y = i
            assert len(leaves[x])+len(leaves[y]) == 3*sum(t)
            b = (tree[x] >> (2*j-2)) ^ (tree[x] >> (2*j-1))
            diff = sum(2*sum(leaves[k])-3*len(leaves[k]) for k in i)
            assert diff == (-1)**(b & 1)*signed_ones(t)
    assert bias == 0 and 2**(j-1)*total == 3*sum(v)*9**(j-1)*len(lists)
    for trunc in group_means:
        assert not group_means[trunc]
        assert group_square[trunc] == (1 << len(trunc))*sum(
            signed_ones(lift(v, 2*j-2, z))**2 for z in trunc)
    return len(lists)


def testword(seed, h, phase):
    # Minimal inverse with the prescribed run colors at the anchor.
    u = bytearray([seed]) if seed else bytearray()
    mark = 0
    for _ in range(h):
        c = 1+(phase & 1)
        phase //= 2
        if not u:
            u = bytearray([3-c, c])
            mark = 1
            continue
        v = integrate(u, c if mark % 2 == 0 else 3-c)
        mark = sum(u[:mark])
        if u[0] == 1:
            v.insert(0, 3-v[0])
            mark += 1
        if u[-1] == 1:
            v.append(3-v[-1])
        u = v
    return bytes(u)


def cyclic(w, H):
    # Read cyclic runs independently. Record every orientation and
    # seed at every cut. w starts at a preserved seam.
    colors = [0]*len(w)
    h, a = 0, w
    while h <= H:
        c = Counter(2*p+x-1 for x, p in zip(a, colors))
        yield h, c
        if h == H:
            break
        assert a[0] != a[-1]
        pos = [i for i in range(len(a)) if a[i-1] != a[i]]
        colors = [2*colors[i]+a[i]-1 for i in pos]
        a = bytearray(y-x for x, y in zip(pos, pos[1:]+[len(a)]))
        assert 1 <= min(a) and max(a) <= 2
        h += 1


def raw(w, h, c):
    tests = {}
    for t in range(1 << h):
        for seed in (1, 2):
            tests[testword(seed, h, t)] = c[2*t+seed-1]
        if h:
            tests[testword(0, h, t)] = c[2*t]+c[2*t+1]
    assert len(tests) == (3 if h else 2)*(1 << h)
    data = bytes(w)*(2+max(map(len, tests))//len(w))
    for k in set(map(len, tests)):
        targets = {v for v in tests if len(v) == k}
        record = Counter(s for p in range(len(w)) if (s := data[p:p+k]) in targets)
        for v in targets:
            assert record[v] == tests[v], (h, v, record[v], tests[v])
    return len(tests)


def record(j, h, c):
    size = 2 << h
    v = [c[i] for i in range(size)]
    low, high = min(v), max(v)
    return (j, h, size, sum(v), sum(v[::2]), sum(v[1::2]), sum(bool(x) for x in v),
            low, v.index(low), high, v.index(high), sum(x*x for x in v))


def literal(stop, table):
    w = bytearray([1])
    all_words = [w]
    n = 0
    for j in range(stop+1):
        if j:
            w = integrate(integrate(w*2))
            all_words.append(w)
        for h, c in cyclic(w, 2*j):
            if (j, h) in table:
                assert record(j, h, c) == table[j, h]
            if h <= 9 and (j <= 5 or h <= 5):
                n += raw(w, h, c)
            if h % 2 == 0:
                r = h//2
                v = all_words[j-r]
                if r:
                    other = Counter(2*t+x-1 for x, orbit in zip(v, forward(v, r)) for t in orbit)
                else:
                    other = Counter(x-1 for x in v)
                assert c == other
    return n


def load(path):
    with path.open() as f:
        assert next(f).strip() == HEADER
        return [tuple(map(int, x)) for x in csv.reader(f)]


def validate(lines, circles):
    table = {(r[0], r[1]): r for r in lines}
    assert len(lines) == len(table)
    last_j = max(j for j, h in table)
    for j in range(last_j+1):
        n = circles[j][1]
        last_h = max(k for i, k in table if i == j)
        assert j <= last_h <= 2*j and last_h % 2 == 0
        prev = F(-1)
        last_seen = True
        for h in range(last_h+1):
            _, _, k, cuts, one, two, seen, lo, a, hi, b, sq = table[j, h]
            assert k == 2 << h and 0 <= a < k and 0 <= b < k
            assert cuts == one+two and (h == 0 or one+2*two == table[j, h-1][3])
            if h % 2 == 0:
                r = h//2
                _, L, A, _ = circles[j-r]
                assert cuts == L << r and two == (A-L) << r
            else:
                assert one == two == circles[j-(h+1)//2][2] << (h//2)
            assert 0 < seen <= min(k, cuts) and (seen == k) == bool(lo)
            assert last_seen or lo == 0
            assert lo*k <= cuts <= hi*seen and lo <= hi
            assert sq >= cuts and sq % 2 == cuts % 2 and sq*seen >= cuts*cuts
            assert sq <= hi*cuts and sq >= hi*hi+cuts-hi
            scale = F(2*3**h, n)
            err = max(1-lo*scale, hi*scale-1)
            assert prev <= err
            prev = err
            last_seen = bool(lo)
    return table


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    p.add_argument("--path", type=Path, default=DATA/"tree_incidence.csv")
    p.add_argument("--merge", type=Path, nargs="+")
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    constants()
    circles = rows("odd_circles", "j,length,sum,excess")
    lines = [z for f in opt.merge for z in load(f)] if opt.merge else load(opt.path)
    table = validate(lines, circles)
    stop = min(max(j for j, h in table), 8 if opt.extended else 5)
    n = literal(stop, table)
    k = sum(aggregate(w, j) for j in range(1, 4) for length in range(1, 5 if opt.extended else 3)
            for w in product((1, 2), repeat=length))
    print(f"{k} label trees with drivers. {len(table)} census rows. "
          f"{n} direct guarded-word checks. All cyclic keys through j={stop}.")
    if opt.write:
        assert opt.merge
        with opt.path.open("w") as f:
            print(HEADER, file=f)
            for key in sorted(table):
                print(*table[key], sep=",", file=f)


if __name__ == "__main__":
    main()
