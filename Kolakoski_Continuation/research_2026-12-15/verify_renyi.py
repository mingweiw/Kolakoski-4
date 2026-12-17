#!/usr/bin/env python3
"""Reconstruct the complete canonical cylinder spectrum from two length trees."""
import argparse
import csv
import gzip
from collections import Counter
from fractions import Fraction as F
from itertools import groupby

from verify_complexity import DATA, compare, extend, rows
from verify_dilation import logs, LQ, UQ, L2, U2

UNIT = 10**12


def direct(limit):
    """Direct extension with no bispecial or length identity."""
    levels = [{b"": (0, 0)}, {bytes([i]): (0, 1) for i in (1, 2)}]
    yield Counter(levels[1].values())
    for n in range(2, limit+1):
        new = {}
        for word in levels[-1]:
            for c in (b"\1", b"\2"):
                v = word+c
                lengths = [sum(1 for _ in g) for _, g in groupby(v)]
                if max(lengths) <= 2:
                    a = int(lengths[0] == 1)
                    b = len(lengths)-int(lengths[-1] == 1)
                    der = bytes(lengths[a:b])
                    value = levels[len(der)].get(der)
                    if value is not None:
                        j, end = value
                        new[v] = (j+1, end)
        levels.append(new)
        yield Counter(new.values())


def hinges(name, query, literal):
    """Sum (n-1-length)_+ over a complete level, for increasing n."""
    records = list(rows(DATA/(name+"_levels.csv")))
    assert 0 <= literal < len(records)
    out = {n: [] for n in query}
    literal_words = ([b"\1", b"\2"] if name == "single" else [b"\1\2", b"\2\1"])
    with gzip.open(DATA/(name+"_hist.csv.gz"), "rt") as src:
        csvrows = csv.reader(src)
        assert next(csvrows) == ["j", "length", "words"]
        prev = -1
        for j, r in enumerate(records):
            assert int(r["j"]) == j and int(r["minimum"]) >= prev+2
            prev = int(r["minimum"])
            if j <= literal:
                check = Counter(map(len, literal_words))
            pos = last = count = mass = squares = 0
            for i in range(int(r["distinct_lengths"])):
                h, l, c = map(int, next(csvrows))
                assert h == j and last < l and c > 0 and c % 2 == 0
                if not i:
                    assert l == prev
                if j <= literal:
                    assert check.pop(l) == c
                while pos < len(query) and query[pos] <= l+1:
                    n = query[pos]
                    out[n].append((n-1)*count-mass)
                    pos += 1
                last = l
                count += c
                mass += c*l
                squares += c*l*l
            for n in query[pos:]:
                out[n].append((n-1)*count-mass)
            assert int(r["maximum"]) == last
            assert int(r["words"]) == count == 2**(j+1)
            assert int(r["mass"]) == mass == (10 if name == "single" else 12)*3**j-4*count
            assert int(r["squares"]) == squares
            if j <= literal:
                assert not check
                if j < literal:
                    literal_words = [extend(w, b, True) for w in literal_words for b in (1, 2)]
                    assert len(set(literal_words)) == len(literal_words)
        assert next(csvrows, None) is None
    return out


def spectrum(n, strong, single):
    # B_0 is empty. C_k starts at either singleton. All x,y are multiplied by 2^(k+1).
    b = [n-1]+strong
    assert len(b) == len(single)+1 and b[-1] == 0
    x = [g-f for g, f in zip(single, b[1:])]
    y = [2*f-g for f, g in zip(b, single)]+[0]
    nodes = Counter({(0, 1): 2-y[0]})
    for j, (u, v, w) in enumerate(zip(x, y, y[1:]), 1):
        assert 0 <= u <= v <= 2*3**(j-1) and w <= 3*v
        nodes[j, 0] = v-u
        nodes[j, 1] = 2*u+v-w
    assert all(c >= 0 and c % 2 == 0 for c in nodes.values())
    nodes = +nodes
    total = sum(nodes.values())
    assert total == 1+n+sum(b)
    rem = F(1)
    for j, v in enumerate(y):
        rem -= F(2*nodes[j, 0]+nodes[j, 1], 2*3**j)
        assert rem == F(v, 2*3**j)
    return nodes


def down(lo, hi):
    i = (lo*UNIT).__floor__()
    assert 0 <= i and hi*UNIT < i+1
    return i


def metrics(n, nodes):
    total = sum(nodes.values())
    e = s = c = h = u = v = overlap = F(0)
    for (j, a), m in nodes.items():
        p = F(1, 3**j*2**a)
        w = F(1, total)
        h += m*j*p
        s += m*a*p
        c += m*p*p
        u += m*j*w
        v += m*a*w
        e += m*p
        overlap += m*min(w, p)
    assert e == 1 and 1 >= c >= F(1, total) and h >= 0 and 0 <= s <= 1
    log3, up3 = LQ+L2, UQ+U2
    low, high = h*log3+s*L2, h*up3+s*U2
    lo, hi = logs(total)
    ent = down(low, high)
    if overlap == 1:
        d = rev = 0
        assert c*total == 1 and h == u and s == v
    else:
        d = down(lo-high, hi-low)
        rev = down(u*log3+v*L2-hi, u*up3+v*U2-lo)
    return (n, total, str(h), str(s), str(c), str(overlap), ent, d, rev)


def main(direct_n, literal, write):
    levels = list(rows(DATA/"strong_levels.csv"))
    cap = int(levels[-1]["minimum"])+1
    assert cap >= max(direct_n, 10**6) and direct_n >= 1
    known = {int(r["n"]): int(r["smooth"]) for r in rows(DATA/"complexity.csv")}
    query = sorted(set(range(1, max(direct_n, 128)+1)) |
                   {n for n in known if 1 <= n <= cap} | {cap})
    strong = hinges("strong", query, literal)
    single = hinges("single", query, literal)
    literal_counts = direct(direct_n)
    counts, results = [], []
    for n in query:
        a = spectrum(n, strong[n], single[n])
        if n in known:
            assert sum(a.values()) == known[n]
        if n <= direct_n:
            assert next(literal_counts) == a, n
        if n <= 128 or n in known or n == cap:
            counts.extend((n, j, z, m) for (j, z), m in sorted(a.items()))
            row = metrics(n, a)
            results.append(row)
            if n in (10, 100, 1000, 10000, 100000, 1000000, cap):
                print(f"n={n} count={row[1]} E[height]={float(F(row[2])):.7f} "
                      f"H={row[6]/UNIT:.10f} overlap={float(F(row[5])):.10f}", flush=True)
    compare(DATA/"cylinder_counts.csv", "n,height,terminal_length,count", counts, write)
    compare(DATA/"word_entropy.csv",
            "n,smooth,mean_height,p_single,p_collision,overlap,entropy_floor_x1e12,"
            "kl_rho_uniform_floor_x1e12,kl_uniform_rho_floor_x1e12", results, write)
    print(f"Checked both padded trees through {literal} and all raw cylinders through {direct_n}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--literal", type=int, default=9)
    cli.add_argument("--direct", type=int, default=24)
    args = cli.parse_args()
    main(args.direct, args.literal, args.write)
