#!/usr/bin/env python3
"""Verify top-list moments, choice profiles, digit variation and fair conditioning."""
import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import groupby, product
from math import ceil, isqrt
from pathlib import Path

from verify import read, table, size
from verify_complexity import DATA, compare, extend, log_bounds
from verify_observations import word_and_integral

Q = F(3, 2)
SCALE = 10**12
GUARD = 10**19


def up(x):
    return ceil(x*SCALE)


def upper_root(x):
    z = F(x)*GUARD**2
    n = isqrt(z.numerator//z.denominator)
    return F(n+(n*n < z), GUARD)


def law(length):
    """Exact cylinder numerators over 2*3^length from trimmed derivatives."""
    out = {}
    for v in product((1, 2), repeat=length):
        u = v
        den = 1
        while len(u) >= 2:
            a = [sum(1 for _ in g) for _, g in groupby(u)]
            if max(a) > 2:
                break
            u = a[int(a[0] == 1):len(a)-int(a[-1] == 1)]
            den *= 3
        else:
            out[bytes(v)] = size(length)//((1+len(u))*den)
    assert sum(out.values()) == size(length)
    return out


def fair(stop):
    # Check both sides of the discrepancy for *every subset* of the
    # words of each tested length, for every initial choice history.
    words = [b"\1", b"\2"]
    lengths = [[1]]
    laws = [(l, law(l)) for l in range(1, 6)]
    checked = 0
    for j in range(stop+1):
        for l, weights in laws:
            values = []
            for word in words:
                counts = Counter(word[r:r+l] for r in range(len(word)-l+1))
                assert counts.keys() <= weights.keys()
                values.append((len(word), counts))
            for i in range(j, -1, -1):
                nxt = []
                for k in range(0, len(values), 2):
                    m = values[k][0]+values[k+1][0]
                    counts = values[k][1]+values[k+1][1]
                    errors = [size(l)*counts[w]-a*m for w, a in weights.items()]
                    cap = size(l)*(l-1)*lengths[i][k//2]*(1 << (j+1-i))
                    assert sum(max(0, z) for z in errors) <= cap
                    assert sum(max(0, -z) for z in errors) <= cap
                    nxt.append((m, counts))
                    checked += 1
                values = nxt
        lengths.append([sum(w) for w in words])
        words = [extend(w, b) for w in words for b in (1, 2)]
    print(f"Fair conditional word tests: {checked} history and length combinations")


def direct(n, data):
    w, S = word_and_integral(size(n))
    t = data[0]["tiles"]
    x = list(range(t+1))
    keys = [0]*t
    for i in range(n+1):
        if i:
            # The seed and each next entering color are the digits at
            # successive images of the start of the top letter.
            for j in range(t):
                keys[j] += (w[x[j]]-1) << (i-1)
            x = [S[y] for y in x]
        c = Counter(keys)
        r = data[i]
        assert len(c) == 2**i-r["missing"]
        assert min(c.values()) == r["min_count"] or r["missing"] and not r["min_count"]
        assert max(c.values()) == r["max_count"]
        assert sum(z*z for z in c.values()) == r["count_squares"]
        assert r["sites"] == x[-1]
        assert r["length_squares"] == sum((b-a)**2 for a, b in zip(x, x[1:]))
    assert size(n)-x[-1] < 2**n


def check(path, write, literal):
    data = defaultdict(dict)
    with path.open() as stream:
        for r in csv.DictReader(stream):
            n, i = int(r["N"]), int(r["i"])
            assert i == len(data[n])
            data[n][i] = {k: int(v) if v else None for k, v in r.items()}
    assert list(data) == list(range(2, max(data)+1))
    assert literal <= max(data)
    hi = max(int(x.stem[7:]) for x in DATA.glob("moments[0-9]*.csv"))
    v = [F(1)]
    canonical = [1]
    for r in read(DATA/f"moments{hi}.csv"):
        i = r["h"]
        assert i == len(v)
        c = r["canonical_squares"]
        canonical.append(c)
        v.append(F((2**i)*c, 9**i))
        assert v[-1] >= v[-2]
    g, lens = (table(DATA/f"{name}.csv") for name in ("global", "lengths"))
    observed = table(DATA/"types.csv")
    energies = table(DATA/"observed.csv")
    paired = {(r["N"], r["h"]): r for r in read(DATA/"paired.csv")}
    peaks = {r["N"]: max(-r["min_sum"], r["max_sum"]) for r in read(DATA/"prefix.csv")}
    out = []
    for n, d in sorted(data.items()):
        assert len(d) == n+1
        if n <= literal:
            direct(n, d)
        t = g[n]["complete_driver"]
        m = [paired[n, n-i]["tiles"] for i in range(n)]+[lens[n]["sites"]]
        assert m[0] == t and m[-1] == size(n)-g[n]["tail"]
        assert all(4*a <= 3*b <= 6*a for a, b in zip(m, m[1:]))
        maximum = d[n]["max_count"]
        for field in ("tiles", "min_count", "max_count", "missing"):
            assert d[n][field] == paired[n, n][field]
        oriented = sum(i*i*z for i, z in enumerate(observed[n]["complete_histogram"]))
        assert oriented <= d[n]["count_squares"] <= 2*oriented
        entropy_ratio = F(2**n*d[n]["count_squares"], t*t)
        assert 1 <= entropy_ratio < 3
        entropy_bound = log_bounds(entropy_ratio)[1] if entropy_ratio > 1 else F(0)
        moment = F(lens[n]["sum_squares"], t*Q**(2*n))
        r = [F(m[i], 2**(n+1)*Q**i) for i in range(n+1)]
        a = [F(d[i]["count_squares"], 2**(2*n+2-i)) for i in range(n+1)]
        assert a[0] == r[0]**2 and a[n] == a[0]*entropy_ratio
        b_low = b_hi = F(t*lens[n]["sum_squares"], m[n]**2)
        assert b_low >= 1
        for i in range(n+1):
            x = d[i]
            cells = 2**i
            assert x["tiles"] == t and 0 <= x["missing"] < cells
            assert (x["min_count"] == 0) == (x["missing"] > 0)
            assert x["min_count"]*cells <= t <= (cells-x["missing"])*x["max_count"]
            assert (cells-x["missing"])*x["count_squares"] >= t*t
            assert x["count_squares"] <= t*x["max_count"]
            assert (r[i]-r[n])**2 <= a[n]*(v[n]-v[i])
            if i:
                assert a[i-1] <= a[i] <= 2*a[i-1]
                assert (r[i]-r[i-1])**2 <= (a[i]-a[i-1])*(v[i]-v[i-1])
                assert d[i-1]["max_count"] <= 2*x["max_count"]
            if i <= 22:
                assert x["sites"] == m[i] and x["fair_squares"] == canonical[i]
                assert x["min_count"]*canonical[i] <= x["length_squares"] <= x["max_count"]*canonical[i]
                b = F(t*x["length_squares"], m[i]**2)
                assert b >= 1
                b_low = max(b_low, b)
            else:
                assert x["sites"] is x["fair_squares"] is x["length_squares"] is None
                # Triangle inequality in the empirical cut law.
                diff = F(2**n*maximum, t)*(v[n]-v[i])
                b = (upper_root(moment)+upper_root(diff))**2*(t*Q**i/m[i])**2
                assert b >= 1
            b_hi = max(b_hi, b)
        # Check the full variation bound and every suffix of the chain.
        total = F(0)
        for i in range(n-1, -1, -1):
            total += abs(r[i+1]-r[i])
            assert total**2 <= (a[n]-a[i])*(v[n]-v[i])
        # The two length moments agree with the independent signed census
        # where both are available. Its last row supplies the next increment.
        assert energies[n]["canonical_squares"] == canonical[n]
        variance = F(2**n * energies[n]["fair_energy"], 9**n)
        if n < hi:
            assert variance == 9*(v[n+1]-v[n])
        error = F(2**n, size(n))+upper_root(a[n]*variance)
        assert max(peaks[i] for i in range(n+1)) <= error*size(n)
        out.append((n, t, up(a[n]), up(v[n]), up(entropy_ratio), up(entropy_bound),
                    int(b_low*SCALE), up(b_hi), up(total), up(error), 1))
        print(f"N={n}: cut A={float(a[n]):.8f} V={float(v[n]):.8f}, "
              f"B in [{float(b_low):.8f}, {float(b_hi):.8f}]")
    if path.resolve() == (DATA/"cut_profile.csv").resolve():
        labels = ("N,tiles,A_up_x1e12,V_up_x1e12,collision_up_x1e12,entropy_up_x1e12,"
                  "B_low_x1e12,B_up_x1e12,total_variation_R_up_x1e12,digit_bound_up_x1e12,"
                  "exact_energy_input")
        compare(DATA/"cut_summary.csv", labels, out, write)
    else:
        assert not write


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=DATA/"cut_profile.csv")
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--direct", type=int, default=8)
    cli.add_argument("--fair", type=int, default=7)
    args = cli.parse_args()
    fair(args.fair)
    check(args.raw, args.write, args.direct)
