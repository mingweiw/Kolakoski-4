#!/usr/bin/env python3
"""Check strong bispecial counts, full smooth complexity and the exponent bounds."""
import argparse
import csv
import gzip
from array import array
from collections import Counter
from fractions import Fraction as F
from itertools import groupby
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"
SCALE = 10**15


def log_bounds(x, n=38):
    # 2 atanh((x-1)/(x+1)). Bound the discarded terms by a geometric series.
    z = (x-1)/(x+1)
    assert 0 < z < 1 and isinstance(z, F)
    s = 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    return s, s+2*z**(2*n+1)/((2*n+1)*(1-z*z))


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def compare(path, headers, records, write):
    text = "\n".join([headers]+[",".join(map(str, r)) for r in records])+"\n"
    if write:
        path.write_text(text)
    else:
        assert path.read_text() == text, path


def exponent_bounds(data, write):
    loq, hiq = log_bounds(F(3, 2))
    lo2, hi2 = log_bounds(F(2))
    dlo = int(SCALE*lo2/hiq)
    assert F(dlo, SCALE) < lo2/hiq < hi2/loq < F(dlo+1, SCALE)
    checks = [(int(r["h"]), int(r["q"])) for r in rows(data/"slope_summary.csv")]
    checks.extend((int(r["h"]), int(r["q"])) for r in rows(data/"fixed_summary.csv")
                  if r["mode"] == "final_fixed")
    reports = []
    for h, q in sorted(set(checks)):
        z = F(1, 3*q)**2
        def enough(i):
            u = F(i, SCALE)
            assert 0 < u <= 2
            error = u*(u+1)/2*z + z*z*(5-3*z)/(1-z)**2
            return u*loq-hi2 >= error
        a, b = dlo, 2*SCALE
        assert not enough(a) and enough(b)
        while b-a > 1:
            m = (a+b)//2
            if enough(m):
                b = m
            else:
                a = m
        assert enough(b) and not enough(b-1)
        reports.append((h, q, dlo, b, SCALE+dlo, SCALE+b))
        print(f"h={h} Q={q}: full smooth exponent in "
              f"[{SCALE+dlo},{SCALE+b}] / {SCALE}")
    labels = "h,q,d0_lower_x1e15,d_upper_x1e15,exponent_lower_x1e15,exponent_upper_x1e15"
    compare(data/"complexity_bounds.csv", labels, reports, write)


def extend(word, first, padded=False):
    out = bytearray()
    c = first
    if padded:
        out.append(3-c)
    for digit in word:
        out.append(c)
        if digit == 2:
            out.append(c)
        c = 3-c
    if padded:
        out.append(c)
    return bytes(out)


def literal_levels(depth):
    """Enumerate literal words independently, without a decoder or phase table."""
    bands = [[bytes([i])] for i in (1, 2)]
    bands.append([bytes([1, 2]), bytes([2, 1])])
    seed2, padded = [], []
    for h in range(depth+1):
        one, two, pad = (Counter(map(len, group)) for group in bands)
        seed2.append(two)
        padded.append(pad)
        assert len(set(bands[2])) == 2**(h+1)
        # Partition the fair-seed lengths by the initial string of singletons.
        all_seeds = Counter({1: 2})
        for j in range(1, h+1):
            all_seeds.update(seed2[j])
        assert one+two == all_seeds
        if h:
            assert sum(n*k for n, k in two.items()) == 4*3**(h-1)
        if h == depth:
            break
        bands = [[extend(w, first, i == 2) for w in group for first in (1, 2)]
                 for i, group in enumerate(bands)]
    # Checks of (4), including the uniform law at fixed seed 2.
    for power in (-2, -1, 1, 2):
        g = [sum(k*F(n)**power for n, k in row.items())/2**h
             for h, row in enumerate(seed2)]
        for j in range(3, depth+1):
            for k in range(0, depth-j+1):
                assert g[j+k] <= 5**max(-power, 0)*g[j]*g[k]
        for j, row in enumerate(padded):
            e = sum(k*F(n)**power for n, k in row.items())/2**(j+1)
            if power < 0:
                assert e <= g[j]
                if j+13 <= depth:
                    assert g[j+13] <= e
    return padded


def direct_counts(limit):
    """Extend every legal word by both digits and test its whole derivative."""
    levels = [{b""}]
    for n in range(1, limit+3):
        current = set()
        for w in levels[-1]:
            for c in (b"\x01", b"\x02"):
                v = w+c
                sizes = [sum(1 for _ in g) for _, g in groupby(v)]
                if max(sizes) > 2:
                    continue
                lo, hi = int(sizes[0] == 1), len(sizes)-int(sizes[-1] == 1)
                der = bytes(sizes[lo:hi])
                if der in levels[len(der)]:
                    current.add(v)
        levels.append(current)
    for n in range(limit+1):
        full = Counter(w[1:-1] for w in levels[n+2])
        strong = sum(k == 4 for k in full.values())
        assert full.keys() == levels[n]
        assert strong == len(levels[n+2])-2*len(levels[n+1])+len(levels[n])
        yield len(levels[n]), len(levels[n+1])-len(levels[n]), strong


def exact_cap(data, minimum):
    # Strong words are factors of two-sided smooth rows. Apply both
    # independent length-based estimates to the last known generation.
    cap = 4*minimum//3+1
    for r in rows(data/"slope_summary.csv"):
        q, c = int(r["q"]), int(r["interval_error_xq"])
        cap = max(cap, 1-((c-(3*q-1)*minimum)//(2*q)))
    return cap


def levels(data, literal):
    want = list(rows(data/"strong_levels.csv"))
    assert len(want) > literal
    exact = literal_levels(literal)
    max_len = int(want[-1]["maximum"])
    counts = array("Q", [0])*(max_len+1)
    counts[0] = 1   # Empty word
    with gzip.open(data/"strong_hist.csv.gz", "rt") as text:
        stream = csv.reader(text)
        assert next(stream) == ["j", "length", "words"]
        prev = 0
        for j, r in enumerate(want):
            assert j == int(r["j"]) and int(r["minimum"]) >= prev+2
            prev = int(r["minimum"])
            n = first = total = mass = squares = 0
            used = int(r["distinct_lengths"])
            assert used > 0
            for _ in range(used):
                i, m, k = map(int, next(stream))
                assert i == j and m > n and k > 0
                assert (j == 0 and k == 2) or (j > 0 and k % 4 == 0)
                if not n:
                    first = m
                n = m
                total += k
                mass += m*k
                squares += m*m*k
                counts[m] += k
                if j <= literal:
                    assert exact[j].pop(m) == k
            assert first == prev and n == int(r["maximum"])
            assert total == 2**(j+1) == int(r["words"])
            assert mass == int(r["mass"]) == 12*3**j-4*total
            assert squares == int(r["squares"])
            if j <= literal:
                assert not exact[j]
        assert not list(stream)
    # Every next padded length >= floor(4*l/3)+2 by the triple rule.
    cap = exact_cap(data, prev)
    if cap >= len(counts):
        counts.extend([0]*(cap+1-len(counts)))
    print(f"Generations 0..{len(want)-1} matched, literal trees through {literal}")
    return counts, cap


def check(data, direct, literal, write):
    exponent_bounds(data, write)
    hist, cap = levels(data, literal)
    assert cap >= direct >= 1
    exact = list(direct_counts(direct))
    select = set(range(129)) | {2**k for k in range(cap.bit_length())} | {cap}
    for k in range(len(str(cap))):
        select.update(i*10**k for i in range(1, 10))
    # Recurrence P(n+1)=P(n)+R(n), R(n+1)=R(n)+strong(n).
    p = right = 1
    out = []
    for n in range(cap+1):
        strong = hist[n]
        if n <= direct:
            assert exact[n] == (p, right, strong), n
        if n in select:
            out.append((n, p, right, strong))
        p, right = p+right, right+strong
    print(f"Direct derivatives and two-sided extensions through n={direct} matched")
    for n, p, right, strong in out:
        if n in (10, 100, 1000, 10**4, 10**5, 10**6, cap):
            print(f"P({n}) = {p}, right special = {right}, strong = {strong}")
    compare(data/"complexity.csv", "n,smooth,right_special,strong", out, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--direct", type=int, default=25)
    cli.add_argument("--literal", type=int, default=10)
    cli.add_argument("--data", type=Path, default=DATA)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    check(args.data, args.direct, args.literal, args.write)
