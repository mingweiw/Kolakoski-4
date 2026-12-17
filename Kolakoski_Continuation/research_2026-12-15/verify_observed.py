#!/usr/bin/env python3
"""Check observed moments, actual errors and fair normalizations without floats."""
import argparse
from collections import Counter
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path

from verify import read, table, size
from verify_complexity import DATA, compare, extend
from verify_observations import word_and_integral

SCALE = 10**12
Q = F(3, 2)


def root(x, power):
    """Ceiling at scale 10^12 of a nonnegative rational kth root."""
    assert x >= 0
    y = x*SCALE**power
    a, b = -1, 1
    while b**power < y:
        b *= 2
    while b-a > 1:
        mid = (a+b)//2
        if mid**power < y:
            a = mid
        else:
            b = mid
    assert b**power >= y and (b == 0 or (b-1)**power < y)
    return b


def literal(n, row, word, S):
    # Reconstruct the top keys by expanding each fair word literally.
    words = [b"\1", b"\2"]
    for _ in range(1, n):
        words = [extend(w, b) for w in words for b in (1, 2)]
    fair = [extend(w, 1) for w in words]
    assert len(set(fair)) == 2**n
    data = {w: (len(w), 2*w.count(2)-len(w)) for w in fair}
    assert sum(l for l, d in data.values()) == 3**n
    assert max(l for l, d in data.values()) == row["maximum_length"]
    assert min(map(len, fair[len(fair)//2:])) == row["minimum_seed2"]
    assert max(abs(d) for l, d in data.values()) == row["peak"]
    assert sum(abs(d) for l, d in data.values()) == row["fair_absolute"]
    assert sum(d*d for l, d in data.values()) == row["fair_energy"]
    assert sum(l*l for l, d in data.values()) == row["canonical_squares"]
    energy = Counter()
    for l, d in data.values():
        energy[l] += d*d
    assert sum(((s << 30)+l-1)//l for l, s in energy.items()) == row["rounded"]

    # Group the raw runs by the literal word, after complementing when needed.
    x = list(range(row["tiles"]+1))
    for _ in range(n):
        x = [S[j] for j in x]
    assert x[-1] == row["mass"]
    c = Counter()
    flip = bytes.maketrans(b"\1\2", b"\2\1")
    for a, b in zip(x, x[1:]):
        w = bytes(word[a:b])
        c[w if w[0] == 1 else w.translate(flip)] += 1
    assert c.keys() <= data.keys()
    assert 2*word[:x[-1]].count(2)-x[-1] == row["net"]
    assert sum(z*z for z in c.values()) == row["count_squares"]
    assert sum(z*data[w][0]**2 for w, z in c.items()) == row["length_squares"]
    assert sum(z*z*data[w][0] for w, z in c.items()) == row["paired_collisions"]
    assert sum((z*data[w][0])**2 for w, z in c.items()) == row["mass_squares"]
    assert sum(z*abs(data[w][1]) for w, z in c.items()) == row["absolute"]
    assert sum(z*data[w][1]**2 for w, z in c.items()) == row["observed_energy"]

    # Check both fractional inequalities with alpha=1/2. Bound K from
    # below by individual integer square roots, avoiding a radical sum.
    den = 10**18
    k = sum((s*isqrt(((l*den**2) << n)//(3**n)))//(l*l)
            for l, s in energy.items())
    k = F(k, den*2**n)
    assert k > 0
    a = F(row["count_squares"], 4*2**n)
    g = F(row["paired_collisions"], 4*3**n)
    r = F(row["length_squares"], size(n)*Q**n)
    t = F(row["absolute"], size(n))
    assert t**7 <= a**2*r**3*k**2
    assert t**5 <= g**2*r*k**2


def check(raw, direct, write):
    obs = table(raw)
    assert 0 <= direct <= min(max(obs), 14)
    word, S = word_and_integral(size(direct))
    base = table(DATA/"global.csv")
    lengths = table(DATA/"lengths.csv")
    cert = {x["m"]: x for x in read(DATA/"phase_certificate.csv")}
    prefix = {x["N"]: x for x in read(DATA/"prefix.csv")}
    anchors = {x["N"]: x for path in DATA.glob("moments[0-9]*.csv")
               for x in read(path) if x["h"] == x["N"]}
    former = max(anchors)
    canonical = {x["h"]: x["canonical_squares"] for x in read(DATA/f"moments{former}.csv")}
    cuts = {}
    if raw.resolve() == (DATA/"observed.csv").resolve():
        import csv
        with (DATA/"cut_profile.csv").open() as f:
            for x in csv.DictReader(f):
                if x["i"] == x["N"]:
                    cuts[int(x["N"])] = int(x["count_squares"])
        assert cuts.keys() >= obs.keys()
    out = []
    v_next = None
    last_k = F(1)
    for n, x in obs.items():
        if n <= direct:
            literal(n, x, word, S)
        b, y = base[n], lengths[n]
        d = size(n)
        assert x["tiles"] == b["complete_driver"] == y["tiles"]
        assert x["mass"] == d-b["tail"] == y["sites"]
        assert x["length_squares"] == y["sum_squares"]
        assert x["maximum_length"] == y["max_length"]
        assert x["peak"] == y["max_excess"]
        assert x["canonical_squares"] == canonical[n]
        if cuts:
            assert x["count_squares"] == cuts[n]
        if n in anchors:
            z = anchors[n]
            assert x["paired_collisions"] == z["paired_collisions"]
            assert x["mass_squares"] == z["pair_squares"]
        if n in cert:
            assert x["rounded"] == cert[n]["rounded"]
            assert x["minimum_seed2"] == cert[n]["minimum_seed2"]
        tail = prefix[n]["end_sum"]-x["net"]
        assert abs(tail) <= b["tail"] and (b["tail"]-tail) % 2 == 0
        assert abs(x["net"]) <= x["absolute"] <= x["mass"]
        assert x["absolute"]**2 <= x["tiles"]*x["observed_energy"]
        assert x["observed_energy"] <= x["peak"]*x["absolute"]
        assert x["fair_absolute"]**2 <= 2**n*x["fair_energy"]
        assert x["fair_energy"] <= x["peak"]*x["fair_absolute"]
        a = F(x["count_squares"], 4*2**n)
        r = F(x["length_squares"], d*Q**n)
        g = F(x["paired_collisions"], 4*3**n)
        t = F(x["absolute"], d)
        e = F(x["mass"], d)
        v = F(x["canonical_squares"]*2**n, 9**n)
        if v_next is not None:
            assert v == v_next
        sq = F(x["fair_energy"]*2**n, 9**n)
        v_next = v+sq/9
        k = F(x["rounded"], (1 << 30)*3**n)
        k_low = k-F(x["maximum_length"], (1 << 30)*3**n)
        assert 0 < k_low < k <= last_k
        last_k = k
        assert e**2 <= a*v and e**2 <= g <= F(b["collision_numerator"], d)
        assert e**2 <= F(x["tiles"], 2**(n+1))*r
        assert t**3 <= a*r*k and t**2 <= g*k and t**2 <= a*sq
        assert max(max(-prefix[j]["min_sum"], prefix[j]["max_sum"]) for j in range(n+1)) <= x["absolute"]+2**n
        end = F(2**n, d)
        out.append((n, *(ceil(u*SCALE) for u in (a, r, g, t, k, v, v_next)),
                    root(a*r*k, 3), root(g*k, 2), root(a*sq, 2),
                    ceil((t+end)*SCALE)))
    print(f"Observed moments through {max(obs)}, literal through {direct}")
    print(out[-1])
    if cuts:
        compare(DATA/"observed_bounds.csv",
                "N,A_up,R_up,G_up,T_up,K_up,V_up,next_V_up,cube_up,square_up,"
                "fair_second_up,absolute_plus_end_up", out, write)
    else:
        assert not write


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--raw", type=Path, default=DATA/"observed.csv")
    cli.add_argument("--direct", type=int, default=8)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    check(args.raw, args.direct, args.write)
