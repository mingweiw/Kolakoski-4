#!/usr/bin/env python3
"""Check both return distances, with literal enumeration at small heights."""
import argparse
import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from hashlib import sha256
from itertools import product
from math import factorial

from verify_complexity import DATA, extend, log_bounds
from verify_observations import word_and_integral
from verify_returns import expand


def numbers():
    lo, hi = log_bounds(F(2))
    eps = F(1, 24576)
    p = (3-eps)/(5-eps)
    j = eps**2/lo
    v = log_bounds(F(1500063, 1000000))[1]/lo
    a, gamma = F(40001, 100000), F(6, 1000000)
    assert p > F(5999967, 10000000) and v < F(585024, 1000000)
    assert a-(1-p) > gamma > 0
    assert p-j > F(59999, 100000) and p-j-v > F(1497, 100000)
    assert a*F(14999, 10000) < F(59999, 100000)
    # A rational interval for the budget 2**(0.40001*h).
    out = {}
    for h in range(1, 37):
        k = int(a*h)
        x, y = (a*h-k)*lo, (a*h-k)*hi
        assert 0 <= x <= y < 1
        l = sum(x**i/factorial(i) for i in range(14))
        u = sum(y**i/factorial(i) for i in range(14))+2*y**14/factorial(14)
        assert int(l*(1 << k)) == int(u*(1 << k))
        out[h] = int(l*(1 << k))
    print("Certified the entropy margins and all integer lag budgets through 36")
    return out


def drivers():
    text = (DATA/"lag16_driver.txt").read_bytes()
    assert sha256(text).hexdigest() == "ce8b3151ebb74dc3d41f96535436390eb58b6d3e0964e02087f13605a1da2965"
    assert text.startswith(b"22112112212112122")
    word = bytes(word_and_integral(len(text))[0])
    return {"W": word, "K": b"\1"+word, "lag16": bytes(x-48 for x in text)}


@lru_cache(None)
def short(bit, p, h):
    if not h:
        return 1, 0
    color = (p >> (h-1)) & 1
    rest = p & ((1 << (h-1))-1)
    n, rest = short(color, rest, h-1)
    if bit:
        extra, rest = short(color, rest, h-1)
        n += extra
    return n, ((1-color) << (h-1)) | rest


@lru_cache(maxsize=512)
def witness(name, h, d, p):
    assert not (p >> (h-1)) and not d % 2
    assert WORDS[name][d] == WORDS[name][0]
    w = WORDS[name][:d]
    while h > 14:
        assert not len(w) % 2
        w = extend(w, 1+(p & 1))
        p >>= 1
        h -= 1
    # The packed phase is most significant color first in this check.
    start = phase = int(format(p, "0%db" % h)[::-1], 2)
    total = 0
    for digit in w:
        n, phase = short(digit-1, phase, h)
        total += n
    assert start == phase
    return total


def direct(word, h, budget):
    found = []
    for d in range(1, budget+1):
        if word[d] != word[0]:
            continue
        for colors in product((1, 2), repeat=h):
            z, end = expand(word[:d], colors)
            if end == colors:
                p = sum((x-1) << j for j, x in enumerate(colors))
                found.append((d, len(z), p))
    lag = Counter(d for d, s, p in found)
    distance = Counter(s for d, s, p in found)
    cells = Counter((d, s) for d, s, p in found)
    mixed = sum(distance[s] > cells[d, s] for d, s, p in found)
    out = [len(found), len({p for d, s, p in found}), len(lag), len(distance), len(cells), mixed,
           min(distance, default=0), max(distance, default=0)]
    out.extend(sum(x*x for x in t.values()) for t in (lag, distance, cells))
    for fn in (lambda d,s: lag[d], lambda d,s: distance[s], lambda d,s: cells[d,s],
               lambda d,s: distance[s]-cells[d,s]):
        neg, d, s, p = min([(0,0,0,0)]+[(-fn(d,s), d, s, p) for d,s,p in found])
        out.extend((-neg, d, s, p))
    return out


def verify(records, depth, witnesses=True):
    budget = numbers()
    seen = set()
    for r in records:
        name = r["driver"]
        h, b, *values = map(int, list(r.values())[1:])
        assert (h, name) not in seen and b == budget[h]
        seen.add((h, name))
        mass, count, lags, distances, cells, mixed, low, high, *rest = values
        assert 0 <= count <= min(mass, 1 << h) and 0 <= mixed <= mass
        assert lags <= min(cells, b//2) and distances <= cells <= mass//2
        assert mass <= count*lags and not (count | mass | mixed) & 1
        assert bool(mixed) == (distances < cells) and low <= high
        if not mass:
            assert not any(values)
        q1, q2, q12 = rest[:3]
        assert min(q1, q2) >= q12 >= 2*mass and q2-q12 >= 2*mixed
        for i, (sq, bins) in enumerate([(q1, lags), (q2, distances), (q12, cells), (q2-q12, 0)]):
            at = 3+4*i
            best, d, s, p = rest[at:at+4]
            assert sq <= mass*best and best % 2 == 0
            if i < 3:
                assert sq*bins >= mass**2 and sq >= best**2
            if best:
                assert 0 < d <= b and low <= s <= high
                if witnesses:
                    assert witness(name, h, d, p) == s
            else:
                assert not (d or s or p)
        if h <= depth:
            assert values == direct(WORDS[name], h, b), (h, name)
    H = max(h for h, _ in seen)
    assert len(seen) == 3*H
    print(f"Distance and lag tables agreed through {H}, literal enumeration through {min(depth,H)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--direct", type=int, default=8)
    parser.add_argument("--sample", type=str)
    args = parser.parse_args()
    WORDS = drivers()
    with open(args.sample or DATA/"distance_fibres.csv") as f:
        verify(csv.DictReader(f), args.direct)
