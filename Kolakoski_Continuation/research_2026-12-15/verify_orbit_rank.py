#!/usr/bin/env python3
"""Check binary support restrictions on component subgroups."""
import argparse
from fractions import Fraction as F
from itertools import product
from functools import lru_cache
import random

from verify_probes import code, orderlog

TYPES = "PUVAB"
EXTREMAL = dict(P="UV", U="BB", V="PP", A="PP", B="AA")


def options(s):
    return {"P": ("UV", "VU"), "V": ("PP",), "A": ("PP",)}.get(
        s, ("AA", "AB", "BA", "BB"))


@lru_cache(maxsize=None)
def masks(s, h):
    if h == 1:
        return {int(s in "UV")}
    return {a | b << (1 << (h-2))
            for x, y in options(s)
            for a, b in product(masks(x, h-1), masks(y, h-1))}


def bitmask(word):
    # The code generator lists the root color as the least significant bit.
    depth = len(word).bit_length()-1
    return sum(x << int(f"{i:0{depth}b}"[::-1], 2)
               for i, x in enumerate(word))


def formula(h, mask):
    assert h >= 3
    old = [(mask >> j) & 15 for j in range(0, 1 << (h-1), 4)]
    assert set(old) <= {0, 15}
    z = [bool(x) for x in old]
    d = 0
    for t in range(4, h+1):
        left, right = z[::2], z[1::2]
        if t % 2:
            z = [x and y for x, y in zip(left, right)]
        else:
            d += sum(x and y for x, y in zip(left, right))
            z = [x or y for x, y in zip(left, right)]
    assert len(z) == 1
    return d+int(z[0]), int(z[0])


def basis(h):
    # Recursively form a basis of the whole unrestricted kernel of z,
    # followed by one vector with z = 1. Positions are in prefix order.
    if h == 3:
        return [], 15
    kernel, one = basis(h-1)
    shift = 1 << (h-2)
    result = kernel + [x << shift for x in kernel]
    both = one | one << shift
    if h % 2:
        return result, both
    return result+[both], one


def restricted_rank(h, mask):
    reduced = {}
    kernel, one = basis(h)
    assert len(kernel)+1 == orderlog(h)-orderlog(h-1)
    for x in kernel+[one]:
        x &= ~mask
        while x:
            j = x.bit_length()
            if j not in reduced:
                reduced[j] = x
                break
            x ^= reduced[j]
    return len(kernel)+1-len(reduced)


def direct(extended):
    count = 0
    for h in range(3, 8 if extended else 7):
        vectors = [(bitmask(x), b) for x, b in code(h).items()]
        for mask in set.union(*(masks(s, h) for s in TYPES)):
            d, z = formula(h, mask)
            ok = [b for x, b in vectors if not x & ~mask]
            assert len(ok) == 1 << d and max(ok) == z
            assert restricted_rank(h, mask) == d
            count += 1
    return count


def random_tests(extended):
    rng = random.Random(2371)
    count = 0
    for h in range(8, 15 if extended else 11):
        for _ in range(30 if extended else 10):
            word = rng.choice(TYPES)
            for _ in range(h-1):
                word = "".join(rng.choice(options(x)) for x in word)
            mask = int("".join(str(int(x in "UV")) for x in word[::-1]), 2)
            assert restricted_rank(h, mask) == formula(h, mask)[0]
            count += 1
    return count


def rules():
    # The conditional implications in the induction with arbitrary D choices.
    for root in TYPES:
        for left, right in options(root):
            for a in options(left):
                for b in options(right):
                    assert all((x in "UV") == (root in "VA") for x in a+b)
                    for u, v in product([False, True], repeat=2):
                        table = dict(P=False, A=True, V=True, U=u, B=v)
                        new = any(table[x] for x in a) and any(table[x] for x in b)
                        if root == "P":
                            assert not new
                        elif root in "AV":
                            assert new
                        elif new:
                            assert left == right == "B"
            if left in "AV" and right in "AV":
                assert left == right == "A"
    for x in (F(0), F(1, 3), F(2, 5)):
        weights = dict(P=x, U=x/2, V=x/2, A=x/2, B=1-5*x/2)
        assert sum(weights.values()) == 1 and min(weights.values()) >= 0
        assert F(3, 4)*x/2 + (1-3*x/2)/4 == F(1, 4)
    pi = {x: F(2 if x == "P" else 1, 6) for x in TYPES}
    assert all(pi[x] == sum(pi[y]*EXTREMAL[y].count(x)/2 for y in TYPES)
               for x in TYPES)
    old = {x: x in "VA" for x in TYPES}
    for i in range(20):
        f = sum(pi[x]*all(old[v] for v in EXTREMAL[x]) for x in TYPES)
        assert f == (F(1, 6) if i == 0 else F(1, 2))
        old = {x: all(any(old[v] for v in EXTREMAL[u]) for u in EXTREMAL[x])
               for x in TYPES}
        assert old == {x: x in "UVA" for x in TYPES}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    rules()
    print(f"{direct(args.extended)} exhaustive support tests and {random_tests(args.extended)} rank tests."
          " Extremal code bound 1/4.")
