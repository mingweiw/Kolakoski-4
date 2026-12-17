#!/usr/bin/env python3
"""Verify constants, the trit success test, projections and changes of sampling."""
import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, isqrt

from verify import size, table
from verify_complexity import DATA, extend
from verify_observations import word_and_integral
from verify_raw import height

Q = F(3, 2)
GUARD = 10**18


def constants():
    s = 128
    p = F(sum(comb(s, j)*2**(s-j) for j in range(7)), 3**s)
    assert p*p*Q**s < F(1, 10**6)
    y = F(3, 4)**128 * 32**6 * F(33, 32)**128
    assert y*2**8*3**4*F(4, 3)**2 < F(99, 100)**128


def sqrt_floor(x):
    return F(isqrt((x*GUARD**2).__floor__()), GUARD)


def tile(bits):
    """All offset addresses. The first trit is the least significant."""
    word = bytes(bits[:1])
    codes = [0]
    lengths = [1]
    for c in bits[1:]:
        after = []
        for code, digit in zip(codes, word):
            if digit == 1:
                after.append(3*code)
            else:
                after.extend((3*code+1, 3*code+2))
        word = extend(word, c)
        assert len(after) == len(word)
        codes = after
        lengths.append(len(after))
    return word, codes, lengths


def count_top(n, m, word, integral):
    x = list(range(m+1))
    keys = [bytes([d]) for d in word[:m]]
    paths = [[1] for _ in keys]
    for _ in range(n):
        x = [integral[i] for i in x]
        for u, (a, b) in enumerate(zip(x, x[1:])):
            keys[u] += bytes([word[a]])
            paths[u].append(b-a)
    return Counter(keys), paths


def check(n, t, word, integral):
    counts, paths = count_top(n, t, word, integral)
    # Use the last seven or more trits to test the successful-arm
    # implication also at depths too small to contain 128 trits.
    matched = [0]*size(n)
    seen = bytearray(size(n))
    root = [F(0) for _ in range(n+1)]
    total = 0
    weighted = F(0)
    mass = sum(x[n] for x in paths)
    for bits in product((1, 2), repeat=n+1):
        w, codes, lens = tile(bits)
        c = counts[bytes(bits)]
        for i, l in enumerate(lens):
            root[i] += sqrt_floor(F(l, Q**i))
        weighted += c*c*len(w)*(sqrt_floor(F(len(w), Q**n))+F(1, GUARD))
        for i, code in enumerate(codes):
            idx = 2*code+w[i]-1
            assert not seen[idx]
            seen[idx] = 1
            matched[idx] = c
            # Walk from the largest ancestor toward the mark.
            if n >= 7:
                hit = 0
                for k in range(n-1, -1, -1):
                    hit += int((code//(3**k)) % 3 == 1)
                    if hit == 7:
                        assert height(w[i:]) > k
                        total += 1
                        break
    assert all(seen) and sum(matched) == mass
    # For each shorter address, check both the exact number of
    # successful extensions and conditional Cauchy-Schwarz.
    for k in range(n-6):
        cap = sum(comb(n-k, j)*2**(n-k-j) for j in range(7, n-k+1))
        active = []
        for u in range(3**(n-k)):
            v = u
            hit = 0
            while v:
                hit += int(v % 3 == 1)
                v //= 3
            if hit >= 7:
                active.append(size(k)*u)
        assert len(active) == cap
        for z in range(size(k)):
            seq = [matched[z+shift] for shift in active]
            assert sum(seq)**2 <= cap*sum(x*x for x in seq)
    # Physical weights at each stage on exactly the same top indices.
    # The square roots here are bounded on the outside.
    y = weighted*size(n)/mass**2
    for i in range(n):
        shorter = sum(x[i] for x in paths)
        loss = sum(max(0, x[n]*2**(n-i)-x[i]*3**(n-i)) for x in paths)
        loss = F(loss, mass*2**(n-i))
        drop = (root[i]-root[n])/2**(n+1)+F(1, GUARD)
        assert loss**2 <= 8*y*drop
        tv = F(sum(abs(x[n]*shorter-x[i]*mass) for x in paths), 2*mass*shorter)
        assert tv <= loss+abs(1-Q**(n-i)*shorter/mass)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--through", type=int, default=9, choices=range(7, 13))
    stop = cli.parse_args().through
    constants()
    word, integral = word_and_integral(size(stop))
    g = table(DATA/"global.csv")
    tested = sum(check(n, g[n]["complete_driver"], word, integral) for n in range(2, stop+1))
    assert tested > 0
    print(f"Projection constants and literal addresses through {stop}, {tested} successful arms checked")
