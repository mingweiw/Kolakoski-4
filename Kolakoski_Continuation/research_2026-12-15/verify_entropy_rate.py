#!/usr/bin/env python3
"""Finite tests of histogram alignment, coding and grouped cut records."""
import argparse
from collections import Counter
from itertools import accumulate, product

from verify_observations import word_and_integral


def translation_test(last):
    # Exhaust all histograms on a short range. The bound on the largest
    # coordinate difference includes shifts well outside that range.
    n = 0
    for f in product(range(last), repeat=5):
        s, a = sum(f), max(f)
        if not s:
            continue
        for k in range(1, 7):
            g = (0,)*k+f
            d = max(abs(x-y) for x, y in zip(f+(0,)*k, g))
            assert 6*s*d >= a*a
            # Disturb the reference by mixing with a point mass, with
            # relative weight a^2/(100 s^2). The closest translate wins.
            N = 100*s*s
            e = [x*(N-a*a) for x in f]+[a*a*s]
            ref = sum((x-y*N)**2 for x, y in zip(e, f+(0,)))
            for j in (k, -k):
                other = sum(((e[i] if 0 <= i < 6 else 0) -
                             (f[i-j]*N if 0 <= i-j < 5 else 0))**2
                            for i in range(min(0, j), max(6, j+5)))
                assert ref < other
                n += 1
    return n


def alignment(a, b):
    # Least squared error is equivalent to maximizing cross-correlation.
    val = Counter()
    for u, i in a.items():
        for v, j in b.items():
            val[v-u] += i*j
    m = max(val.values())
    return min(t for t, z in val.items() if z == m)


def records(depth, count):
    B = 2**depth
    L = 8
    # Every test interval and every reference remains in the stored word.
    end = (B*(count+2)+L)*(3**depth)//B
    word, _ = word_and_integral(2*end+2)
    tests = misses = 0
    for c in (1, 2):
        w = (bytearray([1]) if c == 1 else bytearray())+word
        s = list(accumulate(w, initial=0))
        d = [2*x-3*i for i, x in enumerate(s)]
        for group in range(count):
            g = group*B
            first, last = g, g+B+L
            cells = []
            for _ in range(depth):
                cells.append((Counter(d[first:last]), first, last))
                assert len(cells[-1][0]) and last < len(w)
                first, last = s[first], s[last]
            seen = set()
            for start in range(g, g+B):
                a, b = start, start+L
                source = bytes(w[a:b])
                record = []
                for i, (ref, low, high) in enumerate(cells):
                    assert low <= a < b <= high and source == w[a:b]
                    z = list(accumulate((2*x-3 for x in source), initial=0))
                    assert z[-1] == d[b]-d[a]
                    # Sample only relative offsets known before the integer.
                    size = 1 << max(0, (b-a).bit_length()-3)
                    offset = (11*sum(source)+i) % (b-a-size+1)
                    u = (offset+i+3) % size
                    small = Counter(z[offset:offset+size])
                    value = alignment(small, ref)
                    tests += 1
                    if value != d[a]:
                        # A correction at an interior offset decodes the integer.
                        value = d[a+offset+u]-z[offset+u]
                        assert value == d[a]
                        misses += 1
                    record.append(value)
                    source = b"".join(bytes([c if (value+j) % 2 == 0 else 3-c])*x
                                      for j, x in enumerate(source))
                    a, b = s[a], s[b]
                    assert source == w[a:b]
                seen.add(tuple(record))
            assert len(seen) == B
    return tests, misses


def vectors(depth):
    # After clearing denominators, sum of energies of successive dyadic
    # differences equals the direct energy for every pair of levels.
    n = 1 << depth
    _, s = word_and_integral(2*n+4)
    d = [2*s[i]-3*i for i in range(n)]
    per = []
    for j in range(depth+1):
        length = 1 << j
        squares = sum(z*z for i in range(0, n, length)
                      for z in Counter(d[i:i+length]).values())
        per.append(squares*(n//length))
    pairs = 0
    for j in range(depth):
        for k in range(j+1, depth+1):
            norm = 0
            for i in range(0, n, 1 << k):
                v = Counter(d[i:i+(1 << k)])
                for x in range(i, i+(1 << k), 1 << j):
                    u = Counter(d[x:x+(1 << j)])
                    norm += sum((u[a]*(n >> j)-v[a]*(n >> k))**2 << j for a in v)
            assert norm == n*(per[j]-per[k])
            pairs += 1
    return pairs


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    e = p.parse_args().extended
    print("Translation and perturbation tests", translation_test(6 if e else 4))
    print("Dyadic vector identities", vectors(10 if e else 7))
    total, corrected = records(9 if e else 6, 3)
    print(f"Distinct full integer records. {total} predictions with {corrected} corrections.")
