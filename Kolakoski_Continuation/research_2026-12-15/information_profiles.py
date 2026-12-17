#!/usr/bin/env python3
"""Sweep every length with an exact cylinder table available.

The arrays store only the nonlinear portion of each expected positive
part. The laws are recovered from a few active levels per length.
"""
import argparse
import csv
import gzip
from array import array
from collections import Counter
from fractions import Fraction as F

from verify_complexity import DATA, compare, rows, extend


class Layer:
    """Sum (n-1-l)_+ over all words with multiplicities."""
    def __init__(self, lo, hi, bins):
        self.lo, self.hi = lo+1, hi+1
        tab = array('q', [0])*(hi-lo+1)
        count = mass = 0
        prev = lo-1
        for l, c in bins:
            assert prev < l <= hi and c > 0
            tab[l-lo] = c
            count += c
            mass += c*l
            prev = l
        assert prev == hi and tab[0] and tab[-1]
        slope = y = 0
        for i, c in enumerate(tab):
            tab[i] = y
            slope += c
            y += slope
        self.count, self.mass = count, mass
        self.tab = tab
        assert tab[-1] == hi*count-mass

    def __call__(self, n):
        if n <= self.lo:
            return 0
        if n >= self.hi:
            return (n-1)*self.count-self.mass
        return self.tab[n-self.lo]


def build(name):
    out = []
    with gzip.open(DATA/(name+"_hist.csv.gz"), "rt") as src:
        data = csv.reader(src)
        assert next(data) == ["j", "length", "words"]
        for j, rec in enumerate(rows(DATA/(name+"_levels.csv"))):
            def bins():
                for _ in range(int(rec["distinct_lengths"])):
                    i, l, c = map(int, next(data))
                    assert i == j
                    yield l, c
            layer = Layer(int(rec["minimum"]), int(rec["maximum"]), bins())
            assert layer.count == 2**(j+1) and layer.mass == int(rec["mass"])
            out.append(layer)
        assert next(data, None) is None
    return out


def prefix_order():
    a, b = [b""], [b"\1", b"\2"]
    for k in range(6):
        a = [extend(x, c, True) for x in a for c in (1, 2)]
        if k < 5:
            b = [extend(x, c, True) for x in b for c in (1, 2)]
    lo, hi = min(map(len, a))+4, max(map(len, b))+4
    assert lo < hi
    print(f"Strict comparison at levels 6 and 5 uses {lo} < {hi}", flush=True)


def census(n, start, strong, single, pow3):
    # Earlier hinges are affine. y_{start-1} and x_{start-1} in
    # normalized units have reached one, also giving the first class.
    i, a = start, strong[start](n)
    assert a == (n+3)*2**start-4*pow3[start]
    total = 1+n+(n+3)*(2**(start+1)-1)-2*(pow3[start+1]-1)
    y = 2*a-single[i](n)
    law = [(i, 1, 2*pow3[i]-y)]
    while y:
        assert i < len(single)
        b = strong[i+1](n)
        x = 2*a-y-b
        assert 0 <= x <= y <= 2*pow3[i]
        total += b
        i += 1
        z = 2*b-single[i](n) if i < len(single) else 0
        assert 0 <= z <= 2*x+y
        law.extend(((i, 0, y-x), (i, 1, 2*x+y-z)))
        a, y = b, z
    assert sum(c for _, _, c in law) == total
    denominator, d, p0, p1, exact = 2*pow3[i], 0, 0, 0, 0
    for h, e, count in law:
        assert count >= 0 and not count%2
        weight = (2-e)*pow3[i-h]
        exact += weight*count
        d += count*max(0, weight*total-denominator)
        if e:
            p1 += (2*count)<<(i-h)
        else:
            p0 += (3*count)<<(i-h)
    assert exact == denominator and p0+p1 == (n+3)<<i
    return total, (d, total*denominator), (p0, p0+p1), law


def normalized(r):
    return str(F(*r))


def smaller(x, y):
    return x[0]*y[1] < x[1]*y[0]


class Window:
    def __init__(self, j, n, d, p):
        self.j, self.start = j, n
        self.changes = [[n, d], [n, d], [n, p], [n, p]]

    def update(self, n, d, p):
        for i, r in enumerate((d, d, p, p)):
            saved = self.changes[i][1]
            if (smaller(saved, r) if i & 1 else smaller(r, saved)):
                self.changes[i] = [n, r]

    def row(self, last):
        fields = [self.j, self.start, last]
        for n, r in self.changes:
            fields.extend((n, normalized(r)))
        return fields


def main(write):
    prefix_order()
    strong = [Layer(0, 0, [(0, 1)])]+build('strong')
    single = build('single')
    assert len(strong) == len(single)+1
    cap = strong[-1].lo
    for i, c in enumerate(single):
        assert strong[i].hi <= c.hi <= strong[i+1].hi
    assert cap == 1001871
    reference = {int(r['n']): r for r in rows(DATA/"word_entropy.csv")}
    detailed = {}
    for line in rows(DATA/"cylinder_counts.csv"):
        n, h, e, k = map(int, line.values())
        detailed.setdefault(n, Counter())[h, e] = k
    assert reference.keys() == detailed.keys()
    pow3 = [3**i for i in range(len(strong)+2)]
    table, sample, exceptions = [], [], []
    band = start = prev = 0
    group = None
    for n in range(1, cap+1):
        while n >= strong[start+1].hi:
            start += 1
        total, d, p, law = census(n, start, strong, single, pow3)
        assert total > prev
        prev = total
        if 20*d[0] <= d[1]:
            exceptions.append((n, normalized(d)))
        if n in reference:
            assert total == int(reference[n]["smooth"])
            assert 1-F(*d) == F(reference[n]["overlap"])
            assert Counter({(h, e): count for h, e, count in law if count}) == detailed[n]
            for j in range(len(strong)):
                # The lower hinge in (1) under the tilted class probabilities.
                lo = sum(k*max(F(0), F(n+3)*F(2, 3)**j -
                               F(4*(n+3), 3+e)*F(2, 3)**h)*F(3+e, (n+3)*2**(h+e))
                         for h, e, k in law)
                assert lo == F(strong[j](n), pow3[j])
        if total >= pow3[band+1]:
            table.append(group.row(n-1))
            band += 1
            group = None
        assert pow3[band] <= total < pow3[band+1]
        if group is None:
            group = Window(band, n, d, p)
        else:
            group.update(n, d, p)
        # Approximately uniform sampling in log n for the optional plot.
        if n <= 512 or n%(1 << max(0, n.bit_length()-9)) == 0 or n == cap:
            sample.append((n, total, normalized(d), normalized(p)))
    table.append(group.row(cap))
    assert exceptions == [(n, '0' if n <= 6 else '4/81') for n in [1, 3, 6, 17, 27, 42]]
    compare(DATA/"information_extrema.csv",
            "j,first,last,min_tv_at,min_tv,max_tv_at,max_tv,min_empty_at,min_empty,max_empty_at,max_empty",
            table, write)
    compare(DATA/"information_samples.csv", "n,smooth,total_variation,tilted_empty", sample, write)
    print(f"All {cap} lengths, {len(reference)} detailed spectra, {len(table)} bands, {len(sample)} samples")
    for row in table[-4:]:
        print(row[0], row[1:4], float(F(row[4])), row[5], float(F(row[6])))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    main(cli.parse_args().write)
