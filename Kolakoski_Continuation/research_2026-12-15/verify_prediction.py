#!/usr/bin/env python3
"""Prediction, branch masses and forced chains in the smooth language."""
import argparse
import csv
import gzip
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import groupby

from verify_complexity import DATA, compare, rows

HEAD = ("n,complexity,right_special,strong,neutral,chains_at_n_plus_1,denominator,"
        "strong_mass,neutral_mass,tie_mass,skew_mass,bayes_errors")
D = 2*3**33


def tables(query):
    """Stream a sparse subset of the two bispecial histograms."""
    end = max(query)
    # Padded singleton descendants are strictly longer than the
    # corresponding padded empty descendants in a prefix coupling.
    assert end <= int(list(rows(DATA/"strong_levels.csv"))[-1]["minimum"])
    # signed difference events at l+1, classified by the first queried
    # n>l. Only the current position in the sorted query is needed.
    event = [[0]*5 for _ in query]
    exact = {n: [0]*4 for n in query}

    def record(l, c, mass, j, pos):
        if l in exact:
            exact[l][j] += c
            exact[l][j+2] += mass
        if pos < len(query):
            line = event[pos]
            line[j] += c
            line[j+2] += mass
            if j == 0:
                line[4] += c*l

    record(0, 1, D, 0, int(query[0] == 0))
    for name, t in (("strong", 0), ("single", 1)):
        with gzip.open(DATA/(name+"_hist.csv.gz"), "rt") as f:
            r = csv.reader(f)
            assert next(r) == ["j", "length", "words"]
            prev = -1
            for j, l, c in r:
                l, c = int(l), int(c)
                if j != prev:
                    pos = 0
                    unit, rem = divmod(D, (1+t)*3**(int(j)+1-t))
                    assert not rem
                    prev = j
                while pos < len(query) and query[pos] <= l:
                    pos += 1
                if l <= end:
                    record(l, c, c*unit, t, pos)
    s = z = u = v = weighted = 0
    for n, (ds, dz, du, dv, dw) in zip(query, event, strict=True):
        s += ds
        z += dz
        u += du
        v += dv
        weighted += dw
        a, b, x, y = exact[n]
        p = 1+n+s*(n-1)-weighted
        count = 1+s
        tie, skew = D-u+2*v//3, u-v
        assert v % 3 == 0 and tie >= x and skew >= y and tie+skew <= D
        assert (3*tie+2*skew) % 6 == 0
        err = (3*tie+2*skew)//6
        assert 6*err == 3*D-u
        assert 3*D <= (n+4)*(tie+skew) <= 5*D
        assert 6*D <= 5*(n+4)*err <= 10*D
        assert count <= p and a+b <= count
        yield n, p, count, a, b, 3*count-a-b, D, x, y, tie, skew, err


def derivative(v):
    bits = bytes(sum(1 for _ in g) for _, g in groupby(v))
    if max(bits) > 2:
        return None
    return bits[int(bits[0] == 1):len(bits)-int(bits[-1] == 1)]


def intrinsic(v):
    """Read the phase upwards, using the changing gap to the final cut."""
    path = []
    while len(v) > 1:
        w = derivative(v)
        left = int(v[0] != v[1])
        path.append((w, left, v[left]))
        v = w
    gap = phase = 0
    for i, (parent, l, color) in enumerate(reversed(path)):
        assert gap <= len(parent)
        phase |= ((color-1) ^ (gap % 2)) << i
        gap = l+sum(parent[:gap])
    return len(path), phase, v, gap


def direct(limit, known):
    levels = [{b"": D}, {b"\1": D//2, b"\2": D//2}]
    previous = {b"": 0}
    branches = chains = cases = 0
    cumulative = 0
    for n in range(limit+1):
        words = levels[n]
        if n:
            children = {}
            for w in words:
                for c in (1, 2):
                    child = w+bytes([c])
                    parent = derivative(child)
                    if parent is None or parent not in levels[len(parent)]:
                        continue
                    p = levels[len(parent)][parent]
                    assert p % 3 == 0
                    children[child] = p//3
            levels.append(children)
        children = levels[n+1]
        assert sum(words.values()) == sum(children.values()) == D
        r = l = tie = skew = err = strong = neutral = sm = nm = 0
        chain_start = set()
        current = {}
        for w, p in words.items():
            a, b = (children.get(w+letter, 0) for letter in (b"\1", b"\2"))
            x, y = (children.get(letter+w, 0) for letter in (b"\1", b"\2"))
            assert a+b == x+y == p
            r += bool(a*b)
            l += bool(x*y)
            if a*b:
                if a == b:
                    tie += p
                else:
                    assert max(a, b) == 2*min(a, b)
                    skew += p
                err += min(a, b)
                branches += 1
            if x*y and a*b:
                if a == b:
                    strong += 1
                    sm += p
                else:
                    neutral += 1
                    nm += p
            if a*b or x*y:
                for letter in (b"\1", b"\2"):
                    if w+letter in children:
                        chain_start.add(w+letter)
            pred = 1 if a >= b else 2
            for c in (1, 2):
                t = w+bytes([c])
                if t in children:
                    current[t] = previous[w]+(pred != c)
            cases += 1
        assert l == r
        row = n, len(words), r, strong, neutral, len(chain_start), D, sm, nm, tie, skew, err
        assert row == known[n], (row, known[n])
        groups = defaultdict(dict)
        mean = 0
        for v, p in children.items():
            h, phi, terminal, gap = intrinsic(v)
            assert p*3**h*2**len(terminal) == D
            group = groups[h, phi, terminal]
            assert gap not in group
            group[gap] = v
            assert current[v] <= h+len(terminal)
            mean += p*(4*h+3*len(terminal))
        cumulative += err
        assert mean == 6*cumulative == 6*sum(p*current[w] for w, p in children.items())
        previous = current
        assert len(groups) == len(chain_start)
        for g in groups.values():
            gaps = sorted(g, reverse=True)
            assert gaps == list(range(max(g), min(g)-1, -1))
            assert g[gaps[0]] in chain_start
            for i, j in zip(gaps, gaps[1:]):
                assert g[i][1:] == g[j][:-1]
                assert g[j] not in chain_start
        chains += len(groups)
    print(f"Literal prefixes {cases}, branch points {branches}, chains {chains}")


def main(args):
    lim = 43 if args.extended else 23
    samples = {int(x["length"]): int(x["smooth"]) for x in rows(DATA/"window_samples.csv")}
    query = sorted(set(range(129)) | {n-1 for n in samples} |
                   {n for n in samples if n <= 10**6} |
                   {668430, 920981, 920982})
    data = list(tables(query))
    known = {x[0]: x for x in data}
    for n, p in samples.items():
        before = known[n-1]
        assert before[1]+before[2] == p
    direct(lim, known)
    compare(DATA/"prediction.csv", HEAD, data, args.write)
    for n in (100, 10000, 668428, 1000000):
        row = known[n]
        print(n, "chains for next length", row[5], "n times optimal error",
              float(F(n*row[-1], D)), "n times ambiguity", float(F(n*sum(row[-3:-1]), D)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    p.add_argument("--write", action="store_true")
    main(p.parse_args())
