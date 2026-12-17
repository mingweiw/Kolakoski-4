#!/usr/bin/env python3
"""Finite graph and section checks for tail_network.md."""
import argparse
from collections import Counter
from csv import DictReader
from itertools import product

from tail_classes import ROOTS, STAY, integrate, other
from verify_complexity import DATA, compare
from verify_symmetry import CENTERS, literal


HEADER = "root,depth,orbits_per_component,components"
# D and E are the two pairs with alternating ancestry.
SKIP = {"D": 4, "E": 6}


def circuits():
    """All recurrent central-word transitions, not assuming both mates coincide."""
    graph = {}
    for n in range(1, 9):
        for digits in product("12", repeat=n):
            w = "".join(digits)
            if "111" not in w and "222" not in w:
                graph[w] = [(i, integrate(w, i)[1:-1]) for i in "12"]

    def reaches(v, w):
        seen, todo = {v}, [v]
        while todo:
            x = todo.pop()
            if x == w:
                return True
            for _, y in graph.get(x, []):
                if y not in seen:
                    seen.add(y)
                    todo.append(y)
        return False

    edges = {(w, i, v) for w in graph for i, v in graph[w] if reaches(v, w)}
    expected = set()
    for words, colors in [
        (["122", "221"], "11"),
        (["212"], "2"),
        (["1122", "1221"], "22"),
        (["2211", "1221"], "11"),
        (["11221", "12211"], "22"),
        (["11212", "21121", "21211", "12112"], "1212"),
    ]:
        expected.update(zip(words, colors, words[1:]+words[:1]))
    assert len(expected) == 13 and edges == expected
    print("recurrent central words", len({w for w, _, _ in edges}), "transitions", len(edges))


def section(w, i):
    """Formal signed word at the input digit i. No cancellation needed."""
    out = []
    for letter in w:
        if letter > 0:
            out.extend([i]*letter)
        else:
            out.extend([i-3]*(-letter))
        i = 3-i
    return out


def low_bits():
    for root in SKIP:
        u, v = ROOTS[root]
        w = list(map(int, u))+[-int(x) for x in v[::-1]]
        off = int(other(STAY[root][0]))
        current = [section(w, off)]
        for _ in range(1, SKIP[root]):
            assert all(len(x)%2 == 0 for x in current)
            current = [section(x, i) for x in current for i in (1, 2)]
        c = Counter((len(x)%2, sum(x)%2) for x in current)
        assert c == (Counter({(1, 0): 4, (1, 1): 4}) if root == "D" else
                     Counter({(a, b): 8 for a, b in product(range(2), repeat=2)}))
        print(root, "at depth", SKIP[root], dict(sorted(c.items())))


def direct_pairs():
    counts = Counter()
    with (DATA/"tail_pairs.csv").open() as src:
        for row in DictReader(src):
            colors = row["colors"]
            n = 0 if colors == "-" else len(colors)
            counts[row["root"], n] += 1
    assert sum(counts.values()) == 272
    assert sum(v for (r, d), v in counts.items() if r in SKIP) == 240
    return counts


def period_counts(inv, edge):
    # One step crosses the first edge and returns over the second.
    follow = [inv[y] for y in edge]
    marked = bytearray(len(follow))
    result = Counter()
    for start in range(len(follow)):
        if marked[start]:
            continue
        size, p = 0, start
        while not marked[p]:
            marked[p] = 1
            p = follow[p]
            size += 1
        assert p == start and (size & (size-1)) == 0
        result[size] += 1
    return result


def generators(n, g):
    levels = range(1 << n)
    first = [2*g[1+x%2][x//2] + 1-x%2 for x in levels]
    second = [2*g[1+x%2][g[1+x%2][x//2]] + 1-x%2 for x in levels]
    return (None, first, second)


def maps(words, n, g, initial, test):
    result = []
    for w in words:
        src = range(initial, 1 << n, 2)
        image = list(src)
        for a in w:
            f = g[int(a)]
            image = [f[x] for x in image]
        if test:
            assert all(literal(w, x, n)[0] == y for x, y in zip(src, image))
        # The odd lengths flip the very first color.
        assert all((y & 1) == 1-initial for y in image)
        result.append([y//2 for y in image])
    return result


def table(maximum, direct):
    pairs = direct_pairs()
    g = (None, [0], [0])
    out = [(root, 0, 2, 1) for root in SKIP]
    totals = Counter({"cubic": 3, "cycles": 2})
    for n in range(1, maximum+1):
        g = generators(n, g)
        for root, d in SKIP.items():
            a, b = maps(ROOTS[root], n, g, int(STAY[root][0])%2, n <= direct)
            inv = [0]*len(b)
            for x, y in enumerate(b):
                inv[y] = x
            assert all(inv[y] == x for x, y in enumerate(b))
            c = period_counts(inv, a)
            assert sum(k*v for k, v in c.items()) == 1 << (n-1)
            assert c[1] == pairs[root, n]
            totals["cycles"] += c[1]
            assert max(c) == 1 << max(0, (n-d+1)//2)
            if n >= d+3 and (n-d)%2:
                assert c[max(c)] == (8 if root == "D" else 16)
            out.extend((root, n, 2*s, c[s]) for s in sorted(c))
        r, a, b = maps(CENTERS, n, g, 0, n <= direct)
        for name, p, q in zip("BCA", (r, r, a), (a, b, b)):
            count = sum(x == y for x, y in zip(p, q))
            assert count == pairs[name, n], (name, count, pairs[name, n])
            totals["cubic"] += count
    assert totals == Counter({"cycles": 240, "cubic": 32})
    print("pairs agreeing on both sides", dict(totals))
    print("depth", maximum, "largest components", {r: max(s for a,n,s,_ in out if a==r)
                                                      for r in SKIP})
    return out


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extended", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    circuits()
    low_bits()
    results = table(18 if args.extended else 16, 9 if args.extended else 5)
    compare(DATA/"tail_cycles.csv", HEADER, [r for r in results if r[1] <= 16], args.write)


if __name__ == "__main__":
    main()
