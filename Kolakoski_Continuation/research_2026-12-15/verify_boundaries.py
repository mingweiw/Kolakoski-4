#!/usr/bin/env python3
"""Checks for marked persistent boundaries and one-sided branching."""
import argparse
from itertools import product

from tail_classes import integrate, other, smooth as check_smooth


def smooth(word):
    check_smooth(word)
    return True


def edges():
    graph = {}
    for n in range(1, 6):
        for word in product("12", repeat=n):
            w = "".join(word)
            if "111" not in w and "222" not in w:
                graph[w] = [(integrate(w, c)[1:], c, other(c) if n%2 else c) for c in "12"]

    def cycle(w, v):
        seen, todo = {v}, [v]
        while todo:
            u = todo.pop()
            if u == w:
                return True
            for x, _, _ in graph.get(u, ()):
                if x not in seen:
                    todo.append(x)
                    seen.add(x)
        return False

    arcs = [(w, v, i, j) for w in graph for v, i, j in graph[w] if cycle(w, v)]
    expected = [
        ("2", "2", "2", "1"),
        ("21", "21", "2", "2"),
        ("112", "211", "1", "2"),
        ("211", "121", "1", "2"),
        ("121", "112", "2", "1"),
    ]
    assert sorted(arcs) == sorted(expected)
    return expected


def ray(colors, n, split=False):
    """Evaluate a finite part of R or P, in outermost-color-first order."""
    ans = "221"
    for c in colors[::-1]:
        ans = (c+integrate(ans, other(c)) if split else integrate(ans, c))[:n]
    return ans


def opposite(word):
    return word.translate(str.maketrans("12", "21"))


def check_cycles(arcs, r):
    prev = {v: (w, i, j) for w, v, i, j in arcs}
    for v in prev:
        a, b = "", ""
        u = v
        for _ in range(50):
            u, i, j = prev[u]
            a += i
            b += j
        # Agreement with the two constructions relative to the persistent cut.
        left = ray(opposite(b), r)
        before = ray(a, r, split=True)
        assert len(left) == r == len(before)
        assert left == (v[::-1]+before)[:r]
        right = ray(b, r)
        assert len(right) == r and smooth(left[::-1]+right)
        # Both choices of extension after the left branching ray.
        for i in "12":
            assert smooth(before[::-1]+i)
        # Read each parent back from the outward right ray.
        x = right
        for expected in b[:10]:
            assert x and x[0] == expected
            y = ""
            for t in range(len(x)-1):
                if x[t] != x[t+1]:
                    y += "2" if t and x[t-1] == x[t] else "1"
            x = y


def shared(a, b):
    return next((j for j, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))


def known(colors, split):
    """Largest forced common prefix over arbitrary deeper choices."""
    v = ""
    for c in colors[::-1]:
        first = other(c) if split else c
        y = integrate(v, first)
        v = (c if split else "")+y+(other(first) if len(v)%2 else first)
    return v


def compare_branches(h):
    total = 0
    for n in range(h+1):
        for entry in product("12", repeat=n):
            colors = "".join(entry)
            for split in (True, False):
                v = known(colors, split)
                k = len(v)+1
                x = ray(colors+"1"*10, k, split)
                y = ray(colors+"2"*10, k, split)
                assert len(x) == len(y) == k
                assert shared(x, y) == k-1 and x[:-1] == v
                if v:
                    assert smooth(v) and smooth(v+"1") and smooth(v+"2")
                    if split:
                        assert all(smooth(a+v+b) for a, b in product("12", repeat=2))
                if not split:
                    tile = "2"
                    for c in colors[::-1]:
                        tile = integrate(tile, c)
                    assert len(tile) <= k and tile[:k-1] == v[:len(tile)]
                total += 1
    return total


def main():
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--extended", action="store_true")
    args = cli.parse_args()
    arcs = edges()
    r = 8192 if args.extended else 1024
    check_cycles(arcs, r)
    print("central transitions", len(arcs), "radius", r)
    print("common-prefix tests", compare_branches(11 if args.extended else 7))


if __name__ == "__main__":
    main()
