#!/usr/bin/env python3
"""Classify bilateral smooth rows agreeing on both tails, allowing separate shifts."""
import argparse
from collections import Counter
from itertools import groupby, product, combinations
from verify_complexity import DATA, compare
from verify_observations import word_and_integral

HEADER = ("id,root,colors,center_a,center_b,length_a,length_b,lag,"
          "hamming,last_40_left,first_40_right")
TRIPLES = "colors,short,middle,last,lag"
ROOTS = {
    "A": ("122", "221"), "B": ("212", "11221"), "C": ("212", "12211"),
    "D": ("11212", "21211"), "E": ("12112", "21121")
}
# The child orientation takes the value given here to stay in the recurrent set.
STAY = {"A": ("1", "A"), "B": ("2", "C"), "C": ("2", "B"),
        "D": ("1", "E"), "E": ("2", "D")}


def other(i):
    return "2" if i == "1" else "1"


def integrate(w, i):
    colors = i+other(i)
    return "".join(colors[j%2]*int(a) for j, a in enumerate(w))


def size(w):
    return -1 if w.startswith("~") else len(w)


def cut(w, i):
    assert w and size(w) > 0
    v = integrate(w, i)
    return v[1:-1] if len(v) > 1 else "~"+i


def pair(a, b):
    return tuple(sorted([a, b], key=lambda v: (size(v), v)))


def step(p, i):
    a, b = p
    assert (size(a)-size(b))%2 == 0
    return pair(cut(a, i), cut(b, i))


def recurrent():
    """An independent paired graph search uses no single-word cycle table."""
    words = [''.join(w) for n in range(1, 9) for w in product("12", repeat=n)]
    words = [w for w in words if "111" not in w and "222" not in w]
    states = {pair(a, b) for a, b in combinations(words, 2)
              if a[0] != b[0] and a[-1] != b[-1] and len(a+b)%2 == 0}
    graph = {p: {i: step(p, i) for i in "12"} for p in states}
    # Every persistent pair can be reached from arbitrarily high ancestors.
    live = set(states)
    while True:
        new = live.intersection(v for u in live for v in graph[u].values())
        if new == live:
            break
        live = new
    # A finite exit may still be live. Delete vertices with no continuing path.
    while True:
        new = {u for u in live if any(v in live for v in graph[u].values())}
        if new == live:
            break
        live = new
    assert live == set(ROOTS.values())
    assert {(p, i, v) for p in live for i, v in graph[p].items() if v in live} == {
        (ROOTS[r], i, ROOTS[q]) for r, (i, q) in STAY.items()}
    print(f"Paired graph, {len(states)} initial states, {len(live)} persistent states")


def all_pairs():
    queue = [(r, "", p) for r, p in ROOTS.items()]
    for r, colors, p in queue:
        yield r, colors, p
        if (size(p[0])-size(p[1]))%2:
            continue
        for i in "12":
            v = step(p, i)
            if v in ROOTS.values():
                assert not colors and STAY[r][0] == i
                continue
            assert len(colors) < 10
            queue.append((r, colors+i, v))


def triples():
    todo = [("", ("212", "11221", "12211"))]
    for colors, words in todo:
        yield colors, words
        if len({size(w)%2 for w in words}) > 1:
            continue
        for i in ("12" if colors else "1"):
            assert len(colors) < 3
            todo.append((colors+i, tuple(cut(w, i) for w in words)))


def tails(n):
    w = bytes(word_and_integral(n+3)[0]).translate(bytes.maketrans(b"\1\2", b"12"))
    q = w[1:].decode()[:n]
    assert q == ("2"+integrate(q, "1"))[:n]
    x = y = ""
    while min(len(x), len(y)) < n:
        x, y = "1"+integrate(y, "2"), "2"+integrate(x, "1")
    assert x[:n] == ("1"+integrate(y, "2"))[:n]
    assert y[:n] == ("2"+integrate(x, "1"))[:n]
    return {"A": ("1"+q)[:n], "B": q, "C": q, "D": y[:n], "E": x[:n]}


def expand_literal(words, ray, colors):
    """Full centered frames, preserving the original order of both rows."""
    n = len(ray)
    assert n%2 == 0
    frames = [ray[::-1]+w+ray for w in words]
    for i in colors:
        # n sites of context to the left. Trim the two copies of the
        # outermost exposed symbol as part of the new shared rays.
        nxt = []
        for f in frames:
            out = integrate(f, i)
            start = sum(map(int, f[:n]))+1
            end = len(out)-sum(map(int, f[-n:]))-1
            assert start >= n and end <= len(out)-n
            nxt.append(out[start-n:end+n])
        frames = nxt
    return frames


def check_frames(frames, n):
    left = frames[0][:n]
    right = frames[0][-n:]
    assert all(f[:n] == left and f[-n:] == right for f in frames)
    assert len({f[n] for f in frames}) == 2
    assert len({f[-n-1] for f in frames}) == 2
    centers = []
    for f in frames:
        assert len(f) >= 2*n-1
        centers.append(f[n:-n] if len(f) >= 2*n else "~"+f[n-1])
    return left, right, centers


def fingerprint(a, b, n):
    """Use literal agreements to locate both tightened cuts afresh."""
    l = next(i for i, (c, d) in enumerate(zip(a, b)) if c != d)
    r = next(i for i, (c, d) in enumerate(zip(a[::-1], b[::-1])) if c != d)
    assert l >= n and r >= n
    return pair(a[l-n:len(a)-r+n], b[l-n:len(b)-r+n])


def smooth(w):
    while len(w) > 1:
        r = [len(list(g)) for _, g in groupby(w)]
        assert max(r) <= 2
        w = ''.join(map(str, r[r[0] == 1:len(r)-(r[-1] == 1)]))


def census(n, write, literal):
    recurrent()
    ends = tails(n)
    result, seen = [], {}
    for j, (root, path, (a, b)) in enumerate(all_pairs(), 1):
        frames = expand_literal(ROOTS[root], ends[root], path)
        left, right, mid = check_frames(frames, n)
        assert pair(*mid) == (a, b)
        key = fingerprint(*frames, 40)
        assert key not in seen
        seen[key] = j
        if literal:
            for row in frames:
                smooth(row)
        lag = size(b)-size(a)
        ham = sum(x != y for x, y in zip(a, b)) if lag == 0 else ""
        result.append((j, root, path or "-", a, b, size(a), size(b), lag, ham,
                       left[-40:], right[:40]))
    assert Counter(r[7] for r in result) == {0:128, 1:128, 2:4, 4:4, 5:4, 7:4}
    same = [r for r in result if r[7] == 0]
    assert max(r[6] for r in same) == 25 and max(r[8] for r in same) == 9
    assert max(r[6] for r in result) == 36
    assert sum(r[8] == 1 for r in same) == 4
    assert Counter(len(r[2].strip("-")) for r in result) == dict(enumerate(
        (5, 5, 10, 20, 24, 16, 32, 32, 32, 64, 32)))
    compare(DATA/"tail_pairs.csv", HEADER, result, write)
    triple_rows, ids = [], set()
    for path, triple in triples():
        frames = expand_literal(("212", "11221", "12211"), ends["B"], path)
        _, _, mid = check_frames(frames, n)
        assert tuple(mid) == triple
        assert size(mid[1]) == size(mid[2]) > size(mid[0])
        for a, b in combinations(frames, 2):
            index = seen[fingerprint(a, b, 40)]
            assert index not in ids
            ids.add(index)
        triple_rows.append((path or "-", *triple, size(mid[1])-size(mid[0])))
    assert len(triple_rows) == 8 and len(ids) == 24
    assert Counter(r[-1] for r in triple_rows) == {2:2, 4:2, 5:2, 7:2}
    compare(DATA/"tail_triples.csv", TRIPLES, triple_rows, write)
    print(f"{len(result)} pairs of orbits, {len(same)} equal-shift, {len(ids)} in triples")
    print(f"{len(result)-len(ids)} two-element classes, {len(triple_rows)} triples")


def display(index, n):
    pairs = list(all_pairs())
    if not 1 <= index <= len(pairs):
        raise SystemExit(f"Use --pair from 1 through {len(pairs)}")
    root, path, p = pairs[index-1]
    ends = tails(n)
    frames = expand_literal(ROOTS[root], ends[root], path)
    left, right, mid = check_frames(frames, n)
    assert pair(*mid) == p
    print(f"Pair {index}, central lengths {size(p[0])} and {size(p[1])}")
    print("An overlap of one site is shown as ~ followed by the common digit.")
    for x in p:
        print(f"{left} [{x}] {right}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--literal", action="store_true", help="differentiate all literal windows")
    parser.add_argument("--pair", type=int, help="print both rows for the indicated pair number")
    parser.add_argument("--radius", type=int, help="number of sites of flank on each side")
    args = parser.parse_args()
    radius = args.radius or (40 if args.pair is not None else 160)
    if radius < 40 or radius%2:
        parser.error("use an even --radius of at least 40")
    if args.pair is None:
        census(radius, args.write, args.literal)
    else:
        display(args.pair, radius)
