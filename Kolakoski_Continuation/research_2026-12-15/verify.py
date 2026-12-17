#!/usr/bin/env python3
"""Check the published integer tables. Only the Python standard library is needed."""

import argparse
import csv
from array import array
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent


def size(n):
    return 2 * 3**n


def read(path):
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            yield {k: list(map(int, v.split())) if k.endswith("histogram") else int(v)
                   for k, v in row.items()
                   if k not in ("Gamma", "g", "geometric_mean", "good_fraction")}


def table(path):
    rows = list(read(path))
    assert [row["N"] for row in rows] == list(range(2, len(rows) + 2)), path
    assert rows, path
    return {r["N"]: r for r in rows}


def check_global(g):
    for n, r in g.items():
        h = r["histogram"]
        assert r["sites"] == sum(h) == sum(i * v for i, v in enumerate(h)) == size(n)
        assert r["distinct"] == size(n) - h[0]
        assert r["collision_numerator"] == sum(i * i * v for i, v in enumerate(h))
        assert r["max_n"] == len(h) - 1 and h[-1] > 0
        assert 0 <= r["tail_key"] < 2**(n + 1) and 0 <= r["tail"] < 2**n
        assert 0 < r["complete_driver"] <= size(n)


def check_aligned(a):
    for n, r in a.items():
        h = n // 2
        assert h == r["h"]
        d, b = size(h), 3**(n-h)
        assert (r["sites"], r["blocks"], r["block_size"]) == (size(n), b, d)
        assert r["threshold"] == 9**h // 8**h
        hist = r["site_histogram"]
        assert all(v >= 0 and v % i == 0 for i, v in enumerate(hist, 1))
        assert r["max_m"] == len(hist) and hist[-1] > 0
        assert sum(hist) == size(n) and sum(hist[:r["threshold"]]) == r["good_sites"]
        assert 0 <= r["min_good_per_block"] * b <= r["good_sites"] <= r["max_good_per_block"] * b <= size(n)
        assert 0 <= r["worst_index"] < b and 0 <= r["blocks_with_clip"] <= b
        assert 0 < r["complete_driver_count"] <= size(n)
        distinct = sum(v // i for i, v in enumerate(hist, 1))
        assert 0 < r["min_distinct"] * b <= distinct <= r["max_distinct"] * b <= size(n)
        collisions = sum(i * v for i, v in enumerate(hist, 1))
        assert collisions <= r["max_collision_numerator"] * b <= size(n) * r["max_m"]
        assert d * d <= r["max_collision_numerator"] * r["min_distinct"]


def check_nested(path, g):
    z = defaultdict(Counter)
    for row in read(path):
        n, k = row["N"], row["k"]
        m, l, count = row["global"], row["local"], row["addresses"]
        assert k == n // 2 and m >= 0 and l > 0 and count > 0
        assert row["sites"] == m * count and (m, l) not in z[n]
        z[n][m, l] = count
    assert z and sorted(z) == list(range(2, max(z) + 1))
    for n, c in z.items():
        hist, local = Counter(), Counter()
        for (m, l), count in c.items():
            hist[m] += count
            local[l] += count
        assert all(v % (2 * l) == 0 for l, v in local.items())  # paired complements
        assert sum(local.values()) == size(n) == sum(m * v for m, v in hist.items())
        assert [hist[i] for i in range(max(hist) + 1)] == g[n]["histogram"], n
    return z


def archived(g, a, original):
    # The archived "distinct_complete" excludes the terminal partial tile.
    expected = list(read(original / "global_counts.csv"))
    for r in expected:
        n = r["N"]
        if n not in g:
            continue
        assert r["distinct_full"] == g[n]["distinct"]
        for key in r.keys() & g[n].keys():
            assert r[key] == g[n][key], ("archive", n, key)
    print("Archived global integer fields and full histograms agree through N =", min(max(g), expected[-1]["N"]))
    expected = list(read(original / "halfdepth" / "counts.csv"))
    hist = defaultdict(Counter)
    for r in read(original / "halfdepth" / "histogram.csv"):
        assert r["site_count"] == r["m"] * r["block_address_pairs"]
        hist[r["N"]][r["m"]] = r["site_count"]
    for r in expected:
        n = r["N"]
        if n not in a:
            continue
        for key, v in r.items():
            assert a[n][key] == v, ("archive", n, key)
        assert a[n]["site_histogram"] == [hist[n][i] for i in range(1, r["max_m"] + 1)]
    print("Archived aligned integer fields and site histograms agree through even N =", min(max(a) // 2 * 2, expected[-1]["N"]))


def literal_word(end):
    # Build W and the actual one-step marked run map, completely uncompressed.
    word = bytearray([2, 2])
    parent = array("I", [0, 0])
    trit = bytearray([1, 2])
    i = 1
    while len(word) <= end:
        count = word[i]
        word.extend([2 - i % 2] * count)
        parent.extend([i] * count)
        trit.extend([0] if count == 1 else [1, 2])
        i += 1
    return word, parent, trit


def literal_tile(key, n):
    # Record the ancestor trits on *each* leaf, bottom trit least significant.
    row = [(1 + key % 2, 0)]
    for j in range(1, n + 1):
        color = 1 + ((key >> j) & 1)
        child = []
        for digit, ancestor in row:
            for t in ([0] if digit == 1 else [1, 2]):
                child.append((color, 3 * ancestor + t))
            color = 3 - color
        row = child
    return [digit - 1 + 2 * trits for digit, trits in row]


def check_prefix(path, archive, direct_max):
    rows = list(read(path))
    assert rows and [r["N"] for r in rows] == list(range(len(rows)))
    with (archive / "tiles.csv").open(newline="") as f:
        reference = {int(r["h"]): int(r["D_full"]) for r in csv.DictReader(f)}
    last = min(direct_max, len(rows) - 1)
    if last >= 0:
        word, _, _ = literal_word(size(last))
        total = 0
    for n, r in enumerate(rows):
        a, b = (size(n - 1) if n else 1), size(n)
        assert r["end"] == b and r["min_sum"] <= r["end_sum"] <= r["max_sum"]
        if n in reference:
            assert reference[n] == r["end_sum"], ("archive", n, "D_full")
        if n:
            assert r["min_sum"] <= rows[n - 1]["end_sum"] <= r["max_sum"]
        for key, index in (("end_sum", "end"), ("min_sum", "first_min"), ("max_sum", "first_max"),
                           ("min_ratio_sum", "min_ratio_at"), ("max_ratio_sum", "max_ratio_at")):
            s, j = r[key], r[index]
            assert a <= j <= b and abs(s) <= j and (s-j) % 2 == 0
            assert r["min_sum"] <= s <= r["max_sum"]
            assert r["min_ratio_sum"] * j <= s * r["min_ratio_at"]
            assert r["max_ratio_sum"] * j >= s * r["max_ratio_at"]
        if n <= last:
            if n == 0:
                total = 2 * word[0] - 3
            lo = hi = lo_rate = hi_rate = (total, a)
            for j in range(a + 1, b + 1):
                total += 2 * word[j-1] - 3
                if total < lo[0]:
                    lo = total, j
                if total > hi[0]:
                    hi = total, j
                if total * lo_rate[1] < lo_rate[0] * j:
                    lo_rate = total, j
                if total * hi_rate[1] > hi_rate[0] * j:
                    hi_rate = total, j
            assert total == r["end_sum"]
            assert lo == (r["min_sum"], r["first_min"]) and hi == (r["max_sum"], r["first_max"])
            assert lo_rate == (r["min_ratio_sum"], r["min_ratio_at"])
            assert hi_rate == (r["max_ratio_sum"], r["max_ratio_at"])
    print("Prefix extrema pass range, slope and parity checks through N =", len(rows) - 1)
    print("Signed endpoint sums match the archive through N =", min(max(reference), len(rows)-1))
    if last >= 0:
        print("All four prefix extrema and their first positions match the literal word through N =", last)


def check_types(data, g):
    profiles = table(data / "types.csv")
    witnesses = defaultdict(dict)
    with (data / "witnesses.csv").open(newline="") as f:
        for r in csv.DictReader(f):
            n, key = int(r["N"]), int(r["key"])
            seed, colors = int(r["seed"]), r["colors"]
            assert len(colors) == n and set(colors).issubset({"1", "2"}) and seed in (1, 2)
            assert key == seed - 1 + sum((int(c) - 1) << j for j, c in enumerate(colors, 1))
            assert key not in witnesses[n] and int(r["max_n"]) == g[n]["max_n"]
            # Expand by grouping alternating runs in pairs, without the phase tables.
            row = bytes([seed])
            for color in map(int, colors):
                a, b = bytes([color]), bytes([3 - color])
                row = b"".join(a * u + b * v for u, v in zip(row[::2], row[1::2] + b"\x00"))
            assert len(row) == int(r["length"])
            assert row.count(2) - row.count(1) == int(r["twos_minus_ones"])
            stop = int(r["offset_stop"])
            assert stop == (g[n]["tail"] if key == g[n]["tail_key"] and g[n]["tail"] else len(row))
            assert 0 < stop <= len(row)
            witnesses[n][key] = stop
    assert profiles.keys() == witnesses.keys()
    for n, r in profiles.items():
        hist = r["complete_histogram"]
        assert r["types"] == sum(hist) == 2**(n+1)
        assert r["present_complete"] == sum(hist[1:])
        assert sum(i * v for i, v in enumerate(hist)) == g[n]["complete_driver"]
        assert r["tail_key"] == g[n]["tail_key"] and r["tail"] == g[n]["tail"]
        assert r["max_n"] == len(hist)-1 == g[n]["max_n"]
        assert r["max_addresses"] == sum(witnesses[n].values()) == g[n]["histogram"][-1]
        assert r["witness_types"] == len(witnesses[n])
        assert hist[-1] + int(r["tail"] > 0 and r["complete_before_tail"]+1 == r["max_n"]) == len(witnesses[n])
    print("Oriented-type profiles and every maximum witness check through N =", max(profiles))


def direct(n, g, a, z):
    # The extra site at 'end' locates the terminal tile even at an exact cut.
    end, k = size(n), n // 2
    d = size(k)
    w, p, t = literal_word(end)
    counts = array("I", [0]) * end
    codes = array("I")
    starts = bytearray()
    tail = 0
    for x in range(end + 1):
        y, code, place, start = x, w[x] - 1, 2, True
        for j in range(1, n + 1):
            code += place * t[y]
            place *= 3
            start = start and t[y] != 2
            y = p[y]
            if j == k:
                starts.append(start)
                if x == end:
                    assert y == a["complete_driver_count"]
        if start:
            tail = x
        if x < end:
            codes.append(code % d)
            counts[code] += 1
        else:
            assert y == g["complete_driver"] and end - tail == g["tail"]
            assert literal_tile(g["tail_key"], n)[end - tail] == code
    hist = Counter(counts)
    assert [hist[i] for i in range(max(hist) + 1)] == g["histogram"]
    clipped = 0
    distinct, good, pairs = [], [], []
    hist.clear()
    for i in range(0, end, d):
        clipped += int(not (starts[i] and starts[i + d]))
        c = Counter(codes[i:i+d])
        distinct.append(len(c))
        good.append(sum(v for v in c.values() if v <= 9**k // 8**k))
        pairs.append(sum(v * v for v in c.values()))
        for v in c.values():
            hist[v] += v
    assert (min(good), max(good)) == (a["min_good_per_block"], a["max_good_per_block"])
    assert (min(distinct), max(distinct)) == (a["min_distinct"], a["max_distinct"])
    assert distinct.index(min(distinct)) == a["worst_index"]
    assert clipped == a["blocks_with_clip"] and max(pairs) == a["max_collision_numerator"]
    assert [hist[i] for i in range(1, max(hist) + 1)] == a["site_histogram"]
    seen = bytearray(end)
    joint = Counter()
    for key in range(2**(n + 1)):
        addresses = literal_tile(key, n)
        local = Counter(c % d for c in addresses)
        for c in addresses:
            assert not seen[c]
            seen[c] = 1
            joint[counts[c], local[c % d]] += 1
    assert all(seen) and joint == z, n


def main():
    if not __debug__:
        raise RuntimeError("verification requires Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE / "data")
    parser.add_argument("--archive", type=Path, default=HERE.parent / "entropy")
    parser.add_argument("--direct", type=int, default=12, help="maximum literal depth, default 12")
    parser.add_argument("--prefix", type=Path, help="override the prefix table path")
    args = parser.parse_args()
    g, a = table(args.data / "global.csv"), table(args.data / "aligned.csv")
    check_global(g)
    check_aligned(a)
    z = check_nested(args.data / "nested.csv", g)
    print(f"Integer identities passed for global N = 2..{max(g)}, aligned N = 2..{max(a)}, nested N = 2..{max(z)}")
    print("Every nested row marginal matches the global address histogram, including absent addresses.")
    archived(g, a, args.archive)
    check_types(args.data, g)
    check_prefix(args.prefix or args.data / "prefix.csv", args.archive, args.direct)
    last = min(max(g), max(a), max(z), args.direct)
    for n in range(2, last + 1):
        direct(n, g[n], a[n], z[n])
    if last >= 2:
        print(f"Literal word, aligned block, and full marked tile checks passed for every N = 2..{last}.")


if __name__ == "__main__":
    main()
