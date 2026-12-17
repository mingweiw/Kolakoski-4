#!/usr/bin/env python3
"""Exact allocation in tile_selection.md, using only literal small prefixes."""
import argparse
import csv
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path

from verify_observations import word_and_integral

DATA = Path(__file__).resolve().parent / "data"
HEADER = ("N,k,reciprocal_scale,sites,groups,seen,flow_num,denominator,"
          "mincut_sites,mincut_capacity,equal_share_down_x1e12")


class Network:
    def __init__(self, count):
        self.links = [[] for _ in range(count)]

    def add(self, i, j, value):
        self.links[i].append([j, value, len(self.links[j])])
        self.links[j].append([i, 0, len(self.links[i])-1])

    def run(self, source, sink, total):
        result = 0
        while True:
            levels = [-1]*len(self.links)
            levels[source] = 0
            q = deque([source])
            while q:
                i = q.popleft()
                for j, avail, _ in self.links[i]:
                    if avail and levels[j] < 0:
                        levels[j] = levels[i]+1
                        q.append(j)
            if levels[sink] < 0:
                return result, levels
            pos = [0]*len(self.links)

            def send(i, need):
                if i == sink:
                    return need
                while pos[i] < len(self.links[i]):
                    e = self.links[i][pos[i]]
                    j, avail, back = e
                    if avail and levels[j] == levels[i]+1:
                        v = send(j, min(need, avail))
                        if v:
                            e[1] -= v
                            self.links[j][back][1] += v
                            return v
                    pos[i] += 1
                return 0

            while (v := send(source, total)):
                result += v


def tiles(n, k, top, mass, w, s):
    length, all_counts, blocks = {}, Counter(), Counter()
    # Traverse whole N-tiles down to their k-tile partition. A pair key
    # uses the unexpanded letter followed by the first h-1 entering colors.
    def visit(h, i, prior):
        x, key = i, w[i]-1
        for j in range(1, h+1):
            if j < h:
                key |= (1-x%2) << j
            x = s[x]
        y = i+1
        for _ in range(h):
            y = s[y]
        u = (h, key)
        assert y-x == length.setdefault(u, y-x)
        all_counts[u] += 1
        if h == k:
            blocks[prior+(u,)] += y-x
        else:
            for j in range(s[i], s[i+1]):
                visit(h-1, j, prior+(u,))

    for i in range(top):
        visit(n, i, ())
    assert sum(blocks.values()) == mass
    for h in range(k, n+1):
        assert sum(l*all_counts[u] for u, l in length.items() if u[0] == h) == mass
    return blocks, all_counts, length


def solve(n, k, r, mass, blocks, counts, length):
    # w(log m)=1 if m<=3, otherwise zero. s=1/r. All edge capacities are
    # integers after multiplication by mass*r*3**n. No approximation in flow.
    unit = r*3**n
    total = unit*mass
    cap = {u: (l*mass*3**(n-u[0]) if l*2**u[0] <= 3**(u[0]+1) else 0)
           for u, l in length.items()}
    supply = sum(cap.values())
    ids = {u: 2+len(blocks)+j for j, u in enumerate(cap)}
    net = Network(2+len(blocks)+len(cap))
    uniform = Fraction(0)
    for i, (layer, sites) in enumerate(blocks.items(), 2):
        net.add(0, i, unit*sites)
        for u in layer:
            net.add(i, ids[u], 2*total)
        budget = sum(Fraction(cap[u], counts[u]*length[u]) for u in layer)
        uniform += sites*min(unit, budget)
    for u, c in cap.items():
        net.add(ids[u], 1, c)
    optimum, levels = net.run(0, 1, total)
    cut_sites = sum(s for j, s in enumerate(blocks.values(), 2) if levels[j] >= 0)
    cut_cost = sum(c for u, c in cap.items() if levels[ids[u]] >= 0)
    assert (mass-cut_sites)*unit+cut_cost == optimum
    assert 0 <= uniform <= optimum <= min(total, supply)
    if k == n:
        assert uniform == optimum
    # Check the cut formula exhaustively on all small merged site sets.
    if len(blocks) <= 14:
        best = total
        for mask in range(1 << len(blocks)):
            chosen = set()
            loss = total
            for j, (layer, sites) in enumerate(blocks.items()):
                if (mask >> j) & 1:
                    loss -= sites*unit
                    chosen.update(layer)
            best = min(best, loss+sum(cap[u] for u in chosen))
        assert optimum == best
    return [n, k, r, mass, len(blocks), len(cap), optimum, total, cut_sites, cut_cost,
            uniform*10**12//total]


def generate(last):
    with (DATA / "global.csv").open() as fp:
        top = {int(z["N"]): z for z in csv.DictReader(fp)}
    w, s = word_and_integral(2*3**last)
    lines = [HEADER]
    for n in range(2, last+1):
        size = 2*3**n-int(top[n]["tail"])
        t = int(top[n]["complete_driver"])
        for k in range(n, max(0, n-4), -1):
            sample = tiles(n, k, t, size, w, s)
            for r in sorted({1, n-k+1}):
                out = solve(n, k, r, size, *sample)
                lines.append(",".join(map(str, out)))
                if n == last:
                    print(f"N={n} k={k} s=1/{r}: flow {out[6]/out[7]:.10f}, "
                          f"equal shares {out[-1]/10**12:.10f}")
    print(f"{len(lines)-1} flow and cut comparisons passed")
    return "\n".join(lines)+"\n"


def bounds():
    with (DATA / "lengths.csv").open() as fp:
        lengths = {int(r["N"]): int(r["max_length"]) for r in csv.DictReader(fp)}
    lengths[1] = 2
    with (DATA / "paired.csv").open() as fp:
        counts = {(int(r["N"]), int(r["h"])): r for r in csv.DictReader(fp)}
    end = min(max(lengths), max(n for n, _ in counts))
    lines = ["N,needed,last_half_down_x1e12,top4_down_x1e12,top5_down_x1e12"]
    for n in range(2, end+1):
        top = [Fraction(0)]
        for h in range(n, 0, -1):
            r = counts[n, h]
            # The same logarithmic band and equal division as in solve().
            b = (Fraction(int(r["sites"]), 3**h*int(r["max_count"]))
                 if (1 << h)*lengths[h] <= 3**(h+1) else Fraction(0))
            top.append(top[-1]+b)
        need = next((i for i, v in enumerate(top) if v >= 1), 0)
        vals = [n, need]+[top[min(n, j)]*10**12//1 for j in ((n+1)//2, 4, 5)]
        lines.append(",".join(map(str, vals)))
    print(f"Checked uniform capacity lower bounds through N={end}. Last row {lines[-1]}")
    return "\n".join(lines)+"\n"


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--through", type=int, default=10, choices=range(2, 13))
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    text = generate(args.through)
    target = DATA / "flow.csv"
    budget = bounds()
    allsites = DATA / "flow_bounds.csv"
    if args.write:
        target.write_text(text)
        allsites.write_text(budget)
    else:
        assert target.read_text().startswith(text)
        assert allsites.read_text() == budget
