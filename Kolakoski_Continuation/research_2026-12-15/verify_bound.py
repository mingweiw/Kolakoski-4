#!/usr/bin/env python3
"""Check all tested ranges, small complete examples, and high-level witnesses.

All inputs and comparisons involving charges are integers. Re-run the
appropriate C++ sweep to reproduce all the high-level search counts.
"""
import argparse
import csv
from functools import lru_cache
from pathlib import Path

from verify_returns import expand

DATA = Path(__file__).resolve().parent / "data"
FIELDS = ("h", "driver_depth", "q", "begin", "end", "visits", "positive",
          "max_charge", "longest", "count_by_length")


def allowed(text, depth):
    """Recompute trimmed derivatives from the entire candidate word."""
    for _ in range(depth):
        if len(text) < 2:
            return True
        pos, previous = [], 0
        for digit in text:
            if digit == previous:
                pos[-1] += 1
                if pos[-1] == 3:
                    return False
            else:
                pos.append(1)
                previous = digit
        if pos and pos[-1] == 1:
            pos.pop()
        if pos and pos[0] == 1:
            pos.pop(0)
        text = pos
    return True


def phase(code, h):
    assert 0 <= code < 2**h
    return tuple(1+((code >> j) & 1) for j in range(h))


@lru_cache(maxsize=None)
def literal(seed, colors):
    output, outgoing = expand((seed,), colors)
    return len(output), 2*output.count(2)-len(output), outgoing


def read_one(seed, colors):
    if len(colors) <= 12:
        return literal(seed, colors)
    # Expand the upper part literally. Concatenate directly expanded
    # short pieces for the last twelve levels.
    upper, out = expand((seed,), colors[:-12])
    p = colors[-12:]
    length = delta = 0
    for a in upper:
        n, d, p = literal(a, p)
        length += n
        delta += d
    return length, delta, out + p


def stack_rows(seed, colors):
    v = [seed]
    length = 1
    delta = 2*seed-3
    out = []
    for first in colors:
        row = []
        b = first
        for n in v:
            row.extend([b]*n)
            b = 3-b
        out.append(b)
        v = row
        length += len(v)
        delta += 2*v.count(2)-len(v)
    return v, tuple(out), length, delta


@lru_cache(maxsize=None)
def stack_literal(seed, colors):
    _, out, n, d = stack_rows(seed, colors)
    return n, d, out


def read_stack(seed, colors):
    if len(colors) <= 12:
        return stack_literal(seed, colors)
    upper, out, length, delta = stack_rows(seed, colors[:-12])
    p = colors[-12:]
    for a in upper:
        n, d, p = stack_literal(a, p)
        # This joining row has already been counted in the upper stack.
        length += n-1
        delta += d-(2*a-3)
    return length, delta, out + p


def witness(h, tests, q, code, word, stack=False, toll=0):
    assert word and set(word) <= {"1", "2"}
    digits = tuple(map(int, word))
    assert allowed(digits, tests)
    credit = 0
    current = phase(code, h)
    sign = 1
    for j, a in enumerate(digits):
        length, delta, current = (read_stack if stack else read_one)(a, current)
        if stack and j == 0 and delta < 0:
            sign = -1
        credit += sign*q*delta-(toll or length)
        assert credit > 0
    return credit


def direct(h, tests, q, low, high, stack=False, toll=0):
    nodes = 0
    peak = 0
    counts = []

    def search(p, credit, word, sign):
        nonlocal nodes, peak
        for a in (1, 2):
            extension = word+(a,)
            if not allowed(extension, tests):
                continue
            if word or (sign == 1 if stack else p[-1] == 1):
                nodes += 1
            n, delta, dest = (stack_literal if stack else literal)(a, p)
            new = credit+sign*q*delta-(toll or n)
            if new <= 0:
                continue
            if len(counts) == len(word):
                counts.append(0)
            counts[len(word)] += 1
            peak = max(peak, new)
            search(dest, new, extension, sign)

    for i in range(low, high):
        for b in (0, 1):
            if stack:
                search(phase(i, h), 0, (), 1-2*b)
            else:
                search(phase(i+(b << (h-1)), h), 0, (), 1)
    return nodes, peak, counts


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def run(source, samples, exact=False, stack=False):
    records = read(source)
    tolls = {int(r.get("toll", 0)) for r in records}
    assert len(tolls) == 1
    toll = tolls.pop()
    assert toll >= 0 and (toll > 0 or "toll" not in records[0])
    conditions = {tuple(map(int, (r["h"], r["driver_depth"], r["q"]))) for r in records}
    assert len(conditions) == 1
    h, tests, q = conditions.pop()
    assert 1 <= h <= 38 and 1 <= tests <= 14 and q > 0
    end = 2**(h if stack else h-1)
    frontier = peak = length = total = positive = 0
    lookup = {}
    for r in records:
        lo, hi, v, count, best, last = (int(r[k]) for k in FIELDS[3:9])
        hist = list(map(int, r["count_by_length"].split()))
        assert lo == frontier < hi <= end
        assert len(hist) == last < 8192 and sum(hist) == count
        assert all(0 < n <= 2*m for m, n in zip([hi-lo]+hist, hist))
        assert 2*(hi-lo)+count <= v <= 2*(hi-lo)+2*count
        assert best >= 0 and bool(best) == bool(count)
        if exact:
            assert direct(h, tests, q, lo, hi, stack, toll) == (v, best, hist)
        lookup[lo] = r
        peak = max(peak, best)
        length = max(length, last)
        total += v
        positive += count
        frontier = hi
    assert frontier == end

    seen, extremes = set(), set()
    for s in read(samples):
        lo = int(s["begin"])
        assert lo not in seen
        seen.add(lo)
        assert int(s.get("toll", 0)) == toll
        assert all(s[k] == lookup[lo][k] for k in FIELDS)
        for target in ("peak", "long"):
            code, text = int(s[target+"_phase"]), s[target+"_driver"]
            assert lo <= code % end < int(s["end"])
            charge = witness(h, tests, q, code, text, stack, toll)
            assert charge <= int(s["max_charge"]) and len(text) <= int(s["longest"])
            if target == "peak":
                assert charge == int(s["max_charge"])
                if charge == peak:
                    extremes.add("peak")
            else:
                assert len(text) == int(s["longest"])
                if len(text) == length:
                    extremes.add("long")
    assert extremes == {"peak", "long"}
    if exact:
        assert seen == set(lookup)
    unit = 'stack phases' if stack else 'phase pairs'
    print(f"h = {h}, top tests = {tests}, q = {q}, toll = {toll or 'length'}, {frontier} {unit}, "
          f"{total} visits, {positive} positive paths, max charge {peak}, "
          f"longest {length}, {len(seen)} of {len(records)} ranges cross-checked")
    return h, tests, q, frontier, total, positive, peak, length


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("run without python -O")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("heights", type=int, nargs="*", help="default is every bound table")
    cli.add_argument("--stack", action="store_true", help="verify the stacked searches instead")
    cli.add_argument("--charged", action="store_true", help="fixed cost per driver digit")
    args = cli.parse_args()
    prefix = "stack" if args.stack else "bound"
    if args.charged:
        prefix = "fixed_" + prefix
    heights = args.heights or sorted(int(p.stem[len(prefix):]) for p in DATA.glob(prefix+"[0-9]*.csv")
                                     if p.stem[len(prefix):].isdigit())
    assert 12 in heights or args.heights
    for height in heights:
        run(DATA / f"{prefix}{height}.csv", DATA / f"{prefix}{height}_samples.csv",
            height <= 12, args.stack)
