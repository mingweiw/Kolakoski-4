#!/usr/bin/env python3
"""Recover one more actual orientation and check both endpoints of the lag-16 records."""
import argparse
from collections import defaultdict, Counter
from pathlib import Path
import subprocess

from verify_billion import POINTS
from verify_coverage import integers
from verify_lags import DATA, compare, rows, read, size

QUERY = "ordinal,height,checkpoint,position,phase"
CUTS = "ordinal,height,position,key"
EXTRA = "first,left,right,known_bits,second_phase,equal_through,first_odd_is_known"
CEILING = "first,least,greatest,possible"


def possibilities(word, known, phase):
    """All possible matching heights given these bits and L_0,...,L_(known+1) even."""
    result = set()
    stack = [(known, phase)]
    while stack:
        z, p = stack.pop()
        assert z <= 40
        parity = size(word, z+2, p) % 2
        # The only unused color affecting this length complements the
        # preceding word, whose length is even. Check it both ways.
        assert size(word, z+2, p+(1 << z)) % 2 == parity
        if parity:
            result.add(z+2)
        else:
            stack.extend([(z+1,p), (z+1,p+(1 << z))])
    return result


def requested(cuts, points):
    at, old = 0, None
    for r in integers(cuts, POINTS):
        h, a, u, p = r
        assert h == 31
        if old is not None:
            assert old[1] < a <= old[1]+32768 and old[2] < u
        else:
            assert a == u == 0
        while at < len(points) and points[at] < a:
            assert old[1] <= points[at]
            yield points[at], *old
            at += 1
        if at == len(points):
            return
        old = r
    raise AssertionError("short checkpoints")


def main(opt):
    data = read(DATA/"lag_orbits.csv")
    endpoints = defaultdict(list)
    want = set()
    for h, b, j, p, k, s, w in data[:-1]:
        assert h == 31
        endpoints[b-16].append((p, k))
        want.update((p, b-16))
    want = sorted(want)
    source, answer = DATA/"lag_queries.csv", DATA/"lag_cuts.csv"
    if opt.cuts:
        compare(source, QUERY, requested(opt.cuts, want), opt.write)
    if opt.bin:
        with source.open("rb") as f:
            out = subprocess.check_output([str(opt.bin.resolve()), str(opt.depth), str(opt.jump),
                                           "--cuts"], stdin=f)
        if opt.write:
            answer.write_bytes(out)
        else:
            assert out == answer.read_bytes()
    queries = list(integers(source, QUERY))
    records = list(integers(answer, CUTS))
    assert [r[0] for r in queries] == want == [r[0] for r in records]
    result = {}
    last = -1
    for (p, h, t, u, phase), (q, g, v, k) in zip(queries, records):
        assert p == q and h == g == 31
        assert t % 32768 == 0 and 0 <= p-t < 32768
        assert 0 <= v-u <= 32768*589623 and v > last
        assert 0 <= phase < 2 << h and 0 <= k < 2 << h
        assert phase % 4 == 2 and ((k >> 1) & 1) == 1-p % 2
        result[p] = v, k
        last = v
    extra, ceiling = [], []
    for r in rows(DATA/"lag_extensions.csv"):
        a, z, m, done, bits = map(int, list(r.values())[1:6])
        w = bytes(map(int, r["word"][:16]))
        path = endpoints.pop(a)
        l, kl = result[a]
        u, ku = result[a+16]
        assert kl == ku and u-l == size(w, 31, bits)
        assert z == 30+len(path)
        for j, (p, k) in enumerate(path):
            v, row_key = result[p]
            assert k == row_key and k >> 1 == (bits>>j) % (1 << 31)
            if j+1 < len(path):
                assert (bits >> (31+j)) & 1 == 1-v % 2
            else:
                bits |= (1-v % 2) << z
        z += 1
        if not done:
            assert m == z+1
            if size(w, m, bits) % 2:
                done = 1
            else:
                m += 1
        extra.append((a, l, u, z, bits, m, done))
        options = {m} if done else possibilities(w, z, bits)
        assert min(options) >= m
        ceiling.append((a, min(options), max(options), " ".join(map(str, sorted(options)))))
    assert not endpoints
    compare(DATA/"lag_matches.csv", EXTRA, extra, opt.write)
    compare(DATA/"lag_ceiling.csv", CEILING, ceiling, opt.write)
    print(f"Both ends and the successive expansion cuts agree at {len(records)} indices")
    print("Tally by (matched height, first failure known)", sorted(Counter(r[-2:] for r in extra).items()))
    high = max(r[-2] for r in extra)
    print("Greatest confirmed height", high, [r for r in extra if r[-2] == high])
    for h in range(31, max(r[2] for r in ceiling)+2):
        yes = [r[0] for r in ceiling if r[1] >= h]
        maybe = [r[0] for r in ceiling if r[2] >= h]
        print(h, len(yes), len(maybe), min(yes, default=None), min(maybe, default=None))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, help="sum_queries executable")
    parser.add_argument("--cuts", type=Path, help="full height-31 replay cuts")
    parser.add_argument("--depth", type=int, default=21)
    parser.add_argument("--jump", type=int, default=17)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert not args.write or (args.cuts and args.bin)
    main(args)
