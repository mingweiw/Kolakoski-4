#!/usr/bin/env python3
"""Exhaust the unchecked colors and optionally re-expand every lag-16 trajectory."""
import argparse
import csv
import subprocess
from collections import Counter
from pathlib import Path

from lag_cuts import CUTS, CEILING, EXTRA
from verify_coverage import integers
from verify_lags import DATA, compare, rows, read, size

ANCHORS = (72981124181, 106767878830, 109471694522)
LIFT = "pass,source,previous,ordinal,position,phase"
RESULT = "first,known_bits,phase,first_odd,completions,minimum_odd_length,maximum_odd_length"


def lift(raw, write):
    """Shift the existing colors one place at each successive image cut."""
    points = {t: (u,k & ~1) for t,h,u,k in integers(DATA/"lag_cuts.csv", CUTS)}
    expected = {t: s for h,b,j,t,k,s,w in read(DATA/"lag_orbits.csv")[:-1]}
    a,b,c = ANCHORS
    path = list(ANCHORS)
    artifact = DATA/"lag_lifts.csv"
    data = list(integers(raw or artifact, LIFT))
    assert len(data) == 6
    bits = []
    for level in range(0, len(data), 3):
        triples = data[level:level+3]
        assert [x[1] for x in triples] == path
        assert triples[0][3] == path[-1]
        assert triples[0][4:] == tuple(points[path[-1]])
        for step,t,u,d,v,phase in triples:
            old, k = points[t]
            assert step == 1+level//3 and u == old and t < d < 2*t and u < v < 2*u
            if t in expected:
                assert d == expected[t]
            assert phase == ((k >> 1) & ~1) | ((1-u % 2) << 31)
            assert phase % 4 == 2*(1-d % 2)
            assert points.setdefault(d, (v,phase)) == (v,phase)
        path = [x[3] for x in triples]
        assert path[0] < path[1] < path[2]
        bits.append(1-triples[1][4] % 2)
    compare(artifact, LIFT, data, write)
    return bits


def check(stream, w, m, colors, lengths):
    command = [str(stream.resolve()), w, str(m+1), str(colors % (2 << m)), "--odd"]
    data = subprocess.check_output(command, text=True)
    literal = csv.reader(data.splitlines())
    assert next(literal) == ["level","intervening_length","entering_color","exit_color"]
    for i,(line,l) in enumerate(zip(literal, lengths, strict=True)):
        c = 1+((colors >> i) & 1)
        assert tuple(map(int,line)) == (i,l,c,3-c if i == m else c)


def main(options):
    extra = lift(options.raw, options.write)
    assert extra == [1,0]
    words = {int(r["first"]):r["word"] for r in rows(DATA/"lag_extensions.csv")}
    ends = list(integers(DATA/"lag_matches.csv", EXTRA))
    all_ceilings = list(rows(DATA/"lag_ceiling.csv"))
    assert ",".join(all_ceilings[0]) == CEILING
    assert Counter(words.values()) == {"22112112212112122":92, "22121121221121122":79}
    certified = []
    trials = 0
    for (a,left,right,z,p,through,known), r in zip(ends, all_ceilings, strict=True):
        assert a == int(r["first"])
        choices = set(map(int, r["possible"].split()))
        assert (min(choices),max(choices)) == (int(r["least"]),int(r["greatest"]))
        if len(choices)>1:
            assert a+16 == ANCHORS[1] and z == 32 and choices == {35,36,37}
            for bit in extra:
                p |= bit << z
                z += 1
        assert 0 <= p < 1 << z
        # Even the penultimate color is included here. Only the last
        # color is free, as it has no effect on the length at that level.
        span = 1 << max(0,max(choices)-1-z)
        assert span <= 16
        w = words[a][:16]
        digits = bytes(map(int,w))
        odd = []
        for i in range(span):
            bits = p | (i << z)
            lengths = []
            for h in range(max(choices)+1):
                length = size(digits,h,bits)
                lengths.append(length)
                if length % 2:
                    break
            assert length % 2 and h in choices and h >= through
            assert lengths[31] == right-left
            if known:
                assert h == through
            if options.bin:
                check(options.bin,w,h,bits,lengths)
            odd.append((h,length))
            trials += 1
        got = {m for m,l in odd}
        assert len(got) == 1
        m = next(iter(got))
        certified.append((a,z,p,m,span,min(odd)[1],max(odd)[1]))
    assert len(certified)==len(words)==171 and trials==184
    assert [a for a,z,p,m,*_ in certified if m>=36] == [16600677500,28849219048,72981124165]
    assert Counter(m for a,z,p,m,*_ in certified) == {31:94,32:37,33:24,34:7,35:6,36:3}
    compare(DATA/"lag_results.csv", RESULT, certified, options.write)
    print(f"Classified {len(certified)} of {len(words)} matches in {trials} expansions")
    for h in range(31,39):
        matches = [a for a,z,p,m,*_ in certified if m>=h]
        print(f"height {h}, count {len(matches)}, first {min(matches,default='-')}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", type=Path, help="fixed_witness for full digit checks")
    parser.add_argument("--raw", type=Path, help="output of extend_cuts")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert not args.write or (args.raw and args.bin)
    main(args)
