#!/usr/bin/env python3
"""Check the sequential predictor against literal smooth-prefix trees."""
import argparse
import gzip
from itertools import product

from predict import Predictor, encode, decode
from verify_prediction import D, DATA, derivative
from verify_observations import word_and_integral


def fields(v):
    stack = []
    while len(v) > 1:
        k = 3 if v[-1] == v[-2] else 2
        stack.append((k, v[-1]))
        v = derivative(v)
    stack.append((len(v), v[0] if v else 0))
    return stack


def literal(cap):
    levels = [{b"": D}, {b"\1": D//2, b"\2": D//2}]
    valid = invalid = 0
    for n in range(cap+1):
        if n:
            children = {}
            for w, p in levels[n].items():
                for x in (b"\1", b"\2"):
                    v = w+x
                    r = derivative(v)
                    if r is not None and r in levels[len(r)]:
                        children[v] = levels[len(r)][r]//3
            levels.append(children)
        seen = set()
        for w, p in levels[n].items():
            model = Predictor()
            for digit in w:
                model.push(digit)
            stack = fields(w)
            assert stack == [entry[:2] for entry in model.rows]
            assert model.p2*p == 6*levels[n+1].get(w+b"\2", 0)
            m, bits, h, e, cost = encode(w)
            assert m == n and cost <= 4*n+2*h
            assert h == model.height and e == model.terminal
            assert tuple(bits) not in seen
            seen.add(tuple(bits))
            assert bytes(decode(n, bits)) == w
            valid += 1
            for x in (1, 2):
                if w+bytes([x]) in levels[n+1]:
                    continue
                try:
                    model.push(x)
                except ValueError:
                    invalid += 1
                else:
                    raise AssertionError("illegal continuation accepted")
    print(f"All {valid} records decode, {invalid} impossible next digits rejected")


def ternary(depth):
    # Balanced decisions are coded here as correctness, in the predictor's
    # own orientation. The two longer outcomes finish the tie in that level.
    checks = 0
    levels = set()
    for initial in (0, 1):
        for symbols in product((0, 1, 2), repeat=depth):
            code = [initial]
            for j in symbols:
                code.extend(((1,), (0, 0), (0, 1))[j])
            p = Predictor()
            i = 0
            cost = 0
            while i < len(code):
                d = p.prediction
                if p.p2 not in (0, 6):
                    if code[i]:
                        d = 3-d
                    i += 1
                cost += p.push(d)
            assert p.height == depth and p.terminal == 1
            assert sum(code) == initial+depth-symbols.count(1)
            assert cost > 0
            key = tuple(code)
            assert key not in levels
            levels.add(key)
            checks += 1
    assert checks == 2*3**depth
    print(f"Checked {checks} complete choice histories at height {depth}")


def long_tests(extended):
    cap = 1000000 if extended else 10000
    w = bytes(word_and_integral(cap+1)[0][:cap])
    for i, v in enumerate((w, b"\1"+w[:-1], w[1:])):
        n, bits, h, e, visits = encode(v)
        if not i:
            assert bits == [1]*(h+e)
        assert visits <= 4*n+2*h and bytes(decode(n, bits)) == v
    if extended:
        for name, rec in (("million", "0100010001111000000100001011101100011000010110011"),
                          ("repeated_million", "1010100000001010100010100000000000001000001010101000000010001")):
            w = bytes(c-48 for c in gzip.decompress((DATA/(name+".txt.gz")).read_bytes()))
            assert len(w) == 10**6
            code = list(map(int, rec))
            assert encode(w)[1] == code and bytes(decode(len(w), code)) == w
            print(name, len(w), len(code), sum(code))
    for n, bits in ((0, [1]), (-1, []), (1, [2]), (1, []), (1, [0, 1])):
        try:
            list(decode(n, bits))
        except ValueError:
            continue
        raise AssertionError("invalid record accepted")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    literal(31 if args.extended else 18)
    ternary(8 if args.extended else 5)
    long_tests(args.extended)
