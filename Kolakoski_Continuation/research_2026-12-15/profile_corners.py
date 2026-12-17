#!/usr/bin/env python3
"""Check the two interval couplings against the exact raw word law."""
import argparse
import itertools
from collections import Counter
from fractions import Fraction as F

from verify_complexity import extend
from verify_renyi import direct


def coupled(digits, terminal):
    seed = bytes(digits[:terminal])
    choices = digits[terminal:]
    word = extend(seed, choices[0], True)
    left, right = (1, len(word)-1) if len(word) < 4 else (2, 2)
    marks = [0, left, right, len(word)]
    # Two nested pairs of cuts. The first pair provides left ends.
    # The second pair provides right ends.
    center = [1, 1+terminal]
    bits = [word[1]] if terminal else []
    for color in choices[1:]:
        bits.append(color if center[0] % 2 == 0 else 3-color)
        segment = extend(word[center[0]:center[1]], bits[-1], True)
        def update(v):
            return [sum(word[:i])+2*int(k >= len(v)//2) for k, i in enumerate(v)]
        marks = update(marks)
        center = update(center)
        word = extend(word, color, True)
        assert word[center[0]:center[1]] == segment
    a, b, c, d = marks
    assert 0 == a < b <= c < d == len(word)
    assert b >= center[0] and c <= center[1]
    return tuple(bits), (c-b, c-a, d-b, d-a)


def verify(k, n):
    laws = list(direct(n))
    cells = 0
    for j in range(1, k+1):
        for e in (0, 1):
            table = Counter()
            codes = set()
            for v in itertools.product((1, 2), repeat=j+e):
                seq, lengths = coupled(v, e)
                table[lengths] += 1
                heads = [v[0]]
                while seq:
                    heads.append(seq[0])
                    if len(seq) <= e:
                        break
                    seq, _ = coupled(seq, e)
                codes.add(tuple(heads))
            assert len(codes) == 2**(j+e)
            for i, law in enumerate(laws, 1):
                value = 0
                for (a, b, c, d), w in table.items():
                    tent = sum(s*max(0, i-1-l)
                               for s, l in zip((1, -1, -1, 1), (a, b, c, d)))
                    assert tent == max(0, min(i-1-a, d-i+1, b-a, c-a))
                    value += w*tent
                assert value == law[j, e], (j, e, i, value, law[j, e])
                cells += 1
    print(f"Checked {cells} class counts and both binary shift codings through {k}")


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--height', type=int, default=7)
    parser.add_argument('--words', type=int, default=36)
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('remove -O')
    verify(args.height, args.words)
