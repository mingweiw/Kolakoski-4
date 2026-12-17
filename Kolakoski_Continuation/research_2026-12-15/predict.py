#!/usr/bin/env python3
"""Streaming prediction and lossless branch records for binary smooth words.

Use 'encode' on text digits 1,2 or 'decode' on its output. Whitespace in
the digit stream is ignored. A correct prediction in a forced position
never takes a bit in the record. The printed bits use ASCII for clarity.
"""
import argparse
import sys


class Predictor:
    def __init__(self):
        # One row for each nonterminal derivative and one for its terminal.
        # type: 0 empty, 1 singleton, 2 final single, 3 final double
        # last digit, six times the conditional probability of the digit 2
        self.rows = [(0, 0, 3)]

    @property
    def p2(self):
        return self.rows[0][2]

    @property
    def prediction(self):
        return 2 if self.p2 > 3 else 1

    @property
    def height(self):
        return len(self.rows)-1

    @property
    def terminal(self):
        return self.rows[-1][0]

    def push(self, digit):
        """Expose one digit. Return the number of changed derivative rows."""
        p = self.p2
        if digit not in (1, 2) or (digit == 1 and p == 6) or (digit == 2 and p == 0):
            raise ValueError("input is not a smooth word")
        i = 0
        while True:
            kind, last, _ = self.rows[i]
            if kind == 0:
                # A singleton is more likely to be followed by its opposite.
                self.rows[i] = 1, digit, 4 if digit == 1 else 2
                break
            same = digit == last
            assert not (same and kind == 3)
            self.rows[i] = 3 if same else 2, digit, 0
            if kind == 1:
                self.rows.append((0, 0, 3))
            if not same and kind != 2:
                break
            digit = 2 if same else 1
            i += 1
        for j in range(i, -1, -1):
            kind, last, _ = self.rows[j]
            if kind < 2:
                continue
            # On a single, appending the same digit passes 2 upwards.
            # On a double only the change of digit is legal.
            prob_same = self.rows[j+1][2] if kind == 2 else 0
            self.rows[j] = kind, last, prob_same if last == 2 else 6-prob_same
        return i+1


def encode(digits):
    predictor = Predictor()
    bits = []
    length = 0
    touches = 0
    for length, digit in enumerate(digits, 1):
        if predictor.p2 not in (0, 6):
            bits.append(int(digit != predictor.prediction))
        touches += predictor.push(digit)
    h, e = predictor.height, predictor.terminal
    assert h+e <= len(bits) <= 2*h+e and sum(bits) <= h+e
    return length, bits, h, e, touches


def decode(length, bits):
    if length < 0:
        raise ValueError("negative length")
    predictor = Predictor()
    pos = 0
    for _ in range(length):
        digit = predictor.prediction
        if predictor.p2 not in (0, 6):
            if pos == len(bits) or bits[pos] not in (0, 1):
                raise ValueError("bad or incomplete record")
            if bits[pos]:
                digit = 3-digit
            pos += 1
        predictor.push(digit)
        yield digit
    if pos != len(bits):
        raise ValueError("trailing bits")


def read_digits(stream):
    while block := stream.read(65536):
        for c in block:
            if c in b" \r\n\t":
                continue
            if c not in (49, 50):
                raise ValueError("expected digits 1 and 2")
            yield c-48


def run(action, stream):
    if action == "encode":
        n, bits, height, e, work = encode(read_digits(stream))
        print(n, "".join(map(str, bits)))
        print(f"Height {height}, terminal length {e}, decisions {len(bits)}, "
              f"mistakes {sum(bits)}, rows updated {work}", file=sys.stderr)
    else:
        fields = stream.read().split()
        if not fields or len(fields) > 2:
            raise ValueError("expected length and bits")
        bits = [c-48 for c in fields[1]] if len(fields) == 2 else []
        out = bytearray()
        for digit in decode(int(fields[0]), bits):
            out.append(digit+48)
            if len(out) >= 65536:
                sys.stdout.buffer.write(out)
                out.clear()
        sys.stdout.buffer.write(out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["encode", "decode"])
    parser.add_argument("file", nargs="?", type=argparse.FileType("rb"), default=sys.stdin.buffer)
    args = parser.parse_args()
    try:
        run(args.action, args.file)
    except ValueError as error:
        parser.error(str(error))
