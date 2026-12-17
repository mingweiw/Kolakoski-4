#!/usr/bin/env python3
"""Direct expansion and prefix sums along forward and trimmed cuts."""
from bisect import bisect_right


class Sums:
    """Raw W digits with block ranks. The index offset within W is zero."""
    BLOCK = 4096

    def __init__(self):
        self.letters = bytearray(b"\2\2\1\1")
        self.driver = 2
        self.rank = [0]
        self.even = bytes.maketrans(b"\1\2", b"\0\2")
        self.odd = bytes.maketrans(b"\1\2", b"\0\1")

    def generate(self, n):
        # Read even numbers of parent runs from the digits already known.
        w = self.letters
        while len(w) < n:
            i = self.driver
            m = min((len(w)-i)//2, 1 << 17)
            assert m
            step = bytearray(b"\2\0\1\0"*m)
            step[1::4] = w[i:i+2*m:2].translate(self.even)
            step[3::4] = w[i+1:i+2*m:2].translate(self.odd)
            self.driver += 2*m
            w.extend(step.translate(None, b"\0"))
        b = self.BLOCK
        for j in range(len(self.rank)*b, len(w)+1, b):
            self.rank.append(self.rank[-1]+w.count(2, j-b, j))

    def __call__(self, n):
        assert n >= 0
        if n > len(self.letters):
            self.generate(n)
        block = n//self.BLOCK
        return n+self.rank[block]+self.letters.count(2, self.BLOCK*block, n)

    def cascade(self, n, h, delta=0):
        for _ in range(h):
            n = self(n)+delta
        return n

    def key(self, t, h):
        """Seed bit and h bits of entering colors, least significant first."""
        self.generate(t+1)
        key = self.letters[t]-1
        for i in range(1, h+1):
            key |= (1-t%2) << i
            t = self(t)
        return key, t

    def thresholds(self, height):
        c, r = [2], [3]
        for _ in range(height):
            c.append(self(c[-1])-1)
            r.append(self(r[-1])+1)
        return c, r

    def force(self, a):
        """First exclusive endpoint ensuring forced agreement back to index 1."""
        if a < 2:
            raise ValueError("Start at 2 or later")
        c, r = [2], [3]
        while c[-1] <= a:
            c.append(self(c[-1])-1)
            r.append(self(r[-1])+1)
        return r[bisect_right(c, a)-1]+1
