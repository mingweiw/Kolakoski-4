#!/usr/bin/env python3
"""Check the summable energy allocation and compare both stopping regions."""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as F
from itertools import product
from pathlib import Path

from verify_single_count import generate, image, terminal

DATA = Path(__file__).resolve().parent/"data"
HEADER = "N,sites,first_h,heights,global_num,global_den,block_num,block_den"


def D(h):
    return 2*3**h


def expand(word, c, ordinary):
    if not ordinary:
        return image(word,c,False)
    return bytes(1+((c-1+i)%2) for i,x in enumerate(word) for _ in range(x))


def pieces(key, r, ordinary):
    """Independent transport of the remaining bits to each smaller tile."""
    v = bytes(key[:1])
    for c in key[1:r+1]:
        v = expand(v,c,ordinary)
    part = [bytes([x]) for x in v]
    labels = [(x,) for x in v]
    for c in key[r+1:]:
        out = []
        for k,v in enumerate(part):
            labels[k] += (c,)
            out.append(expand(v,c,ordinary))
            if len(v)%2:
                c = 3-c
        part = out
    return list(zip(labels,part,strict=True))


def sign(v):
    return 2*v.count(2)-len(v)


def allocate(h, ordinary):
    words = {k:pieces(k,0,ordinary)[0][1] for k in product((1,2),repeat=h+1)}
    assert sum(map(len,words.values())) == D(h)
    leaves = {}
    for r in range(1,h):
        count = Counter()
        for k,w in words.items():
            row = pieces(k,r,ordinary)
            assert len(row) <= 2**r and b"".join(x for _,x in row) == w
            for label,v in row:
                assert len(label) == h-r+1 and pieces(label,0,ordinary)[0][1] == v
                count[label] += 1
            leaves[k,r] = row
        assert len(count) == 2**(h-r+1) and set(count.values()) == {3**r}

    # Exact g_i(R), used with R = 4*C*6**r. The shorter caps below
    # exercise the large-tile rules even in very small trees.
    def g(r,C):
        total = F(0)
        for k in product((1,2),repeat=h-r+1):
            v = pieces(k,0,ordinary)[0][1]
            if len(v) <= 4*C*6**r * F(3,2)**(h-r):
                total += F(sign(v)**2,len(v))
        return total/D(h-r)

    long = short = both = 0
    for cap in sorted({1,2,3,5,9,(3**h)>>h,(6*3**h)>>h}):
        C = max(F(1),F(cap*2**h,3**h))
        # For each possible label keep the maximum squared allocation
        # of any one occurrence. This dominates every empirical charge,
        # including a sample with repetitions and alignment constraints.
        peak = {}
        for key,w in words.items():
            L = len(w)
            r = 0
            while (4**(r+1))*cap <= L:
                r += 1
            assert r < h
            if ordinary:
                full = w
            else:
                full = bytes(key[:1])
                for c in key[1:]:
                    full = image(full,c,True)
                assert full.startswith(w)
            if r == 0:
                Y = [F(sign(w),L)]*L
            else:
                Y = []
                extra = size = 0
                energy = F(0)
                for _,v in leaves[key,r]:
                    t = len(v)
                    assert t <= 4*C*6**r*F(3,2)**(h-r)
                    if t >= 2*cap:
                        long += 1
                        live = t-cap+1
                        y = [F(sign(v),live)]*live + [F(0)]*(cap-1)
                        assert sum(y) == sign(v)
                        assert sum(z*z for z in y) <= F(2*sign(v)**2,t)
                    else:
                        short += 1
                        extra += sign(v)
                        size += t
                        energy += F(sign(v)**2,t)
                        y = [F(0)]*t
                    Y.extend(y)
                both += 0 < size < L
                assert size*2**(r-1) <= L and extra**2*2**(r-1) <= L*energy
                Y = [a+F(extra,L) for a in Y]
            assert len(Y) == L and max(map(abs,Y)) <= 3 and sum(Y) == sign(w)
            for i,y in enumerate(Y):
                if ordinary and i+cap > L:
                    continue
                z = full[i:i+cap]
                peak[z] = max(peak.get(z,F(0)), y*y)
        bound = g(0,C)
        for r in range(1,h):
            bound += (F(4,3**r)+F(4,2**r))*g(r,C)
        assert sum(peak.values())/D(h) <= bound
    return long, short, both


def rows(name):
    with (DATA/(name+".csv")).open() as f:
        yield from csv.DictReader(f)


def literal(N,h,cells):
    """Find each stopping time in W without using partition cut formulas."""
    cap = 6*3**h >> h
    m = D(N)
    w = generate(m+cap+3)[0]
    labels = []
    for i in range(m):
        # The derivative hierarchy only grows at its right end.
        # First attaining a singleton at depth h is the first time
        # the pair (height, terminal length) reaches (h,1).
        a,b = 0,cap
        while a+1 < b:
            j = (a+b)//2
            if terminal(w[i:i+j]) >= (h,1):
                b = j
            else:
                a = j
        z = w[i:i+b]
        assert terminal(z) == (h,1) and terminal(z[:-1]) < (h,1)
        labels.append(z)
    for k in {h,N}:
        pairs = 0
        for j in range(0,m,D(k)):
            c = Counter(labels[j:j+D(k)])
            pairs += sum(v*v for v in c.values())
        assert pairs == cells[N,h,k]


def table(stop):
    cells = {tuple(map(int,list(r.values())[:3])):int(r["pairs"])
             for r in rows("stopped_pairs")}
    # Verify no truncation, for the complete slot set as well as on the
    # first D_h sites (which include the exceptional start at zero).
    caps = {int(r["N"]):r for r in rows("capped_words") if r["scale"] == "6"}
    top = max(n for n,h,k in cells)
    result = [HEADER]
    for n in range(1,top+1):
        r = caps[n]
        assert int(r["n"]) == (6*3**n)>>n
        for k in ("sites","classes","reach_C_sites","reach_C_cells","canonical_pairs"):
            assert int(r[k]) == D(n)
        assert cells[n,n,n] == int(r["pairs"])
        lo = (n+1)//2
        width = n-lo+1
        a = b = F(0)
        for h in range(lo,n+1):
            if n <= stop:
                literal(n,h,cells)
            a += F(cells[n,h,n]*D(h), width*D(n)**2)
            b += F(cells[n,h,h], width*D(n))
        assert 1 <= a <= b
        result.append(",".join(map(str,(n,D(n),lo,width,a.numerator,a.denominator,
                                       b.numerator,b.denominator))))
    print("Last band",top,"global and aligned means",float(a),float(b),flush=True)
    return "\n".join(result)+"\n"


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    p.add_argument("--path",type=Path,default=DATA/"band_counts.csv")
    args = p.parse_args()
    text = table(7 if args.extended else 5)
    for ordinary in (False,True):
        totals = [0]*3
        for h in range(1,10 if args.extended else 7):
            got = allocate(h,ordinary)
            totals = [a+b for a,b in zip(totals,got,strict=True)]
        print("Ordinary" if ordinary else "Shifted","long, short, mixed",totals,flush=True)
        assert all(totals)
    if args.write:
        args.path.write_text(text)
    else:
        assert args.path.read_text() == text


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
