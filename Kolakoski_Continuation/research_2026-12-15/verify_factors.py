#!/usr/bin/env python3
"""Test the two reductions using literal words, including unvisited cylinders."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCORES = ("parity", "excess", "deficit")
FIELDS = ("n", "h", "code", "seed", "shift", "d", "value")


def driver(length):
    w = bytearray(b"22")
    i = 1
    while len(w) < length:
        w.extend(bytes([50-(i & 1)])*(w[i]-48))
        i += 1
    return w.decode()


def derivative(x):
    a, u = 0, []
    while a < len(x):
        b = a+1
        while b < len(x) and x[b] == x[a]:
            b += 1
        if b-a > 2:
            raise ValueError("triple")
        if b-a == 2 or (a and b < len(x)):
            u.append(str(b-a))
        a = b
    return "".join(u)


def denominator(x):
    d = 1
    while len(x) > 1:
        x = derivative(x)
        d *= 3
    return d*(1+len(x))


def lift(x, b, pad=True):
    a = [str(b+1)] if pad else []
    color = 2-b
    for c in x:
        a.append(str(color)*int(c))
        color = 3-color
    a.append(str(color))
    return "".join(a)


def pattern(kind, h, code, seed, shift):
    assert h >= 0 and 0 <= code < 2**h and seed in range(4)
    if seed == 3:
        assert code == 0 and h > 0 and not shift
        x = "2"
        for _ in range(h):
            x = lift(x, 0, False)
        return ("1" if kind == "K" else "")+x
    x = str(seed) if seed else ""
    for j in range(h):
        x = lift(x, (code >> j) & 1)
    assert 0 <= shift < len(x)
    return x[shift:]


def score(name, n, d, value):
    if not n:
        return Fraction(1)
    if name == "parity":
        return Fraction(value*value*d, d+n)
    return Fraction((value*d-n)**2, d*(d+n))


def read(path):
    data, patterns = {}, {}
    with path.open() as stream:
        for row in csv.DictReader(stream):
            kind, name, k = row["word"], row["score"], int(row["k"])
            assert kind in ("W", "K") and name in SCORES
            n, h, c, t, r, d, v = (int(row[f]) for f in FIELDS)
            assert 0 <= n <= 2**k and 0 < d
            if n:
                key = (kind, h, c, t, r)
                if key not in patterns:
                    patterns[key] = pattern(*key)
                x = patterns[key]
                assert denominator(x) == d == (1+bool(t))*3**h
                assert r == 0 or name == "deficit"
                assert -n <= v <= n
                if name != "parity":
                    assert v >= 0 and (v*d > n) == (name == "excess")
            else:
                assert (h, c, t, r, d, v) == (0, 0, 0, 0, 1, 0)
            s = score(name, n, d, v)
            assert s >= 1
            ident = (kind, name, k)
            assert ident not in data
            data[ident] = (s, n, d, v)
    bound = max(k for a, b, k in data)
    assert len(data) == 6*(bound+1)
    for kind in ("W", "K"):
        for name in SCORES:
            for k in range(1, bound+1):
                old, new = (data[kind, name, a] for a in (k-1, k))
                assert new == old or new[0] > old[0] and new[1] > 2**(k-1)
    return data, bound, patterns


def exhaustive(kind, k, data):
    """All smooth extensions. Stop only with at most one site and d>=X."""
    X = 2**k
    raw = ("1" if kind == "K" else "")+driver(X+2**(k+2))
    best = {s: (Fraction(1), 0) for s in SCORES}

    def offer(name, n, d, v):
        z = score(name, n, d, v)
        if z > best[name][0] or z == best[name][0] and n < best[name][1]:
            best[name] = (z, n)

    frontier = [("", list(range(X)))]
    visited = 0
    while frontier:
        new = []
        for u, hits in frontier:
            for a in "12":
                x = u+a
                try:
                    d = denominator(x)
                except ValueError:
                    continue
                visited += 1
                occ = [i for i in hits if raw[i+len(u)] == a]
                # Any child can only lose starts and probability.
                if len(occ) <= 1 and d >= X:
                    continue
                c = s = 0
                for j in occ:
                    if d*c < j:
                        offer("deficit", j, d, c)
                    c += 1
                    s += (-1)**j
                    if d*c > j+1:
                        offer("excess", j+1, d, c)
                    if abs(s) > 1:
                        offer("parity", j+1, d, s)
                if d*c < X:
                    offer("deficit", X, d, c)
                new.append((x, occ))
        frontier = new
    for s in SCORES:
        assert best[s] == data[kind, s, k][:2], (kind, s, k, best[s], data[kind, s, k])
    return visited


def completion_checks(depth):
    """Build the full bispecial tree and test every equal-mass offset."""
    raw = driver(2**(depth+6))
    level = [("", "", None), ("1", "1", None), ("2", "2", 0)]
    tests = 0
    for h in range(depth+1):
        new = []
        for w, J, exc in level:
            if w:
                d = denominator(w)
                r = len(J)-1
                assert w.startswith(J) and denominator(w[r:]) == d
                assert denominator(w[r+1:]) < d
                assert w.find(w[r:]) == r
                assert (w[r:] == raw[:len(w)-r]) == (exc is not None)
                if exc is not None:
                    assert r == exc
                for x in "12":
                    denominator(x+w)
                    denominator(w+x)
                tests += 1
            if h == depth:
                continue
            for b in range(2):
                B = lift(w, b)
                state = b+1
                out = []
                for a in J:
                    out.append(str(state))
                    state = 3-state
                    if a == "2":
                        out.append(str(state))
                prefix = "".join(out) if w else B[0]
                a = None
                if exc is not None and b == exc % 2:
                    a = 1+sum(map(int, w[:exc]))
                new.append((B, prefix, a))
        level = new
    return tests


def check_starts(path, table, patterns, limit):
    """Audit each distinct witness and directly rematch the small records."""
    with table.open() as stream:
        wanted = {}
        for row in csv.DictReader(stream):
            if int(row["n"]):
                row.pop("k")
                wanted[row["word"], row["score"], row["n"]] = row
    raw = driver(limit+max(map(len, patterns.values())))
    total = matched = 0
    with path.open() as stream:
        for row in csv.DictReader(stream):
            kind, name = row["word"], row["score"]
            for f, v in wanted.pop((kind, name, row["n"])).items():
                assert row[f] == v
            n, h, c, t, r, d, v = (int(row[f]) for f in FIELDS)
            x = patterns[kind, h, c, t, r]
            g, l, a, b, z = (int(row[f]) for f in ("visits", "signed", "first", "last", "sum_mod64"))
            assert len(x) == int(row["length"]) and 0 <= g <= n and abs(l) <= g
            assert (g-l) % 2 == 0 and 0 <= a <= b < n and 0 <= z < 2**64
            assert v == (l if name == "parity" else g)
            if name != "deficit":
                assert b+1 == n
            listed = [] if row["starts"] == "-" else list(map(int, row["starts"].split()))
            assert len(listed) == (g if g <= 32 else 0)
            if listed:
                assert sorted(set(listed)) == listed and (a, b) == (listed[0], listed[-1])
                assert sum((-1)**u for u in listed) == l and sum(listed) % 2**64 == z
            if n <= limit:
                w = ("1" if kind == "K" else "")+raw[:n+len(x)]
                starts = []
                p = w.find(x)
                while 0 <= p < n:
                    starts.append(p)
                    p = w.find(x, p+1)
                assert len(starts) == g and sum((-1)**p for p in starts) == l
                assert sum(starts) % 2**64 == z
                if starts:
                    assert (starts[0], starts[-1]) == (a, b)
                if g <= 32:
                    assert listed == starts
                matched += 1
            total += 1
    assert not wanted
    print(f"{total} distinct extrema, {matched} directly rematched in Python")


def lifted_pair(path,patterns,binary=None):
    # At 2^34 one witness is exactly the next padded lift of the other.
    from hashlib import sha256
    from subprocess import run
    with path.open() as stream:
        table = list(csv.DictReader(stream))
    new = {(r["word"],r["score"],int(r["n"])):r for r in table}
    a = new["W","parity",4535907956]
    b = new["W","excess",6803861006]
    def string(r):
        k = (r["word"],)+tuple(int(r[f]) for f in ("h","code","seed","shift"))
        return patterns[k]
    x,y = string(a),string(b)
    assert len(x) == 9149 and len(y) == 13725 and y == lift(x,1)
    assert int(b["code"]) == int(a["code"])+2**19
    left,right = (list(map(int,r["starts"].split())) for r in (a,b))
    assert len(left) == len(right) == 14 and all(j%2 for j in left)
    assert left[0] == 62045249 and right[0] == 93067620
    for v in (x,y):
        print("Literal word",len(v),"SHA-256",sha256(v.encode()).hexdigest())
    if not binary:
        return
    queries = [("sum "+str(u),str(v+1)) for u,v in zip(left,right)]
    for r in table:
        if not int(r["visits"]):
            continue
        q = string(r)
        starts = (list(map(int,r["starts"].split())) if r["starts"] != "-"
                  else [int(r["first"]),int(r["last"])])
        for j in starts:
            v = q
            if r["word"] == "K":
                if j==0:
                    assert v[0]=="1"
                    v = v[1:]
                else:
                    j -= 1
            if v:
                queries.append((f"digits {j} {len(v)}",v))
    unique = dict(queries)
    assert all(unique[q] == z for q,z in queries)
    result = run([binary,"--data",HERE/"data"/"word_index.bin","--depth","18","batch"],
                 input="".join(q+"\n" for q in unique),capture_output=True,
                 text=True,check=True)
    assert result.stdout.splitlines()==list(unique.values())
    print("Index queries including all 14 lifts",len(unique))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=HERE/"data/factor_scores.csv")
    parser.add_argument("--starts", type=Path, default=HERE/"data/factor_starts.csv")
    parser.add_argument("--extended", action="store_true")
    parser.add_argument("--binary",type=Path,help="also compare listed records with word_index")
    opt = parser.parse_args()
    data, k, patterns = read(opt.data)
    print(f"Verified {6*(k+1)} records and {len(patterns)} distinct specifications")
    check_starts(opt.starts, opt.data, patterns, 2**21 if opt.extended else 2**15)
    if k >= 34:
        lifted_pair(opt.starts,patterns,opt.binary)
    print("Bispecial margins checked", completion_checks(11 if opt.extended else 7))
    a = min(k, 12 if opt.extended else 9)
    total = sum(exhaustive(kind, j, data) for kind in ("W", "K") for j in range(a+1))
    print(f"Full smooth-word search through 2^{a}, {total} word tests, both origins")
    for kind in ("W", "K"):
        for name in SCORES:
            z, n, d, v = data[kind, name, k]
            print(kind, name, f"{float(z)**.5:.10f}", n, d, v)


if __name__ == "__main__":
    main()
