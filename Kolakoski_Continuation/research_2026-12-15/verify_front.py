#!/usr/bin/env python3
"""First phase matches and first pairs that disagree at the next bit."""
import argparse
import gzip
from array import array
from collections import defaultdict
from fractions import Fraction as F
from itertools import accumulate, groupby
from pathlib import Path
from struct import pack
from subprocess import PIPE, Popen, run
from tempfile import TemporaryDirectory

from early_cuts import Sums
from verify_collisions import PAIRS, SPANS
from verify_complexity import DATA, rows, compare, log_bounds
from verify_coverage import integers

FRONT = "h,t,p,seed_t,seed_p,phase,cut_t,cut_p"
HEAD = "h,count,pairs,positive,split,lower_v,t_v,v,lower_p,t_p,p,seed_t,seed_p,phase,cut_t,cut_p"


def constants():
    r = list(rows(DATA/"growth.csv"))[-1]
    u, v = (F(int(r[key+"_x1e15"]), 10**15) for key in ("lower", "upper"))
    assert u*u > F("1.49995317")*v
    lo, _ = log_bounds(u)
    _, hi = log_bounds(v)
    _, bit = log_bounds(F(2))
    assert lo > F(".53913")*(hi+bit/2) and lo > F(".99994")*hi
    assert hi-lo < F(".000052")*(2*lo-hi)
    c = list(rows(DATA/"complexity_bounds.csv"))[-1]
    assert 10**15 > int(c["exponent_upper_x1e15"])*F(".36907024")
    print("Verified the numerical exponents by rational inequalities.")


def literal(binary):
    """Test all pairs, clipping, starting at 0 and empty lanes on a literal W."""
    w = Sums()
    w.generate(5500000)
    s = array("I", accumulate(w.letters, initial=0))

    def key(p, h):
        f = 0
        for i in range(1, h+1):
            f |= (1-p%2) << i
            p = s[p]
        return p, f

    top, h, checks = 24000, 13, 0
    with TemporaryDirectory() as tmp:
        idx, front = Path(tmp)/"small.bin", Path(tmp)/"front.txt"
        with idx.open("wb") as f:
            f.write(pack("<8sIIQ", b"KOLWIDX1", h, 137, top))
            for p in [*range(0, top, 137), top]:
                f.write(pack("<QI", *key(p, h)))
        for first, d, count in ((15,9,6011), (14,12,34), (15,10,8),
                                (13,10,12617), (16,13,3689)):
            with front.open("w") as f:
                # Force the split storage layout for two of these tests.
                extra = [str(first-6)] if count in (6011, 12617) else []
                run([binary, "base", str(first), str(count), str(d), idx, *extra],
                    stdout=f, check=True, stderr=PIPE)
            result = run([binary, "extend", "25", str(d), idx, front],
                         capture_output=True, check=True, text=True).stdout.splitlines()
            assert result[0] == FRONT
            expected, n = [], count
            for j in range(first, 26):
                groups = defaultdict(list)
                for p in range(n):
                    if key(p, j-h)[0] > top:
                        n = p
                        break
                    x, a = key(p, j)
                    groups[a].append((p, x))
                found, lo = 0, n
                for a, g in sorted(groups.items()):
                    for b, (p, y) in enumerate(g):
                        for u, x in g[:b]:
                            expected.append((j, u, p, w.letters[u], w.letters[p], a, x, y))
                            found += 1
                            lo = min(lo, p)
                expected.append((j, 0, 0, 0, 0, n, found, lo))
                checks += found
            assert [tuple(map(int, r.split(","))) for r in result[1:]] == expected
    print(f"Literal prefixes reproduce all {checks:,} small pairs, plus the empty levels.")


def archive():
    """Unify fields in the two original searches. The seed is the low bit."""
    answer = {}
    for name in ("initial", "extra"):
        hits = defaultdict(list)
        for h,t,p,k,l,x,y,*_ in integers(DATA/(name+"_pairs.csv"), PAIRS):
            assert k//2 == l//2
            hits[h].append((h,t,p,1+k%2,1+l%2,k-k%2,x,y))
        span = "pair" if name == "initial" else "extra"
        for h,count,j,k,z,pairs,first in integers(DATA/(span+"_spans.csv"), SPANS):
            g = hits.pop(h, [])
            assert count == j+1 and len(g) == pairs and min((r[2] for r in g), default=count) == first
            if h in answer:
                c, old = answer[h]
                assert count >= c and [r for r in g if r[2] < c] == old
            answer[h] = count, g
        assert not hits
    return answer


def recover(path):
    """Compare all records in the overlap and require exact descent of survivors."""
    found = archive()
    previous = None
    common = 0
    for h, group in groupby(integers(path, FRONT), key=lambda r:r[0]):
        *g, marker = group
        _,t,p,a,b,count,pairs,first = marker
        assert (t,p,a,b) == (0,0,0,0) and count >= 1
        assert pairs == len(g) and first == min((r[2] for r in g), default=count)
        if previous is not None:
            j, n, old = previous
            assert h == j+1 and count <= n
            continuing = [(h,t,p,a,b,f+((1-x%2) << h))
                          for _,t,p,a,b,f,x,y in old if (x-y)%2 == 0 and p < count]
            assert sorted(continuing) == sorted(r[:6] for r in g)
        previous = h, count, g
        if h in found:
            c, old = found[h]
            assert [r for r in g if r[2] < c] == [r for r in old if r[2] < count]
            common += sum(r[2] < c for r in g)
            if c > count:
                continue
        found[h] = count, g
    assert previous and common > 0
    print(f"All {common:,} pairs in the overlap agree in both searches.")
    return found


def summarize(found):
    last = {int(r["h"]):(int(r["v"]),int(r["t"])) for r in rows(DATA/"height_returns.csv")}
    records, witnesses = [], set()
    unknown, earlier = 0, []
    for h in range(1, max(found)+1):
        n, g = found[h]
        # A first pair outside this scan was either outside the preceding
        # scan or among its surviving pairs. Dropped pairs can only occur
        # at positions at least n. The lower bound propagates to all heights.
        dropped = [p for _,t,p,a,b,f,x,y in earlier if p>=n and (x-y)%2==0]
        unknown = max(n,min([unknown,*dropped]))
        earlier = g
        seen, prior = {}, None
        good, split = [], []
        for _,t,p,a,b,f,x,y in g:
            order = f,p,t
            assert prior is None or prior < order
            prior = order
            assert a in (1,2) and b in (1,2) and 0 <= t < p < n and t%2 == p%2
            assert 0 <= x < y and (x == 0) == (t == 0)
            assert 0 <= f < 2**(h+1) and f%4 == 2*(1-p%2)
            for j, digit, pos in ((t,a,x),(p,b,y)):
                assert seen.setdefault(j,(digit,f,pos)) == (digit,f,pos)
            if t:
                good.append((p,t,a,b,f,x,y))
                if (x-y)%2:
                    split.append(good[-1])
        cuts = [seen[i][-1] for i in sorted(seen)]
        assert all(x < y for x,y in zip(cuts,cuts[1:]))
        v, u = (min(good)[:2] if good else (unknown,""))
        if h in last:
            assert (v,u) == last[h]
        p, t, *info = min(split) if split else (unknown,"",*([""]*5))
        assert v <= p
        records.append((h,n,len(g),len(good),len(split),v,u,v if good else "",
                        p,t,p if split else "",*info))
        for group in (good, split):
            if group:
                p,t,a,b,f,x,y = min(group)
                witnesses.update(((h,t,a,f,x),(h,p,b,f,y)))
    return records, witnesses


def confirm(binary, index, witnesses, depth):
    """Do not reuse the phase projection. Apply S once at a time from each start."""
    calls, known, digits = 0, {}, {}
    with Popen([binary,"--data",index,"--depth",str(depth),"batch"],
               stdin=PIPE,stdout=PIPE,text=True) as proc:
        def query(line):
            nonlocal calls
            calls += 1
            print(line,file=proc.stdin,flush=True)
            return int(proc.stdout.readline())

        for h,p,a,f,x in sorted(witnesses):
            if p not in digits:
                digits[p] = query(f"digits {p} 1")
            assert a == digits[p]
            u = p
            for i in range(h):
                assert (f >> (i+1))%2 == 1-u%2
                if u not in known:
                    known[u] = query(f"sum {u}")
                u = known[u]
            assert u == x
        proc.stdin.close()
        assert proc.wait() == 0
    print(f"{calls:,} single-step queries confirmed {len(witnesses):,} witness endpoints.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",type=Path)
    parser.add_argument("--binary",type=Path,help="test phase_front on a literal prefix")
    parser.add_argument("--query",type=Path,help="word_index for the witness replays")
    parser.add_argument("--index",type=Path,default=DATA/"word_index_long.bin")
    parser.add_argument("--depth",type=int,default=22)
    parser.add_argument("--out",type=Path,default=DATA)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--literal-only",action="store_true")
    args = parser.parse_args()
    constants()
    if args.binary:
        literal(args.binary)
    if args.literal_only:
        assert args.binary
        return
    path = args.raw or DATA/"phase_pairs.csv.gz"
    records, seen = summarize(recover(path))
    if args.query:
        confirm(args.query,args.index,seen,args.depth)
    if args.raw:
        raw = (gzip.open(path,"rb").read() if path.suffix == ".gz" else path.read_bytes())
        if args.write:
            args.out.mkdir(parents=True,exist_ok=True)
            (args.out/"phase_pairs.csv.gz").write_bytes(gzip.compress(raw,mtime=0))
        else:
            assert raw == gzip.decompress((DATA/"phase_pairs.csv.gz").read_bytes())
    compare((args.out if args.write else DATA)/"phase_front.csv", HEAD, records, args.write)
    print(f"First matches at {sum(bool(r[7]) for r in records)} heights and "
          f"exact splits at {sum(bool(r[10]) for r in records)} heights.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    main()
