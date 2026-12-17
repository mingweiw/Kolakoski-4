#!/usr/bin/env python3
"""Join contiguous job intervals from aligned_lanes and verify the full scan."""
import csv
import argparse
from pathlib import Path
from itertools import zip_longest

from verify import check_aligned, size

PRE = "job0,job1,block0,block1,"
FIELDS = ("N,h,sites,blocks,block_size,threshold,good_sites,min_good_per_block,"
          "max_good_per_block,max_m,blocks_with_clip,complete_driver_count,"
          "min_distinct,worst_index,max_distinct,max_collision_numerator,site_histogram")


def unpack(records):
    reader = csv.DictReader(records)
    assert reader.fieldnames == (PRE+FIELDS).split(",")
    for row in reader:
        values = {k: int(v) for k, v in row.items() if k != "site_histogram"}
        values["site_histogram"] = list(map(int, row["site_histogram"].split()))
        yield values


def prefix(lines):
    """Use the fully checked even-height result at the same local depth."""
    head, row = lines
    assert head == FIELDS
    keys = FIELDS.split(",")
    values = row.split(",")
    assert len(values) == len(keys)
    result = {a: int(b) for a, b in zip(keys[:-1], values[:-1])}
    result["site_histogram"] = list(map(int, values[-1].split()))
    assert result["N"]%2 == 0
    check_aligned({result["N"]: result})
    return result


def join(records, previous=None, *, progress=False):
    rows = sorted(records, key=lambda a: a["job0"])
    assert rows
    n = rows[0]["N"]
    k = n//2
    d = size(k)
    cutoff = 9**k//8**k
    job = block = 0
    if previous is not None:
        assert n%2 and previous["N"] == n-1
        check_aligned({n-1: previous})
        assert previous["h"] == k and previous["block_size"] == d
        block = previous["blocks"]
        # A job containing the seam can be present in both scans. Check
        # continuity by physical block number, not job number, at the seam.
        job = rows[0]["job0"]
    for row in rows:
        assert job == row["job0"] < row["job1"]
        assert block == row["block0"] <= row["worst_index"] < row["block1"]
        assert row["N"] == n and row["h"] == k and row["block_size"] == d
        assert row["threshold"] == cutoff
        b = row["block1"]-block
        assert b == row["blocks"] and b*d == row["sites"]
        hist = row["site_histogram"]
        assert len(hist) == row["max_m"] and hist[-1] and sum(hist) == b*d
        assert all(v >= 0 and v % i == 0 for i,v in enumerate(hist,1))
        assert sum(hist[:cutoff]) == row["good_sites"]
        assert b*row["min_good_per_block"] <= row["good_sites"] <= b*row["max_good_per_block"]
        assert sum(v//i for i,v in enumerate(hist,1)) >= b*row["min_distinct"]
        assert sum(v//i for i,v in enumerate(hist,1)) <= b*row["max_distinct"]
        assert sum(i*v for i,v in enumerate(hist,1)) <= b*row["max_collision_numerator"]
        assert 0 <= row["blocks_with_clip"] <= b
        job, block = row["job1"], row["block1"]
    if progress:
        assert block*d <= size(n)
        return job, block
    assert block*d == size(n)
    if previous is not None:
        rows.insert(0, previous)
    out = dict(N=n, h=k, threshold=cutoff, block_size=d)
    for field in ("blocks","sites","good_sites","blocks_with_clip","complete_driver_count"):
        out[field] = sum(r[field] for r in rows)
    for field in ("max_good_per_block","max_m","max_distinct","max_collision_numerator"):
        out[field] = max(r[field] for r in rows)
    out["min_good_per_block"] = min(r["min_good_per_block"] for r in rows)
    out["min_distinct"], out["worst_index"] = min((r["min_distinct"],r["worst_index"]) for r in rows)
    v = [sum(col) for col in zip_longest(*(r["site_histogram"] for r in rows),fillvalue=0)]
    out["site_histogram"] = v
    check_aligned({n:out})
    out["site_histogram"] = " ".join(map(str,v))
    return [FIELDS, ",".join(str(out[col]) for col in FIELDS.split(","))]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, help="complete preceding even-height row")
    parser.add_argument("parts", nargs="+", type=Path)
    args = parser.parse_args()
    old = prefix(args.prefix.read_text().splitlines()) if args.prefix else None
    current = (a for path in args.parts for a in unpack(path.read_text().splitlines()))
    print(*join(current, old), sep="\n")
