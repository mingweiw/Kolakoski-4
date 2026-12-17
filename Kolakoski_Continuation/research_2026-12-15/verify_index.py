#!/usr/bin/env python3
"""Create and check the portable sparse directory for word_index.cpp."""
import argparse
import csv
import gzip
import hashlib
import tempfile
from pathlib import Path
from struct import Struct
from subprocess import run

from early_cuts import Sums
from verify_complexity import DATA
from verify_coverage import tile

MAGIC = b"KOLWIDX1"
HEADER, CUT = Struct("<8sIIQ"), Struct("<QI")
DRIVER = Struct("<QQQ")
STEP = 1 << 17
EARLIER = (109_582_353_885, 31_518_785_095_886_695, 3_728_047_792)
TOP = EARLIER[0]+3
CAP = 31_518_785_096_545_294
SUM_END = 21_012_537_312_081_567
PATH = DATA/"word_index.bin"
LENGTH = HEADER.size+((TOP+STEP-1)//STEP+1)*CUT.size


def pack(path, stride=STEP, extend=False):
    """Keep every stride-th top digit's cut and the last cut."""
    records = bytearray()
    prev = new = -1
    last = 0
    height = None
    with path.open() as f:
        assert next(f).strip() == "height,ordinal,position,phase"
        for line in f:
            h, t, x, phase = map(int, line.split(","))
            if height is None:
                height = h
                assert 2 <= h <= 31 and (t, x, phase) == (0, 0, (2 << h)-2)
            assert h == height and prev < t and new < x
            assert 0 <= phase < 2 << h and not phase & 1 and phase//2%2 != t%2
            prev, new = t, x
            if t%stride == 0:
                assert not records or t == last+stride
                records.extend(CUT.pack(x, phase))
                last = t
    if extend:
        assert (t, x, phase) == EARLIER and height == 31
        # The last million-digit and height-31 witnesses pass the raw directory.
        # Append three complete tiles, using W[t:t+3]=112.
        for seed in (1, 1, 2):
            n, phase = tile(height, phase+seed-1)
            x += n
            t += 1
        assert (t, x, phase) == (TOP, CAP, 3_312_378_394)
    if t > last:
        assert t < last+stride
        records.extend(CUT.pack(x, phase))
    return HEADER.pack(MAGIC, height, stride, t)+records


def check_file(data):
    assert HEADER.unpack_from(data) == (MAGIC, 31, STEP, TOP)
    assert hashlib.sha256(data).hexdigest() == (
        "513737e23fe7de79a4b28810d208ff5c430c954eb8db2afce166ce54fdd96c82")
    assert hashlib.sha256(data[:LENGTH]).hexdigest() == (
        "802fb8768be5d13dfe9e5882621e5c7c7d7abbf0c97067652ebefe76afffd2fc")
    cuts = memoryview(data)[HEADER.size:LENGTH]
    assert len(cuts) == ((TOP+STEP-1)//STEP+1)*CUT.size
    prev = -1
    for i, (x, v) in enumerate(CUT.iter_unpack(cuts)):
        t = min(STEP*i, TOP)
        assert prev < x and not v & 1 and v//2%2 != t%2
        if i == 0:
            assert (x, v) == (0, 2**32-2)
        prev = x
    assert x == CAP
    assert data[LENGTH:LENGTH+8] == b"KOLWDRV1"
    prev, image = -1, -1
    for j, (x, v, y) in enumerate(DRIVER.iter_unpack(memoryview(data)[LENGTH+8:])):
        assert prev < x and image < y and x <= y <= 2*x and prev < TOP
        assert v % 4 == 2 and v >> 32 == 1-x%2
        if j == 0:
            assert (x, v, y) == (0, 2**33-2, 0)
        if not (64*j)%STEP:
            assert CUT.unpack_from(cuts, CUT.size*(64*j//STEP)) == (x, v % 2**32)
        prev, image = x, y
    assert x >= TOP
    print(i+1, "cuts", len(data), "bytes", hashlib.sha256(data).hexdigest())
    print(j+1, "driver cuts")


def directory(data, binary, depth):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"index"
        path.write_bytes(data)
        return run([str(binary.resolve()), "--data", str(path), "--depth", str(depth),
                    "directory"], capture_output=True, check=True).stdout


def sample(binary, extended):
    """Different sources for prefix sums, digits and the high cuts."""
    s = Sums()
    s.generate(2_000_000)
    for k in (False, True):
        cases = {}
        initial = ("1" if k else "") + s.letters.translate(
            bytes.maketrans(b"\1\2", b"12")).decode()
        for i in (0, 1, 2, 317, 524_288, 1_934_243):
            cases[f"digits {i} 1000"] = initial[i:i+1000]
            cases[f"sum {i}"] = s(i-k)+k if i else 0
        cases["digits 0 0"] = ""
        cases[f"digits {EARLIER[0]+k} 5"] = "11221"
        if not k:
            cases[f"cut {TOP}"] = CAP
            cases[f"cut {EARLIER[0]}"] = EARLIER[1]
            cases[f"cut {EARLIER[0]-1}"] = 31_518_785_095_396_135
            cases[f"sum {1<<54}"] = 27_021_597_772_227_242
            cases[f"sum {SUM_END}"] = 31_518_805_974_265_904
            cases[f"digits {CAP} 0"] = ""
            cases["digits 9377242 4"] = "1221"
            if extended:
                with (DATA/"prefix.csv").open() as f:
                    for r in csv.DictReader(f):
                        n = int(r["N"])
                        if n <= 25 or n in (29, 32, 33):
                            l = 2*3**n
                            cases[f"sum {l}"] = (3*l+int(r["end_sum"]))//2
                with (DATA/"lag_cuts.csv").open() as f:
                    for r in list(csv.DictReader(f))[::127][:5]:
                        cases[f"cut {r['ordinal']}"] = int(r["position"])
                cases[f"sum {1<<53}"] = 13_510_798_885_273_016
        if k or extended:
            witness = gzip.decompress((DATA/"million.txt.gz").read_bytes()).decode()
            cases[f"digits {31_518_785_095_253_056+k} 1000000"] = witness
        if extended:
            with (DATA/"height_coverage.csv").open() as f:
                witnesses = [r for r in csv.DictReader(f) if r["word"] == "WK"[k]]
            assert len(witnesses) == 31
            for r in witnesses:
                size, end = int(r["length"]), int(r["prefix"])
                cases[f"digits {end-size} {size}"] = ("sha256", r["sha256"])
        cmd = [str(binary.resolve()), "--data", str(PATH)]
        if k:
            cmd.append("--k")
        lines = ["bounds", *cases]
        z = run(cmd+["batch"], input="\n".join(lines)+"\n", text=True,
                capture_output=True, check=True).stdout.splitlines()
        assert z[:2] == [f"digits {CAP+k}", f"sum {SUM_END+k}"]
        assert len(z) == len(cases)+2
        for (what, value), got in zip(cases.items(), z[2:]):
            if isinstance(value, tuple):
                assert len(got) == int(what.split()[2])
                assert hashlib.sha256(got.encode()).hexdigest() == value[1], what
            else:
                assert got == str(value), (what, got[:60], str(value)[:60])
        for op in (["sum", str(SUM_END+k+1)], ["digits", str(CAP+k), "1"],
                   ["digits", "-1", "3"]):
            fail = run(cmd+op, capture_output=True)
            assert fail.returncode == 1 and b"word_index:" in fail.stderr and not fail.stdout
        print("WK"[k], len(cases), "queries and bounds checked", flush=True)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--source", type=Path)
    p.add_argument("--write", action="store_true")
    p.add_argument("--bin", type=Path)
    p.add_argument("--extended", action="store_true")
    args = p.parse_args()
    if args.source:
        assert args.bin
        data = pack(args.source, extend=True)
        data += directory(data, args.bin, 22)
        check_file(data)
        if args.write:
            PATH.write_bytes(data)
        else:
            assert PATH.read_bytes() == data
    else:
        assert not args.write
        data = PATH.read_bytes()
        check_file(data)
        if args.bin:
            assert directory(data[:LENGTH], args.bin, 20) == data[LENGTH:]
    if args.bin:
        sample(args.bin, args.extended)


if __name__ == "__main__":
    main()
