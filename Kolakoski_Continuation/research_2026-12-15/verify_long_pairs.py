#!/usr/bin/env python3
"""Check all the new record pairs by reading both words as digit streams."""
import argparse
from contextlib import ExitStack
from hashlib import sha256
from pathlib import Path
from struct import unpack_from
from subprocess import PIPE, Popen

from first_repeat import Repetitions
from verify_complexity import DATA, compare, rows
from verify_bar import OPPOSITE


HEADER = ("kind,first,second,length,left1,left2,right1,right2,sha256,other_sha256")


def targets(data):
    output = {}
    for kind in ("equal","odd","complement"):
        old = Repetitions(kind=kind)
        base = old.table[-1]
        table = Repetitions("W",directory=data,kind=kind,extended=True)
        shifted = Repetitions("K",directory=data,kind=kind,extended=True)
        assert table.limit==shifted.limit>old.limit
        assert table.table[:len(old.table)]==old.table
        assert table.longest(old.limit)==base.last
        assert table.longest(table.limit)==table.ends[-1]
        for rec in table.table:
            n = rec.last
            assert table.query(n)==rec==table.query(rec.first)
            assert table.longest(rec.second+n)==n
            assert table.longest(rec.second+rec.first-1)<rec.first
            if n<base.last:
                continue
            a,b = rec.original,rec.second
            assert 0<a<b and (kind!="odd" or (b-a)%2==1)
            for length in (rec.first,n):
                # A final record may be truncated at the physical endpoint.
                if b+length<table.limit:
                    other = shifted.query(length)
                    assert (other.original,other.second)==(a+1,b+1)
            key = (a,b,n)
            name = "complement" if kind=="complement" else "equal"
            assert output.setdefault(key,name)==name
    return sorted((name,*k) for k,name in output.items())


def cut_rows(path,items):
    # Select preceding entries by physical coordinate, without using
    # phase_front or computing the heights of the repeated words.
    needed = sorted({i-1 for _,x,y,n in items for i in (x,y)})
    out = {}
    src = path.read_bytes()
    tag,h,step,top = unpack_from("<8sIIQ",src)
    assert (tag,h)==(b"KOLWIDX2",31)
    prev = None
    i = t = 0
    offset = 24
    while t<top:
        d,x,p = unpack_from("<IQI",src,offset)
        offset+=16
        assert d<=step and (d==0)==(prev is None)
        t+=d
        assert t<=top and not p%2 and p<2<<h
        assert not prev or x>prev[2]
        while i<len(needed) and needed[i]<x:
            assert prev and prev[2]<=needed[i]
            out[needed[i]+1]=prev
            i+=1
        prev = (h,t,x,p)
    assert t==top and i==len(needed)
    assert offset==len(src) or src[offset:offset+8]==b"KOLWDRV1"
    assert max(y+n+1 for _,x,y,n in items)<=prev[2]
    return out


def stream(binary,points,entry,end):
    kind,a,b,n = entry
    bar = kind=="complement"
    with ExitStack() as stack:
        pipes = [stack.enter_context(Popen([str(binary.resolve()),"cut",
                 *map(str,(*points[x],x-1,x+n+1))],stdout=PIPE)) for x in (a,b)]
        left = [int(proc.stdout.read(1)) for proc in pipes]
        assert (left[0]==left[1])==bar
        sha,other = sha256(),sha256()
        for j in range(0,n,1<<20):
            size = min(n-j,1<<20)
            u,v = [proc.stdout.read(size) for proc in pipes]
            assert len(u)==size and u.count(b"1")+u.count(b"2")==size
            assert (u.translate(OPPOSITE) if bar else u)==v, (entry,j)
            sha.update(u)
            other.update(v)
        right = [int(proc.stdout.read(1)) for proc in pipes]
        if b+n<end:
            assert (right[0]==right[1])==bar
        for proc in pipes:
            assert proc.stdout.read(1)==b"" and proc.wait()==0
        row = (*entry,*left,*right,sha.hexdigest(),other.hexdigest())
        print(*row,flush=True)
        return row


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--index",type=Path,default=DATA/"word_index_long.bin")
    p.add_argument("--bin",type=Path,help="path of window_stream")
    p.add_argument("--write",action="store_true")
    args = p.parse_args()
    end = int(next(rows(args.data/"repeat_limit.csv"))["limit"])
    items = targets(args.data)
    path = args.data/"long_pair_checks.csv"
    if args.bin:
        points = cut_rows(args.index,items)
        out = [stream(args.bin,points,z,end) for z in items]
        compare(path,HEADER,out,args.write)
    else:
        assert not args.write
    legacy = [*rows(DATA/"billion_checks.csv"),*rows(DATA/"bar_checks.csv")]
    lookup = {int(z["length"]):z for z in legacy}
    for z,r in zip(items,rows(path),strict=True):
        assert z==(r["kind"],int(r["first"]),int(r["second"]),int(r["length"]))
        bar = z[0]=="complement"
        for key in ("sha256","other_sha256"):
            assert len(bytes.fromhex(r[key]))==32
        assert (r["sha256"]!=r["other_sha256"])==bar
        for edge in ("left","right"):
            a,b = r[edge+"1"],r[edge+"2"]
            assert a in ("1","2") and b in ("1","2")
            if edge=="left" or z[2]+z[3]<end:
                assert (a==b)==bar
        if z[3] in lookup:
            old = lookup[z[3]]
            for k in ("first","second","sha256"):
                assert old[k]==r[k]
            if bar:
                assert old["complement_sha256"]==r["other_sha256"]
    print("Checked",len(items),"long pairs,",f"{sum(z[3] for z in items):,}",
          "digits per side.", "Both streams read." if args.bin else "Saved records checked.")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
