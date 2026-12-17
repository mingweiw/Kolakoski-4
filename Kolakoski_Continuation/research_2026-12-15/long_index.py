#!/usr/bin/env python3
"""Pack lifted cuts as a single directory with variable driver steps."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
from struct import Struct
from subprocess import run, PIPE
from verify_index import HEADER, CUT, DRIVER, LENGTH, CAP, TOP, STEP, PATH, check_file

VERSION = b"KOLWIDX2"
REC = Struct("<IQI")


def base():
    data = PATH.read_bytes()
    check_file(data)
    for i,(z,f) in enumerate(CUT.iter_unpack(memoryview(data)[HEADER.size:LENGTH])):
        yield min(i*STEP,TOP),z,f


def cuts(file):
    if file.suffix==".bin":
        with file.open("rb") as src:
            assert src.read(8)==b"KOLLIFT1"
            record = Struct("<QQI")
            while True:
                data = src.read(record.size)
                if not data:
                    break
                yield record.unpack(data)
        return
    with file.open() as src:
        assert next(src).strip()=="height,ordinal,position,phase"
        for line in src:
            h,t,z,f = map(int,line.split(","))
            assert h==31
            yield t,z,f


def pack(files,step):
    assert STEP<=step<=2**21
    buf = bytearray()
    prev = a = z = -1
    last = None
    def emit(q,x,f):
        nonlocal prev
        assert (q==0 and prev==-1) or 0<q-prev<=step
        buf.extend(REC.pack(0 if q==0 else q-prev,x,f))
        prev=q
    for i,it in enumerate([base(),*map(cuts,files)]):
        first = True
        for q,x,f in it:
            if first and i>=2:
                assert (q,x,f)==last
                first = False
                continue
            if first and i==1:
                assert q<=TOP and x<=CAP
            first = False
            if i==1 and q<=TOP:
                assert x<=CAP
                continue
            assert q>a and x>z and f%4==2*(1-q%2),(i,q,x,f,a,z)
            if last and q-prev>step:
                emit(*last)
            if not q:
                emit(q,x,f)
            a,z,last = q,x,(q,x,f)
        assert not first
    if a!=prev:
        emit(*last)
    print(f"{len(buf)//REC.size} records through {a} drivers, {z} digits.",flush=True)
    return HEADER.pack(VERSION,31,step,a)+buf


def check(path,verbose=True):
    s=path.read_bytes()
    tag,h,step,last = HEADER.unpack_from(s)
    assert tag==VERSION and h==31 and STEP<=step<=2**21 and TOP<=last<2**44
    pos=HEADER.size
    t=z=count=0
    while t<last:
        d,x,f=REC.unpack_from(s,pos)
        pos+=REC.size
        assert (0<d<=step and z<x<2**61) if count else (d,x,f)==(0,0,2**32-2)
        t+=d
        z=x
        assert f%4==2*(1-t%2)
        count+=1
    assert t==last and s[pos:pos+8]==b"KOLWDRV1"
    small = memoryview(s)[pos+8:]
    old=PATH.read_bytes()[LENGTH+8:]
    assert small[:len(old)]==old
    b=y=-1
    for a,f,c in DRIVER.iter_unpack(small):
        assert b<a and y<c and a<=c<=2*a and f%4==2 and f>>32==1-a%2
        assert b<last
        b,y=a,c
    assert b>=last
    if verbose:
        print(f"Checked {count} variable steps, {len(small)//DRIVER.size} small cuts.")
        print(sha256(s).hexdigest(),path)
    return last,z


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    p.add_argument("cuts",type=Path,nargs="*")
    p.add_argument("--step",default=2**18,type=int)
    p.add_argument("--binary",type=Path)
    p.add_argument("--depth",type=int,default=22)
    args=p.parse_args()
    if args.cuts:
        assert args.binary and args.out.resolve()!=PATH.resolve()
        args.out.write_bytes(pack(args.cuts,args.step))
        cmd=[args.binary,"--data",args.out,"--depth",str(args.depth)]
        trailer=run([*cmd,"directory"],stdout=PIPE,check=True).stdout
        with args.out.open("ab") as f:
            f.write(trailer)
        run([*cmd,"bounds"],check=True)
    check(args.out)


if __name__=="__main__":
    main()
