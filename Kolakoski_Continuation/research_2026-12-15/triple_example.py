#!/usr/bin/env python3
"""Construct three long equal strings in one finite smooth word.

No input file, network access or third-party package is needed. The full
factor is a smooth-language witness. Its occurrence in K is not assumed.
"""
from argparse import ArgumentParser
from functools import lru_cache
import gzip
from hashlib import sha256
from pathlib import Path

# ratio -> (driver interval, entering colors, height, middle cut, outer cut,
#           target word length, second start, third start)
EXAMPLES={
    50: (
        "121221221121121221121122122121121221121121221221121122121121221121121221"
        "211221221121121221221121221211221221121121221121122121121122122112122121"
        "121122122121122122112122122112112212112122112112122122112112212112112212"
        "212112212211211212212112212211212212211211221211212212211212212112212211"
        "211212",
        8360376, 24, 44, 292, 105228, 748220, 4919783),
    55: (
        "121221221121122121121221221121121221121122122121121221121121221221121122"
        "121121221121121221221121221211211221221121221221121121221211221221121121"
        "221121122121121122122121121221121122121121122122112122121121122121121221"
        "121122122121121221121121221221121221211211221221211221221121221211211221"
        "2211212212211211212211211221211212",
        7147564, 24, 48, 320, 105546, 806471, 5351037),
    100: (
        "122122121122122112122121121122122112122122112112122121122122112122122112"
        "112212112122122112122121122122121121122122112122121121122121121221121122"
        "122121121122121121221121121221211221221121121221121122121121221221121121"
        "221121122122121121221121122121121122122121122122112112122122112122121122"
        "122112112122121122122121121122121121221221121121221121122121121122122112"
        "12212112112212212112212211212212",
        1897568, 27, 144, 390, 371402, 8318922, 22204879),
    140: (
        "212112122112112212212112112212112122122112112212112112212212112212211212"
        "212112112212212112212211211212212112212211212212211211212211211221221211"
        "212211211212212211211221211212211211212212211212212112112212212112212211"
        "212212112112212112122112112122122112112212112122122112122121122122121121"
        "221121122121121122122121121221121121221221121221211221221121121221221121"
        "221211211221221121221221121121221121122121121221221121221211221221211212"
        "211211221211211221221211212211211221221211221221121221221121122121121221"
        "121121221221121221211211221221121221211221221211212211211221221211221221"
        "121221211211221221211221221121221221121122121121221121121221221121122121"
        "121122122121122122112122121121122122121122122112112122121122122121121122"
        "1211212211211221221211212",
        22122108, 28, 664, 744, 456337, 56669171, 63481676),
}


def trimmed(w):
    if b"111" in w or b"222" in w:
        raise ValueError("a run has more than two letters")
    x=w.replace(b"11",b"x").replace(b"22",b"x")
    left=int(x[:1]!=b"x")
    right=int(x[-1:]!=b"x")
    return x[left:len(x)-right].translate(bytes.maketrans(b"12x",b"112"))


def check_smooth(w):
    j=0
    while len(w)>1:
        w=trimmed(w)
        j+=1
    return j,len(w)


@lru_cache(maxsize=1024)
def chunk(v,c):
    return b"".join(bytes([49+(c^(i%2))])*(a-48) for i,a in enumerate(v))


def guarded(v,c):
    # Use an even chunk size, so successive chunks enter the same color.
    x=b"".join(chunk(v[i:i+24],c) for i in range(0,len(v),24))
    return bytes([50-c])+x+bytes([49+(c^(len(v)%2))])


def run(ratio):
    u,phase,h,p,q,length,second,third=EXAMPLES[ratio]
    w=u.encode("ascii")
    check_smooth(w)
    assert w[:len(w)-q]==w[p:p+len(w)-q]==w[q:]
    x=0
    for j in range(h):
        assert not p%2 and not q%2
        c=((phase>>j)&1)^(x%2)
        x=1+x+w.count(b"2",0,x)
        p+=w.count(b"2",0,p)
        q+=w.count(b"2",0,q)
        old=w
        w=guarded(old,c)
        assert trimmed(w)==old
        assert w[:len(w)-q]==w[p:p+len(w)-q]==w[q:]
    assert (p,q,len(w)-q)==(second,third,length)
    assert q<=ratio*length
    print(f"{len(w):,} digits, {length:,} equal digits at 0, {p:,} and {q:,}.")
    print("SHA256 (ASCII digits without newline)",sha256(w).hexdigest())
    return w


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("ratio",type=int,nargs="?",choices=sorted(EXAMPLES),default=100)
    p.add_argument("--save",type=Path,help="write the factor as digits, gzip if the name ends in .gz")
    p.add_argument("--all",action="store_true",help="verify every example")
    a=p.parse_args()
    if a.all:
        for r in sorted(EXAMPLES):
            if r!=a.ratio:
                run(r)
    word=run(a.ratio)
    if a.save:
        data=gzip.compress(word,compresslevel=5,mtime=0) if a.save.suffix==".gz" else word
        a.save.write_bytes(data)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
