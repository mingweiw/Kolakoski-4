#!/usr/bin/env python3
"""Reconstruct two copies of W[:1_000_000] in one finite smooth word.

Standalone Python 3 with no inputs. Zero-based starts 0 and 400575962.
This checks attainment. The lower bound uses the distinct enumerations in
initial_spacing.md and spacing_rectangles.md. This is a constructed smooth
word. Its existence does not decide occurrence of the whole span in W.
"""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import groupby
import sys

DRIVER = (
    "221211212211211221221211211221211212211211212212112212211212212211211212212112"
    "212211211212211211221211211221221211212211211212212211212212112112212212112212"
    "211212212112112212211212212211211212211211221221211211221211212211211212212112"
    "212211211212212211212212112212211211212211211221211211221221121221211221221211"
    "211221211212212211211221211211221221211212211211221211211221221211221221121121"
    "221211221221121221221121122121121221221121221211221221121121221211221221211211"
    "221211212212211211212211211221211212212211211221211211221221211212211211221211"
    "211221221121221211211221211212211211212212211211221211212211211212212112212211"
    "211212212211212212112212212112122112112212112112212212112122112112122122112122"
    "121121122122112122121122122121121221121122122121122122112122121121122122112122"
    "122112112122112112212212112112212112122112112212212112122112112122122112122121"
    "122122112112122112112212112112212211212212112212212112112212112122122112112212"
    "112112212212112122112112212112112212211212212112112212212112212211212212211211"
    "221211212212211212212112212211211212212112212212112112212112122112112212212112"
    "212211212212211211221211212212211211212211211221211212212211212212112212212112"
    "122112112212112112212212112212211211212212112212211212212211211212212112212212"
    "112112212112122112112212212112122112112122122112112212112122112112122121122122"
    "112112122112112212112112212212112122112112212112112212211212212112112212"
)
LITERAL=17
LEVEL=31
LAST=32
GAP=400575962
WIDTH=1135449
MILLION=1000000


def smooth(w):
    while len(w)>1:
        runs=bytes(sum(1 for _ in part) for _,part in groupby(w))
        if max(runs)>2:
            return False
        w=runs[int(runs[0]==1):len(runs)-int(runs[-1]==1)]
    return True


def extend(w,color=2):
    v=bytearray()
    for a in w:
        v.append(color)
        if a==2:
            v.append(color)
        color=3-color
    return v


def initial(n):
    # A separate direct run generator for W.
    a=bytearray([2,2])
    i=1
    while len(a)<n:
        a.extend([2-(i%2)]*a[i])
        i+=1
    return a[:n]


def dictionary(h):
    # States use bit zero for the first entering color, 1 for color 2.
    width=[[1,1]]
    out=[[0,0]]
    for z in range(1,h+1):
        w=[]
        q=[]
        for x in range(1<<z):
            c=x&1
            a,b=width[-1][x],out[-1][x]
            y=2*b+c
            w.extend([a,a+width[-1][y]])
            q.extend([2*b+1-c,2*out[-1][y]+1-c])
        width.append(w)
        out.append(q)
    return width,out


def tile(c,state,h):
    w=[c]
    for _ in range(h):
        w=extend(w,1+(state&1))
        state>>=1
    return w


def ascii_digits(w):
    return bytes(w).translate(bytes.maketrans(b"\x01\x02",b"12"))


def build(start=0,length=0):
    u=bytes(map(int,DRIVER))
    assert len(u)==1398 and u[0]==2 and smooth(u+b"\x02")
    d=len(u)
    u+=b"\x02"
    # Give the last run enough right context to see the entire copy.
    for _ in range(11):
        u+=b"\x01" if smooth(u+b"\x01") else b"\x02"
    assert smooth(u)
    for i in range(LITERAL):
        assert d%2==0 and u[d]==2
        d=sum(u[:d])
        u=extend(u)
    assert u[d]==2
    D=LAST-LITERAL
    k=LEVEL-LITERAL
    sizes,out=dictionary(D)
    phase=(1<<D)-1
    count30=total=position=0
    first,second,request=bytearray(),bytearray(),bytearray()
    end=start+length
    for i,c in enumerate(u):
        if i==d:
            assert phase==(1<<D)-1
            assert (count30,position,total)==(267051392,GAP,600862759)
            print(f"Verified distances at heights 30, 31, 32 = {count30}, {position}, {total}.")
        key=2*phase+c-1
        count30+=sizes[k-1][key% (2<< (k-1))]
        total+=sizes[D][key]
        width=sizes[k][key%(2<<k)]
        right=position+width
        if (position<WIDTH or (right>GAP and position<GAP+WIDTH)
                or (length and right>start and position<end)):
            z=tile(c,phase,k)
            assert len(z)==width
            for left,n,dst in ((0,WIDTH,first),(GAP,WIDTH,second),(start,length,request)):
                a,b=max(position,left),min(right,left+n)
                if a<b:
                    dst.extend(z[a-position:b-position])
        phase=out[D][key]
        position=right
    assert position>=GAP+WIDTH and len(request)==length
    assert first==second==initial(WIDTH)
    print(f"All {WIDTH:,} digits agree with W at both starts.")
    print("SHA-256 of the first million ASCII digits without a newline")
    print(sha256(ascii_digits(first[:MILLION])).hexdigest())
    if length:
        print(f"Digits beginning at zero-based position {start:,}")
        print(ascii_digits(request).decode())


if __name__=="__main__":
    if not __debug__:
        sys.exit("Run without -O to enable the checks.")
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--digits",nargs=2,type=int,metavar=("START","COUNT"),default=(0,0))
    a,b=parser.parse_args().digits
    if not (a>=0 and 0<=b<=4000000 and a+b<=GAP+WIDTH):
        parser.error("Use up to four million digits inside the pair span.")
    build(a,b)
