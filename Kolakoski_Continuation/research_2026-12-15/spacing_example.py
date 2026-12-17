#!/usr/bin/env python3
"""Reconstruct a closest pair of copies of the initial word of W.

Standalone, no input files needed. For example run
  python3 spacing_example.py 8622645 --digits 5808219287 48
All positions start at zero in the constructed finite smooth word.
This checks attainment. Minimality uses the separate exhaustive counts
and tail estimates in initial_spacing.md and spacing_rectangles.md.
It does not decide if this particular span occurs in the infinite W.
"""
from argparse import ArgumentParser
from array import array
from functools import lru_cache
from hashlib import sha256
from itertools import groupby
import sys

# h, largest prefix, separation, driver length, derivative height,
# entering phase, terminal seed (0 means empty), offset in the longest word.
TABLE = (
    (0,1,1,1,1,2,2,1),
    (1,3,3,2,1,0,1,0),
    (2,6,9,4,2,2,2,1),
    (3,10,18,6,2,4,1,0),
    (4,17,27,6,2,4,1,0),
    (5,27,81,10,4,30,2,7),
    (6,42,123,10,4,2,2,6),
    (7,64,400,24,5,32,1,5),
    (8,98,599,24,5,32,1,5),
    (9,149,1148,30,5,2,2,6),
    (10,225,1721,30,5,2,2,6),
    (11,339,3514,40,6,46,2,3),
    (12,510,5269,40,6,46,2,3),
    (13,767,13914,72,8,468,2,28),
    (14,1152,20872,72,8,468,2,28),
    (15,1727,31302,72,8,468,2,28),
    (16,2589,46956,72,8,468,2,28),
    (17,3884,70420,72,8,468,2,28),
    (18,5825,105639,72,8,468,2,28),
    (19,8741,377621,170,10,1700,1,48),
    (20,13115,974406,294,10,344,1,3),
    (21,19673,1461492,294,10,344,1,3),
    (22,29513,2192186,294,10,344,1,3),
    (23,44279,3288305,294,10,344,1,3),
    (24,66430,6458550,384,12,3158,0,87),
    (25,99666,9687986,384,12,3158,0,87),
    (26,149530,14531922,384,12,3158,0,87),
    (27,224305,21797637,384,12,3158,0,87),
    (28,336449,94756897,1110,14,25792,0,113),
    (29,504647,172095091,1346,15,29828,1,267),
    (30,756960,267051392,1398,14,21184,2,136),
    (31,1135449,400575962,1398,14,21184,2,136),
    (32,1703196,600862759,1398,14,21184,2,136),
    (33,2554845,1513487999,2342,16,85428,2,553),
    (34,3832291,2581429938,2658,16,127024,1,361),
    (35,5748473,3872144072,2658,16,127024,1,361),
    (36,8622645,5808219287,2658,16,127024,1,361),
)


def expand(w,color):
    # Write each run once, followed by a second copy if its length is 2.
    n=len(w)
    t=bytes((color,0,3-color,0))
    v=bytearray((t*((n+1)//2))[:2*n])
    for j in (0,1):
        x=color if j==0 else 3-color
        v[1+2*j::4]=bytes(w[j::2]).translate(bytes.maketrans(b"\1\2",bytes((0,x))))
    return v.translate(None,b"\0")


def driver(record):
    _,_,_,lag,t,phase,seed,offset=record
    # Build the longest member of the indicated rectangle, with guards.
    v=bytearray([seed] if seed else [])
    cut=0
    for j in range(1,t+1):
        c=1+(((phase>>j)^cut)&1)
        cut=1+sum(v[:cut])
        right=c if len(v)%2==0 else 3-c
        v=bytearray([3-c])+expand(v,c)+bytearray([right])
    w=v[offset:offset+lag+1]
    assert len(w)==lag+1 and w[0]==w[-1]==2 and smooth(w)
    return w


def smooth(w):
    while len(w)>1:
        r=bytes(sum(1 for _ in group) for _,group in groupby(w))
        if max(r)>2:
            return False
        w=r[int(r[0]==1):len(r)-int(r[-1]==1)]
    return True


def literal(n):
    v=bytearray([2,2])
    i=1
    while len(v)<n:
        v.extend([2-(i&1)]*v[i])
        i+=1
    return v[:n]


@lru_cache(maxsize=None)
def packets(h):
    # A state records the h current colors, first color at the low bit.
    # Code 2*s+a-1 appends the input length a below these bits.
    if not h:
        return array("I",[1,1]),array("I",[0,0])
    old,after=packets(h-1)
    lengths=array("I")
    exits=array("I")
    for s in range(1<<h):
        color=s&1
        nxt=2*after[s]+color
        lengths.extend((old[s],old[s]+old[nxt]))
        exits.extend((2*after[s]+1-color,2*after[nxt]+1-color))
    return lengths,exits


def spell(c,s,h):
    v=bytearray([c])
    for i in range(h):
        v=expand(v,1+((s>>i)&1))
    return v


def pair(record,start=0,count=0):
    h,width,gap,d=record[:4]
    v=driver(record)
    # Extend the right end before any integrations.
    for _ in range(11):
        v.append(1)
        if not smooth(v):
            v[-1]=2
    assert smooth(v)
    k=min(17,h)
    for _ in range(h-k):
        assert d%2==0 and v[d]==2
        d=sum(v[:d])
        v=expand(v,2)
    assert v[d]==2
    length,after=packets(k)
    state=(1<<k)-1
    left,right,sample=bytearray(),bytearray(),bytearray()
    finish=start+count
    requests=((0,width,left),(gap,gap+width,right),(start,finish,sample))
    pos=0
    for i,c in enumerate(v):
        if i==d:
            assert pos==gap and state==(1<<k)-1
        code=2*state+c-1
        end=pos+length[code]
        if pos<width or (gap<end and pos<gap+width) or (count and start<end and pos<finish):
            block=spell(c,state,k)
            assert len(block)==end-pos
            for a,b,dst in requests:
                lo,hi=max(pos,a),min(end,b)
                if lo<hi:
                    dst.extend(block[lo-pos:hi-pos])
        pos=end
        state=after[code]
    assert pos>=gap+width and len(sample)==count
    assert len(left)==width and left==right
    return left,sample


def ascii_digits(w):
    return bytes(w).translate(bytes.maketrans(b"\1\2",b"12"))


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("length",nargs="?",type=int,default=1000000)
    p.add_argument("--digits",type=int,nargs=2,default=(0,0),metavar=("START","COUNT"))
    p.add_argument("--all",action="store_true",help="check all rows at their largest lengths")
    a=p.parse_args()
    if not 1<=a.length<=TABLE[-1][1]:
        p.error(f"Choose a prefix length from 1 to {TABLE[-1][1]}.")
    rec=next(r for r in TABLE if a.length<=r[1])
    j,n=a.digits
    if j<0 or n<0 or j+n>rec[2]+a.length or n>10000000 or (a.all and (j or n)):
        p.error("Use up to ten million digits inside the chosen span, without --all.")
    target=literal(TABLE[-1][1] if a.all else rec[1])
    for row in (TABLE if a.all else [rec]):
        w,sample=pair(row,j,n)
        assert w==target[:row[1]]
        print(f"Verified {row[1]:,} digits of W at offsets 0 and {row[2]:,}.",flush=True)
    if not a.all:
        print(f"Requested length {a.length:,}. SHA-256 of the ASCII prefix without newline")
        print(sha256(ascii_digits(w[:a.length])).hexdigest())
        if n:
            print(f"Constructed digits at offset {j:,}")
            print(ascii_digits(sample).decode())


if __name__=="__main__":
    if not __debug__:
        sys.exit("Use Python without -O.")
    main()
