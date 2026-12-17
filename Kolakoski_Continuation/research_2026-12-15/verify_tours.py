#!/usr/bin/env python3
"""Check certificates for four shortest samples. Standard library only."""
import argparse
import gzip
import heapq
from itertools import product, groupby
from pathlib import Path

ROOT=Path(__file__).resolve().parent
DATA=ROOT/"data"
HEADER="n,words,imbalances,free_circle,smooth_circle,free_line,smooth_line"


def smooth(w):
    while len(w)>1:
        a=[sum(1 for _ in g) for x,g in groupby(w)]
        if max(a)>2:return False
        w=a[int(a[0]==1):len(a)-int(a[-1]==1)]
    return True


def forbidden(end):
    # Every shortest forbidden word is a triple or the shortest
    # guarded integral of a shorter minimal forbidden word.
    avoid=[set() for _ in range(end+1)]
    queue=[b"000",b"111"]
    for w in queue:
        if len(w)>end:continue
        k=int(w,2)
        assert k not in avoid[len(w)]
        avoid[len(w)].add(k)
        u=(b"0" if w[0]==48 else b"")+w+(b"0" if w[-1]==48 else b"")
        if len(u)+u.count(49)<=end:
            z=b"".join(bytes([48+(i%2)])*(c-47) for i,c in enumerate(u))
            queue.extend((z,z.translate(bytes.maketrans(b"01",b"10"))))
    return avoid


def language(end):
    avoid=forbidden(end)
    old={0}
    for n in range(1,end+1):
        mask=(1<<(n-1))-1
        E={s for x in old for s in (2*x,2*x+1) if (s&mask) in old and s not in avoid[n]}
        if n<=13:
            assert E=={int(w,2) for t in product(b"01",repeat=n) if smooth(w:=bytes(t))}
        L=sorted(x for x in old if x in E and x+mask+1 in E and
                 (2*x not in E or 2*x+1 not in E))
        R=sorted(x for x in old if 2*x in E and 2*x+1 in E and
                 (x not in E or x+mask+1 not in E))
        assert len(L)==len(R)
        yield n,E,L,R
        old=E


def unrestricted(L,R,m):
    # Reverse the choice of ties in comparison with the C++ solver.
    a,b=set(L),set(R)
    total=last=0
    for d in range(1,m+1):
        if not a:break
        mask=(1<<(m-d))-1
        c={}
        for y in sorted(b):c.setdefault(y>>d,[]).append(y)
        for x in sorted(a,reverse=True):
            g=c.get(x&mask)
            if g:
                a.remove(x)
                b.remove(g.pop())
                total+=d
                last=d
    assert not a and not b
    return total,total-last


def dual(E,L,R,m,u,v):
    k=len(L)
    assert len(u)==len(v)==k
    if not k:return 0,0
    mask=(1<<m)-1
    # Minimum over all source distances with initial costs -u.
    heap=[(-a,x) for x,a in zip(L,u)]
    heapq.heapify(heap)
    phi={}
    while heap:
        d,x=heapq.heappop(heap)
        if x in phi:continue
        phi[x]=d
        for w in (2*x,2*x+1):
            if w in E and w&mask not in phi:
                heapq.heappush(heap,(d+1,w&mask))
    assert all(phi[y]>=b for y,b in zip(R,v))
    assert all(phi[x]<=-a for x,a in zip(L,u))
    assert all(phi[w&mask]<=1+phi[w>>1] for w in E)
    c=sum(u)+sum(v)
    return c,c-max(u)-max(v)


def tape(w,n,cyclic):
    assert len(w)>=n and set(w)=={49,50}
    if cyclic:w+=w[:n-1]
    mask=(1<<n)-1
    x=0
    for a in w[:n-1]:x=2*x+a-49
    out=set()
    for a in w[n-1:]:
        x=(2*x+a-49)&mask
        out.add(x)
    return out


def verify(file,table,through,show):
    f=gzip.open if file.suffix==".gz" else open
    with f(file,"rb") as cert,table.open() as t:
        assert next(t).strip()==HEADER
        result=[]
        for n,E,L,R in language(through):
            line=next(t).strip()
            assert next(cert).decode().strip()==line
            row=tuple(map(int,line.split(",")))
            assert row[:3]==(n,len(E),len(L))
            u,v=[list(map(int,next(cert).split())) for _ in range(2)]
            a,b=unrestricted(L,R,n-1)
            c,d=dual(E,L,R,n-1,u,v)
            ans=tuple(len(E)+extra for extra in (a,c,b+n-1,d+n-1))
            assert row[3:]==ans,(n,row,ans)
            assert a<=c and b<=d and a<=b+n-1
            for j,z in enumerate(ans):
                w=next(cert).rstrip(b"\n")
                assert len(w)==z
                obs=tape(w,n,j<2)
                assert E<=obs and (not j%2 or E==obs)
                if n in show:print(HEADER.split(",")[3+j],n,z,w.decode())
            result.append(row)
            if n%25==0:print("Checked all four minima through",n,flush=True)
        if next(t,None) is None:
            assert cert.read(1)==b""
    print("Verified",4*through,"tapes and optimality bounds, ending at",result[-1])
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=65)
    p.add_argument("--show",nargs="*",type=int,default=[])
    p.add_argument("--cert",type=Path,default=DATA/"cover_tours.txt.gz")
    p.add_argument("--table",type=Path,default=DATA/"cover_tours.csv")
    a=p.parse_args()
    if not 1<=a.through<=750 or any(n not in range(1,a.through+1) for n in a.show):p.error("out of range")
    verify(a.cert,a.table,a.through,a.show)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
