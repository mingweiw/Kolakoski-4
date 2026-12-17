#!/usr/bin/env python3
"""Count the shortest circles with every window smooth, modulo rotation."""
from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import product
from math import prod
from pathlib import Path
import gzip

from count_circles import word_counts
from verify_tour_balance import arcs,tight,possible,blocks,witness
from verify_tours import DATA,language


def block_options(n,t,phi,block):
    # Keep each solution separately, in contrast with polynomial pooling.
    out=defaultdict(list)
    mask=(1<<(n-1))-1
    vertices=set()
    for e in block:
        out[e>>1].append(e)
        vertices.update([e>>1,e&mask])
    data=[({}, {})]
    for x in sorted(vertices,key=lambda v:(phi[v],v)):
        new=[]
        z=out[x]
        for remain,changed in data:
            due=remain.pop(x,0)
            if not z:
                if due==0:new.append((remain,changed))
                continue
            if len(z)==1:values=[(due,)]
            else:
                a,b=z
                values=((i,due-i) for i in range(1-t[a],due+t[b]))
            for steps in values:
                more=remain.copy()
                now=changed.copy()
                if any(c+t[e]<1 for c,e in zip(steps,z)):continue
                for c,e in zip(steps,z):
                    if c:
                        y=e&mask
                        more[y]=more.get(y,0)+c
                        now[e]=c
                new.append((more,now))
        data=new
        assert data
    assert all(not r for r,d in data)
    return [d for r,d in data]


def enumerate_circles(n,E,L,R,u,v,w):
    t=arcs(n,w)
    assert t.keys()==E
    phi=tight(n,E,L,R,u,v,t)
    edges=possible(n,E,t,phi)
    choices=[block_options(n,t,phi,b) for b in blocks(n,edges)]
    assert prod(map(len,choices))<=5000
    seen=set()
    numbers=Counter()
    counts=Counter()
    for options in product(*choices):
        change={e:d for o in options for e,d in o.items()}
        key=tuple(sorted(change.items()))
        assert key not in seen
        seen.add(key)
        total=t.copy()
        total.update(change)
        word=witness(n,total) if n>1 else w
        assert len(word)==len(w) and min(total.values())>=1
        delta=word.count(50)-word.count(49)
        z,br,num=word_counts(word,n)
        assert z==len(E)
        counts[delta]+=1
        numbers[delta]+=num
    assert all(numbers[i]==numbers[-i] for i in numbers)
    return [(n,len(w),d,counts[d],numbers[d]) for d in sorted(numbers)]


def brute(n,E,period):
    assert period<=20
    answer=Counter()
    for i in range(1<<(period-1)):
        w=f"{i:0{period}b}".encode().translate(bytes.maketrans(b"01",b"12"))
        if any(w[j:]+w[:j]<w for j in range(1,period)):continue
        if arcs(n,w).keys()==E:answer[w.count(50)-w.count(49)]+=1
    return answer


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=52)
    p.add_argument("--write",action="store_true")
    p.add_argument("--extended",action="store_true")
    p.add_argument("--cert",type=Path,default=DATA/"cover_tours.txt.gz")
    a=p.parse_args()
    assert 1<=a.through<=52 and (not a.write or a.through==52)
    values=[]
    with (gzip.open if a.cert.suffix==".gz" else open)(a.cert,"rb") as f:
        for n,E,L,R in language(a.through):
            row=list(map(int,next(f).split(b",")))
            u,v=[list(map(int,next(f).split())) for _ in range(2)]
            next(f)
            local=next(f).strip()
            next(f)
            next(f)
            assert row[0]==n and row[1]==len(E) and len(local)==row[4]
            result=enumerate_circles(n,E,L,R,u,v,local)
            if n<=(6 if a.extended else 4):
                assert brute(n,E,len(local))=={d:num for j,t,d,k,num in result}
            if n in (6,26,52):
                print(n,*result)
                print("Total",sum(r[-1] for r in result),flush=True)
            values.extend(result)
    lines=(DATA/"balance_counts.csv").read_text().splitlines()
    assert [list(map(int,x.split(","))) for x in lines[1:len(values)+1]]==[
        [j,d,k] for j,t,d,k,num in values]
    content="n,period,excess,vectors,circles\n"+"".join(",".join(map(str,r))+"\n" for r in values)
    path=DATA/"shortest_circles.csv"
    if a.write:path.write_text(content)
    assert path.read_text().startswith(content)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
