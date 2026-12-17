#!/usr/bin/env python3
"""Construct a shortest locally smooth circle with the most possible twos."""
from argparse import ArgumentParser
from collections import Counter
import csv
from itertools import islice
from pathlib import Path
import sys

from canonical_cycle import DATA,expand
from verify_plateau import profiles,graph,dual,link
from verify_tours import language,tape


def improve(adjacency,count):
    size=len(adjacency)
    parent=[None]*size
    best=[0]*size
    todo=set(range(size))
    step=0
    while todo:
        new=set()
        for v in sorted(todo):
            for y,w,e,s in adjacency[v]:
                if (s<0 and count[e]<=1) or best[v]+w<=best[y]:continue
                best[y]=best[v]+w
                parent[y]=v,w,e,s
                new.add(y)
        step+=1
        todo=new
        if step%8:continue
        seen={}
        for root in sorted(new):
            y=root
            while parent[y] and y not in seen:
                seen[y]=root
                y=parent[y][0]
            if seen.get(y)!=root:continue
            start=y
            gain=0
            while True:
                y,w,e,s=parent[y]
                count[e]+=s
                assert count[e]>=1
                gain+=w
                if y==start:break
            assert gain>0
            return gain
    return 0


def extreme(h,n):
    g=graph(h,next(islice(profiles(),h-1,None)),True)
    length,stay,change,back,limit,charge=g
    N=len(length)
    pi=dual(g,n)
    count={}
    adj=[[] for _ in range(N)]
    for x in range(N):
        for k in range(2):
            e=(x,k)
            y,c=link(g,n,x,k)
            count[e]=1+int(not k and limit[x]>n)
            assert pi[y]<=pi[x]+c and (count[e]==1 or pi[y]==pi[x]+c)
            if pi[y]!=pi[x]+c:continue
            w=charge[x]
            if k and limit[stay[x]]<=n:w+=charge[stay[x]]
            adj[x].append((y,w,e,1))
            adj[y].append((x,-w,e,-1))
    gains=[]
    while z:=improve(adj,count):gains.append(z)
    # Euler circuit. Keep the phase list at the seam all ones (bit zero).
    pending=[[k for k in (1,0) for _ in range(count[x,k])] for x in range(N)]
    route=[]
    edges=[]
    x=0
    while pending[x] or route:
        if pending[x]:
            k=pending[x].pop()
            route.append((x,k))
            x=link(g,n,x,k)[0]
        else:
            x,k=route.pop()
            edges.append((x,k))
    assert x==0 and Counter(edges)==count
    driver=[]
    for v,k in reversed(edges):
        assert x==v
        driver.append(1+v%2)
        if k and limit[stay[x]]<=n:driver.append(1+v%2)
        x=link(g,n,v,k)[0]
    assert not x
    for _ in range(h-1):
        assert len(driver)%2==0
        driver=bytearray(expand(driver))
    assert len(driver)==2*3**h
    assert driver.count(2)-driver.count(1)==sum(gains)
    return bytes(v+48 for v in driver),gains


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("order",type=int,nargs="?",default=279)
    p.add_argument("--literal",action="store_true",help="check every word through the requested order")
    p.add_argument("--output",type=Path,help="write the digits to this file")
    a=p.parse_args()
    n=a.order
    with (DATA/"cover_faces.csv").open() as f:
        records=[(int(r["h"]),int(r["excess"])) for r in csv.DictReader(f)
                 if int(r["first"])<=n<=int(r["last"])]
    if not records or max(records)[0]>14:p.error("choose an order in a full-cost range through height 14")
    if a.literal and n>300:p.error("literal check supports orders through 300")
    h,m=max(records)
    word,gains=extreme(h,n)
    print(f"Order {n} at height {h}. Period {len(word)}, gains {gains}, excess {sum(gains)}",file=sys.stderr)
    assert sum(gains)==m
    if a.literal:
        E=next(islice(language(n),n-1,None))[1]
        assert tape(word,n,True)==E
        print("All",len(E),"required windows and no others",file=sys.stderr)
    if a.output:a.output.write_bytes(word+b"\n")


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
