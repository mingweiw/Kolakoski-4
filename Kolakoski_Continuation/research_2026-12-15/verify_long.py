#!/usr/bin/env python3
"""Replay ordinary and lifted cuts, ranks and consecutive digits in the long reader."""
from argparse import ArgumentParser
from pathlib import Path
from subprocess import Popen, PIPE
from functools import lru_cache
from long_index import check, cuts
from verify_index import CAP, TOP, PATH, SUM_END
from verify_complexity import rows, extend, DATA


class Reader:
    def __init__(self,binary,directory,depth):
        self.p=Popen([binary,"--data",directory,"--depth",str(depth),"batch"],
                     stdin=PIPE,stdout=PIPE,text=True)
        print("bounds",file=self.p.stdin,flush=True)
        self.cap=int(self.p.stdout.readline().split()[1])
        self.rank=int(self.p.stdout.readline().split()[1])
        self.count=0

    @lru_cache(maxsize=4096)
    def query(self,*args):
        print(*args,file=self.p.stdin,flush=True)
        s=self.p.stdout.readline().strip()
        self.count+=1
        return s if args[0]=="digits" else int(s)

    def close(self):
        self.p.stdin.close()
        self.p.stdout.close()
        assert self.p.wait()==0


def sample(ceiling,n):
    return sorted({0,1,ceiling-1,ceiling,
                   *(ceiling*i//n for i in range(1,n))})


def verify(binary,path,depth,files,n):
    top,z=check(path)
    reader=Reader(binary,path,depth)
    orig=Reader(binary,PATH,max(18,depth-1))
    a,b=reader.query,orig.query
    assert reader.cap==z>=orig.cap==CAP and reader.rank>=orig.rank==SUM_END
    assert a("cut",top)==z
    for t in sample(TOP,n):
        assert a("cut",t)==b("cut",t)
    for v in sample(CAP-257,n):
        assert a("digits",v,257)==b("digits",v,257)
    for u in sample(SUM_END,n):
        assert a("sum",u)==b("sum",u)
    orig.close()
    print(f"Matched {orig.count} queries in the original reader.",flush=True)
    for row in rows(DATA/"lag_lifts.csv"):
        _,p,x,q,y,f=map(int,row.values())
        assert a("cut",p)==x and a("sum",p)==q and a("cut",q)==y and a("sum",x)==y
    print("Matched the recorded lifts.",flush=True)
    # Check the exact integral relation at previously unindexed sites.
    for t in sample(reader.rank-513,n):
        x=a("sum",t)
        w=bytes(map(int,a("digits",t,513)))
        out=extend(w,2-t%2)
        assert a("sum",t+513)==x+len(out)
        if x+len(out)<=reader.cap:
            assert a("digits",x,len(out))=="".join(map(str,out))
        else:
            assert t+513>=reader.rank-1
    print("Run expansions and rank differences agree.",flush=True)
    for j,path in enumerate(files,1):
        count=0
        for i,(t,x,f) in enumerate(cuts(path)):
            if i%max(1,1_100_000//n)==0:
                assert a("cut",t)==x
                if x<=reader.rank:
                    assert a("sum",x)==a("cut",a("sum",t))
                count+=1
        assert a("cut",t)==x
        print(f"Pass {j}, {count+1} samples and endpoint checks.",flush=True)
    reader.close()
    print(f"Passed {reader.count} queries through {reader.cap} sites.")


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("index",type=Path)
    p.add_argument("cuts",type=Path,nargs="*")
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("-n",type=int,default=13)
    a=p.parse_args()
    verify(a.binary,a.index,a.depth,a.cuts,a.n)
