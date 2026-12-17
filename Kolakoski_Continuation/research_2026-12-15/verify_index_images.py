#!/usr/bin/env python3
"""Check intermediate images and phases against literal digits, both directories and compositions."""
from argparse import ArgumentParser
from functools import lru_cache
from pathlib import Path
from subprocess import Popen, PIPE
from early_cuts import Sums
from verify_index import PATH, TOP, CAP
from verify_complexity import DATA
from long_index import check


class IndexReader:
    def __init__(self,binary,directory,depth,K=False):
        args=[binary,"--data",directory,"--depth",str(depth)]
        if K:
            args.append("--k")
        self.p=Popen([*args,"batch"],stdin=PIPE,stdout=PIPE,text=True)
        self.count=0

    @lru_cache(maxsize=256)
    def ask(self,op,*args):
        print(op,*args,file=self.p.stdin,flush=True)
        s=self.p.stdout.readline().strip()
        self.count+=1
        assert s, (op,args)
        if op=="image":
            return tuple(map(int,s.split()))
        if op=="digits":
            return s
        return int(s)

    def close(self):
        self.p.stdin.close()
        self.p.stdout.close()
        assert self.p.wait()==0
        self.ask.cache_clear()


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("--long",type=Path,default=DATA/"word_index_long.bin")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    top,cap=check(a.long,False)
    print("Comparing regular and variable-step directories.")
    old=IndexReader(a.binary,PATH,a.depth-2)
    W=IndexReader(a.binary,a.long,a.depth)
    K=IndexReader(a.binary,a.long,a.depth,True)
    s=Sums()
    tests=0
    for h in range(32):
        for x in (0,1,3,17,29):
            f,y=s.key(x,h)
            expected=y,f&~1
            assert W.ask("image",x,h)==old.ask("image",x,h)==expected
            assert K.ask("image",x+1,h)==(y+1,f&~1)
            assert K.ask("image",0,h)==(0,0)
            tests+=1
    assert W.ask("image",top,31)[0]==cap
    assert old.ask("image",TOP,31)[0]==CAP
    print("Literal chain comparisons:",tests,flush=True)
    for h in range(1,32,1 if a.extended else 4):
        for x in (TOP//2+391,TOP-1,top//2+17,top-1,top):
            y,ph=W.ask("image",x,h)
            assert ph%2==0 and ph<2<<h and ph//2%2==1-x%2
            if x<=TOP:
                assert old.ask("image",x,h)==(y,ph)
            assert K.ask("image",x+1,h)==(y+1,ph)
            v,mask=W.ask("image",x,h-1)
            assert W.ask("sum",v)==y
            assert ph==mask|((1-v%2)<<h)
            t=W.ask("sum",x)
            if t<=top:
                assert W.ask("image",t,h-1)==(y,(ph>>1)&~1)
    for r in (old,W,K):
        print("Checked",r.count,"queries.")
        r.close()


if __name__=="__main__":
    main()
