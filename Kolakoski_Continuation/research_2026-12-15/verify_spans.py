#!/usr/bin/env python3
"""First locations of shortest spans in W. Check projected hits and lift the cuts."""
from argparse import ArgumentParser
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from subprocess import Popen, PIPE
from verify_index import CAP, TOP, PATH, SUM_END, EARLIER
from verify_complexity import DATA, rows, compare, extend

HITS = "target,ordinal,image,digit,phase"
QUERIES = "operation,argument,result"
POSITIONS = "h,through_length,distance,target,ordinal,image,first,second,lower"
SPLIT = 26
LARGE = 31


class Queries:
    def __init__(self,binary,archive,depth,index=PATH):
        if index==PATH:
            self.top,self.cap = TOP,CAP
        else:
            from long_index import check
            self.top,self.cap = check(index,False)
        self.proc = (Popen([binary,"--data",index,"--depth",str(depth),"batch"],
                           stdin=PIPE,stdout=PIPE,text=True) if binary else None)
        self.claims = {} if not archive else {
            (r["operation"],int(r["argument"])):int(r["result"]) for r in rows(archive)}
        self.records = []

    def close(self):
        if self.proc:
            self.proc.stdin.close()
            self.proc.stdout.close()
            assert self.proc.wait()==0

    def evaluate(self,*query):
        p = self.proc
        print(*query,file=p.stdin,flush=True)
        line = p.stdout.readline()
        assert line and line.endswith("\n")
        return line.strip()

    @lru_cache(maxsize=None)
    def get(self,op,n):
        assert 0<=n<=(self.top if op=="cut" else SUM_END)
        if self.proc:
            m = int(self.evaluate(op,n))
        else:
            m = self.claims[op,n]
        if not n:
            assert not m
        if op=="sum":
            assert n<=m<=2*n
        else:
            assert op=="cut" and n<=m<=self.cap
        self.records.append((op,n,m))
        return m

    def check_span(self,r,start):
        if not self.proc:
            return
        x = bytes(map(int,r["letters"]))
        for _ in range(int(r["h"])):
            x = extend(x,2)
        width = int(r["width"])
        w = bytes(map(int,self.evaluate("digits",0,width)))
        x += w
        assert x[:width]==w and len(x)==width+int(r["distance"])
        assert start+len(x)<=self.cap
        for k in range(0,len(x),1<<23):
            part = x[k:k+(1<<23)]
            assert bytes(map(int,self.evaluate("digits",start+k,len(part))))==part


def read_raw(early,late):
    found = []
    for f in (early,late):
        if f:
            for r in rows(f):
                assert ",".join(r)==HITS
                found.append(tuple(map(int,r.values())))
    return found


def calculate(targets,hits,q,pilot=False):
    limit = max(int(r["h"]) for r in targets.values())
    sets = defaultdict(list)
    for item in hits:
        key,p,z,b,f = item
        assert key==0 or key in targets
        assert 0<=p<TOP and p<=z<CAP and b in (1,2)
        assert f%4==2*(1-p%2)
        if sets[key]:
            prior = sets[key][-1]
            assert prior[1]<p and prior[2]<z
        sets[key].append(item)
    if not pilot:
        known = [(int(r["ordinal"]),int(r["position"])) for r in rows(DATA/"repeat_hits.csv")
                 if int(r["height"])==LARGE and int(r["width"])]
        assert [(p,z) for _,p,z,b,f in sets[0] if p and p<EARLIER[0]]==known
        assert sets[0][0]==(0,0,0,2,(2<<LARGE)-2)
        assert all(b==2 and f==(2<<LARGE)-2 for _,p,z,b,f in sets[0])
        print(f"Recovered all {len(known)} positive controls through the original cutoff.")
    pairs = defaultdict(list)
    common = {}
    tests = defaultdict(list)
    for key,r in targets.items():
        H,h,F,s,L,m,width = (int(r[k]) for k in
                ("height","h","phase","seed","left","distance","width"))
        d = SPLIT if H<=SPLIT else LARGE
        mask = (2<<min(d,H))-2
        if H<=SPLIT:
            assert sets[key] and sets[key][-1][1]>=3
            assert all(a[1]<3 for a in sets[key][:-1])
        else:
            # Projections that agree through 31 must give identical lists.
            ix = (mask,F&mask,s)
            a = [e[1:] for e in sets[key]]
            assert a==common.setdefault(ix,a)
        valid = []
        for _,p,z,seed,f in sets[key]:
            assert (not s or seed==s) and f<=((2<<d)-2) and f&mask==F&mask
            if H<d:
                # The earliest driver ordinal gives the earliest S^H(p).
                # The low-height scanner reports S^26(p), not S^H(p).
                y,u = p,0
                for j in range(d):
                    u |= (1-y%2)<<(j+1)
                    y = q.get("sum",y)
                    if j+1==H:
                        value = y
                assert (y,u)==(z,f)
            else:
                value = z
            if H>d:
                # An image below the end of the index has S^(H-31)(p)<q.top.
                # Stop on the first wrong parity or an exit from the index.
                y = p
                for j in range(d,H):
                    if ((F>>(j+1))&1)!=1-value%2:
                        value = -1
                        break
                    y = q.get("sum",y)
                    if y>=q.top:
                        value = -2
                        break
                    value = q.get("cut",y)
                tests[h].append(value)
            if value>=L:
                valid.append((value-L,key,p,value))
                if H<=d:
                    break
        if H<=d:
            assert valid
        if valid:
            record = min(valid)
        else:
            # A driver at or beyond TOP can precede the end of a larger
            # directory. Include this possibility in the exclusion.
            y = TOP
            for _ in range(H-LARGE):
                if y>=q.top:
                    break
                y = q.get("sum",y)
            cutoff = q.cap if y>=q.top else q.get("cut",y)
            record = (cutoff-L,key,-1,-1)
        pairs[h].append((m,width,record))
    for h in range(1,limit+1):
        data = pairs[h]
        assert len({(m,w) for m,w,t in data})==1
        m,width,_ = data[0]
        first,key,p,z = min(t for _,_,t in data)
        if z>=0:
            q.check_span(targets[key],first)
            result = (h,width,m,key,p,z,first,first+m,first)
        else:
            result = (h,width,m,key,-1,-1,-1,-1,first)
        if tests[h]:
            t = tests[h]
            print(f"Height {h}, {len(t)} projected, {t.count(-1)} failed, "
                  f"{t.count(-2)} beyond cutoff, {sum(a>=0 for a in t)} within range.")
        yield result


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--binary",type=Path)
    p.add_argument("--index",type=Path,default=DATA/"word_index_long.bin")
    p.add_argument("--depth",type=int,default=21)
    p.add_argument("--write",action="store_true")
    p.add_argument("--early",type=Path)
    p.add_argument("--late",type=Path)
    p.add_argument("--pilot",action="store_true")
    p.add_argument("--out",type=Path,default=DATA)
    a = p.parse_args()
    assert not a.write or (a.binary and a.early and (a.late or a.pilot))
    assert not a.pilot or a.out.resolve()!=DATA.resolve()
    targets = {i:r for i,r in enumerate(rows(DATA/"spacing_targets.csv"),1)
               if not a.pilot or int(r["height"])<=SPLIT}
    qfile = a.out/"span_queries.csv"
    raw = a.out/"span_hits.csv"
    scan = read_raw(a.early or raw,a.late)
    compare(raw,HITS,scan,a.write)
    q = Queries(a.binary,None if a.write else qfile,a.depth,PATH if a.pilot else a.index)
    try:
        results = list(calculate(targets,scan,q,a.pilot))
        compare(qfile,QUERIES,q.records,a.write)
        compare(a.out/"span_first.csv",POSITIONS,results,a.write)
        firsts = [t for t in results if t[5]>=0]
        print(f"Verified {len(firsts)} first spans, {len(scan)} rows and {len(q.records)} queries.")
    finally:
        q.close()


if __name__=="__main__":
    main()
