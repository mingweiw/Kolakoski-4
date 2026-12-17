#!/usr/bin/env python3
"""Earliest witnesses of the four-thirds list. Compare the recorded targets with W itself."""
from argparse import ArgumentParser
from collections import defaultdict
from pathlib import Path
from verify_index import PATH
from verify_index_images import IndexReader
from verify_complexity import compare, rows, DATA
from verify_period_lengths import BEST,HITS,DIG,Sums,factor
from verify_thirds import harvest,targets,reduced

RAW="target,ordinal,image,digit,phase"


def scan(keys,small,large,reader):
    s=[tuple(map(int,t.split())) for t in small.read_text().splitlines()]
    assert len(s)==sum(z[1]<=26 for z in keys)
    log=defaultdict(list)
    for row in rows(large):
        assert ",".join(row)==RAW
        i,t,y,b,f=map(int,row.values())
        assert 1<=i<=len(keys)
        p,h,phase,seed,left,n,j=keys[i-1]
        assert 27<=h<=30 and (not seed or b==seed)
        assert phase==f&((2<<h)-2) and f%4==2*(1-t%2)
        assert not log[i] or log[i][-1][0]<t
        assert not log[i] or log[i][-1][0]<3
        log[i].append((t,y,f))
    out=[]
    raw=iter(s)
    for i,(p,h,phase,seed,left,n,j) in enumerate(keys,1):
        if h<=26:
            t,cut,a=next(raw)
        else:
            assert log[i] and log[i][-1][0]>=3
            for t,y,f in log[i]:
                assert reader.ask("image",t,31)==(y,f)
                cut,flag=reader.ask("image",t,h)
                assert flag==phase
                a=cut-left
                if a>=0:
                    break
            assert a>=0
        assert t>=0 and cut>=t and cut==a+left and a>=0
        out.append((p,n,j,h,phase,seed,left,t,cut,a))
    return out


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--index",type=Path,help="word_index executable")
    p.add_argument("--depth",type=int,default=22)
    p.add_argument("--small",type=Path)
    p.add_argument("--large",type=Path)
    p.add_argument("--extended",action="store_true")
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    path=a.data
    assert (a.small is None)==(a.large is None)
    if a.write:
        assert a.small and a.index
    keys=list(map(lambda r:tuple(map(int,r.values())), rows(path/"third_targets.csv")))
    assert len(keys)==1422
    rd=IndexReader(a.index,PATH,a.depth) if a.index else None
    if a.small:
        assert rd
        hits=scan(keys,a.small,a.large,rd)
        compare(path/"third_hits.csv",HITS,hits,a.write)
    else:
        hits=[tuple(map(int,z.values())) for z in rows(path/"third_hits.csv")]
    assert len(hits)==len(keys)
    # Earlier computation covered every lag up to 1024 and all those with n/p >= .41.
    earlier={tuple(map(int,z.values())) for z in rows(DATA/"period_hits.csv")}
    overlap=[t for t in hits if t[0]<=1024 or 100*t[1]>=41*t[0]]
    assert set(overlap)=={t for t in earlier if 3*t[1]>=t[0]}
    print("Hits shared with earlier calculation:",len(overlap),flush=True)
    words={}
    if rd:
        start=reduced((path/"third_roots.txt").read_bytes())
        states=(tuple(map(int,z.values())) for z in rows(path/"third_states.csv"))
        d,c=harvest(start,states)
        assert list(targets(d,c))==keys
        words={p:sorted(group) for p,(n,group) in d.items()}
    samples=Sums()
    samples.generate(1<<21)
    prefix=bytes(samples.letters[:1<<21])
    appearances=defaultdict(list)
    results=[]
    total=0
    for line,request in zip(hits,keys):
        p,n,j,h,phase,seed,left,t,cut,x=line
        assert (p,h,phase,seed,left,n,j)==request
        assert t>=0 and x>=0 and x+left==cut and cut>=t and x+p+n<1<<55
        assert phase%4==2*(1-t%2)
        assert j==len(appearances[p,n])+1
        appearances[p,n].append(x)
        if rd:
            w=factor(words[p][j-1],n)
            assert w[:n]==w[p:]
            if a.extended:
                assert rd.ask("image",t,h)==(cut,phase)
                if seed:
                    assert rd.ask("digits",t,1)==str(seed)
            z=rd.ask("digits",max(x-1,0),p+n+1+(x>0))
            if x:
                assert z[0]!=z[p]
                z=z[1:]
            assert z[-1]!=z[n]
            assert z[:-1]==w.translate(DIG).decode()
            total+=p+n
            if x+p+n<=len(prefix) and (p<=55 or j==1):
                assert prefix.find(w)==x
            if j==1 and p>=300000:
                print("Read lag",p,"match",n,"at",x,flush=True)
    if rd:
        rd.close()
        print("Read",total,"digits inside the matching words plus neighboring checks.")
    for (p,n),locations in sorted(appearances.items()):
        assert len(locations)==len(set(locations))
        K=b"\1"+prefix[:p+n-1]
        assert len(K)==p+n
        first=0 if K[:n]==K[p:] else min(locations)+1
        results.append((p,n,len(locations),min(locations),first,max(locations)))
    assert len(results)==len({r[0] for r in results})==347
    assert results[-1][:3]==(592669,202631,4)
    assert sum(z[2]*(z[0]+z[1]) for z in results)==84426226
    assert {p for p,n,c,w,k,last in results if k==0}=={4}
    assert sum(z[3]<=26 for z in hits)==1270
    assert sorted((t,sum(r[2]==t for r in results)) for t in {r[2] for r in results})==[
        (2,11),(4,324),(8,11),(16,1)]
    for i,(size,p) in enumerate(((345189141983836,592645),(345189141983837,592645),
                                 (827294727163257,592669)),3):
        assert max((r[i]+r[0]+r[1],r[0]) for r in results)==(size,p)
        print("Prefix length for column",BEST.split(",")[i],size,"at",p)
    compare(path/"four_thirds.csv",BEST,results,a.write)
    prev=[tuple(map(int,r.values())) for r in rows(DATA/"three_halves.csv")]
    assert [r for r in results if 2*r[1]>=r[0]]==prev
    print(len(results),"periods with",len(hits),"optimal words. Last:",results[-1])
    print("Latest first appearance:",max(r[-1] for r in results))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
