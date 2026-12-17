#!/usr/bin/env python3
"""Count optimal local word-count vectors throughout each full-cost interval."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
from pathlib import Path
import subprocess
from canonical_cycle import DATA


def component(r,end,rank,pairs,vertices,edges):
    """Counts indexed by (first failing order, signed excess of twos)."""
    phi={}
    def put(d,x,i):
        assert d.setdefault(x,i)==i
    lower={}
    target={}
    outgoing=defaultdict(dict)
    limit={}
    for x,k,y,c,t,v,m,p in edges:
        assert k in (0,1) and c>0 and abs(t)<=c and (c-t)%2==0
        assert k not in outgoing[x]
        put(phi,x,p)
        put(phi,y,p+c)
        put(limit,v,m)
        outgoing[x][k]=(y,t,k and m>r)
        if k==0:
            assert v==x
            lower[x]=int(m>r)
        elif m>r:
            assert v==y
            put(target,y,x)
    assert len(phi)==vertices and rank==len(edges)-vertices+1
    swaps=Counter()
    for y in target:
        if y&1 or y+1 not in target:continue
        x,u=target[y],target[y+1]
        if not lower.get(x) or not lower.get(u):continue
        assert outgoing[x][0][0]==y+1 and outgoing[u][0][0]==y
        swaps[min(limit[v] for v in (y,y+1,x,u))]+=1
    assert sum(swaps.values())==pairs
    # Tight forward edges strictly increase the potential. Keep the net
    # change at every unfinished target and the change of its incoming
    # uncontracted stay. Omitted edges have fixed counts.
    states={():Counter({(end+1,0):1})}
    for x in sorted(phi,key=lambda z:(phi[z],z)):
        out=outgoing[x]
        new=defaultdict(Counter)
        for key,hist in states.items():
            pending={v:(i,j) for v,i,j in key}
            net,in_stay=pending.pop(x,(0,0))
            for delta in range(-lower.get(x,0),net+1):
                if (delta and 0 not in out) or (net-delta and 1 not in out):continue
                # At a newly protected center there must be one more
                # change out than stays in, tight at the reference.
                death=end+1
                if delta<in_stay and limit.get(x,0)>r:death=limit[x]
                todo=pending.copy()
                charge=0
                for k,(y,t,mark) in out.items():
                    u=delta if k==0 else net-delta
                    if not u:continue
                    charge+=t*u
                    a,b=todo.get(y,(0,0))
                    a+=u
                    if mark:b+=u
                    if a or b:todo[y]=(a,b)
                    else:todo.pop(y,None)
                dest=new[tuple(sorted((v,i,j) for v,(i,j) in todo.items()))]
                for (last,bias),a in hist.items():
                    dest[min(death,last),bias+charge]+=a
        states=new
    assert set(states)=={()} and states[()][end+1,0]>=1
    return states[()],swaps


def read_face(lines,params,verbose=False):
    h,lo,hi,T,r,balanced,only,exact,dim,pairs=params
    pieces=[]
    boxes=Counter()
    header=last=None
    for row in lines:
        typ,*numbers=row.split()
        z=list(map(int,numbers))
        assert last is None
        if typ=="C":
            assert len(z)==3 and z[0]>z[1]
            header=(*z,[])
            pieces.append(header)
        elif typ=="E":
            assert header and len(z)==8
            header[-1].append(z)
        elif typ=="B":
            m,f=z
            assert m>r and f>0 and m not in boxes
            boxes[m]=f
        elif typ=="T":
            last=z
        else:raise ValueError(typ)
    assert last==[r,T,dim,pairs,int(r<balanced),len(pieces)]
    assert sum(boxes.values())+sum(z[0] for z in pieces)==dim
    assert sum(boxes.values())+sum(z[1] for z in pieces)==pairs
    general=[]
    inside=Counter()
    events={r,hi+1}|set(boxes)
    for i,piece in enumerate(pieces):
        profile,swaps=component(r,hi,*piece)
        general.append(profile)
        if verbose:print(h,i,piece[:3],sorted(profile.items()),flush=True)
        inside.update(swaps)
        events.update(swaps)
        events.update(v for v,b in profile)
    # Write number = odd * 2**exponent. Only multiply out the short factors.
    a=sum(boxes.values())
    b=sum(inside.values())
    cuts=sorted(x for x in events if x<=hi+1)
    rows=[]
    for n,stop in zip(cuts,cuts[1:]):
        a-=boxes[n]
        b-=inside[n]
        prod=Counter({0:1})
        for profile in general:
            nxt=Counter()
            for e,c in prod.items():
                for (s,i),v in profile.items():
                    if s>n:nxt[e+i]+=c*v
            prod=nxt
        assert prod[0]>=2**b and all(c==prod[-e] for e,c in prod.items())
        # Independent checks of the three thresholds.
        for j in (n,stop-1):
            assert (len(prod)==1)==(j>=balanced)
            assert (sum(prod.values())==2**b)==(j>=only)
            assert (sum(prod.values())==1 and a==0)==(j>=exact)
        for e,c in sorted(prod.items()):
            d=(c&-c).bit_length()-1
            rows.append((h,n,stop-1,a+b,e,a+d,c>>d))
    assert rows and rows[0][1]==r and rows[-1][2]==hi
    return rows


def load(path):
    with path.open() as f:return list(csv.DictReader(f))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int)
    p.add_argument("--binary",type=Path,help="rebuild components with cover_plateau")
    p.add_argument("--write",action="store_true")
    p.add_argument("--verbose",action="store_true")
    p.add_argument("--path",type=Path,default=DATA)
    p.add_argument("--levels",type=Path,default=DATA/"cover_plateau.csv")
    a=p.parse_args()
    params=[tuple(map(int,list(row.values())[:10])) for row in load(a.levels)]
    if a.through is not None:
        assert 1<=a.through<=len(params)
        params=params[:a.through]
    if a.write and not a.binary:p.error("writing requires --binary")
    doc="h,first,last,swaps,excess,exponent,odd\n"
    traces=""
    f=a.path/"cover_faces.txt.gz"
    if not a.write:saved=gzip.decompress(f.read_bytes()).decode().split("H ")[1:]
    full=defaultdict(dict)
    for row in load(DATA/"balance_counts.csv"):
        n,e,c=map(int,row.values())
        full[n][e]=c
    for h,data in enumerate(params,1):
        assert data[0]==h
        if a.binary:
            block=str(h)+"\n"+subprocess.check_output(
                [a.binary.resolve(),"--faces",str(h),str(data[4])],text=True)
            if not a.write:assert block==saved[h-1]
        else:block=saved[h-1]
        start,*lines=block.splitlines()
        assert int(start)==h
        traces+="H "+block
        rows=read_face(lines,data,a.verbose)
        for n,counts in full.items():
            if data[4]<=n<=data[2]:
                assert counts=={e:m<<p for _,s,t,b,e,p,m in rows if s<=n<=t}
        print("Height",h,"intervals",len(set(z[1] for z in rows)),
              "at first cost",[(e,p,m) for _,s,t,b,e,p,m in rows if s==data[4]],flush=True)
        doc+="".join(",".join(map(str,row))+"\n" for row in rows)
    out=a.path/"cover_faces.csv"
    if a.write:
        f.write_bytes(gzip.compress(traces.encode(),mtime=0))
        out.write_text(doc)
    assert gzip.decompress(f.read_bytes()).decode().startswith(traces)
    assert out.read_text().startswith(doc)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
