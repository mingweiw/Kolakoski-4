#!/usr/bin/env python3
"""Enumerate count vectors of all shortest locally smooth circles by digit excess."""
import argparse
from collections import Counter, defaultdict
from pathlib import Path
import gzip
import heapq
from verify_tours import DATA,language,tape


def arcs(n,w):
    mask=(1<<n)-1
    x=0
    for d in w[:n-1]:x=2*x+d-49
    t=Counter()
    for d in w[n-1:]+w[:n-1]:
        x=(2*x+d-49)&mask
        t[x]+=1
    return t


def tight(n,E,L,R,u,v,t):
    m=(1<<(n-1))-1
    assert len(u)==len(L)==len(R)==len(v)
    if not L:
        assert set(t.values())=={1}
        return {}
    q=[(-a,x) for x,a in zip(L,u)]
    heapq.heapify(q)
    phi={}
    while q:
        d,x=heapq.heappop(q)
        if x in phi:continue
        phi[x]=d
        for z in (2*x,2*x+1):
            if z in E and z&m not in phi:heapq.heappush(q,(d+1,z&m))
    assert all(phi[x]<=-a for x,a in zip(L,u)) and all(phi[y]>=b for y,b in zip(R,v))
    assert len(E)+sum(u)+sum(v)==sum(t.values())
    assert sum(phi[y] for y in R)-sum(phi[x] for x in L)==sum(u)+sum(v)
    assert all(phi[e&m]-phi[e>>1]<=1 and
               (t[e]==1 or phi[e&m]-phi[e>>1]==1) for e in E)
    return phi


def possible(n,E,t,phi):
    # An extra copy can be sent forward along any tight arc, and
    # backward along a tight arc carrying a positive surplus. Changes
    # can only occur inside strong components of this residual graph.
    mask=(1<<(n-1))-1
    if not phi:return []
    edges=[]
    f=defaultdict(list)
    g=defaultdict(list)
    for e in E:
        x,y=e>>1,e&mask
        if phi[y]!=phi[x]+1:continue
        edges.append(e)
        f[x].append(y)
        g[y].append(x)
        if t[e]>1:
            f[y].append(x)
            g[x].append(y)
    seen=set()
    order=[]
    for x in f:
        if x in seen:continue
        stack=[(x,0)]
        seen.add(x)
        while stack:
            y,i=stack[-1]
            if i==len(f.get(y,())):
                order.append(y)
                stack.pop()
            else:
                z=f[y][i]
                stack[-1]=(y,i+1)
                if z not in seen:
                    stack.append((z,0))
                    seen.add(z)
    comp={}
    for x in reversed(order):
        if x in comp:continue
        comp[x]=x
        q=[x]
        for y in q:
            for z in g.get(y,()):
                if z not in comp:
                    comp[z]=x
                    q.append(z)
    return [e for e in edges if comp[e>>1]==comp[e&mask]]


def blocks(n,edges):
    # Undirected biconnected components of the remaining tight edges.
    mask=(1<<(n-1))-1
    adj=defaultdict(list)
    for e in edges:
        x,y=e>>1,e&mask
        adj[x].append((y,e))
        adj[y].append((x,e))
    disc={}
    low={}
    pending=[]
    for root in adj:
        if root in disc:continue
        disc[root]=low[root]=len(disc)
        stack=[(root,-1,iter(adj[root]))]
        while stack:
            x,parent,it=stack[-1]
            z=next(it,None)
            if z is None:
                stack.pop()
                if parent<0:continue
                p=stack[-1][0]
                low[p]=min(low[p],low[x])
                if low[x]>=disc[p]:
                    block=[pending.pop()]
                    while block[-1]!=parent:block.append(pending.pop())
                    if len(block)>1:yield block
                continue
            y,e=z
            if e==parent:continue
            if y in disc:
                if disc[y]<disc[x]:
                    low[x]=min(low[x],disc[y])
                    pending.append(e)
            else:
                pending.append(e)
                disc[y]=low[y]=len(disc)
                stack.append((y,e,iter(adj[y])))
        assert not pending


def polynomial(n,block,t,phi):
    # Sweep in increasing potential. Pending changes are net incoming
    # changes at unprocessed vertices. The optional witness maximizes
    # digit excess in this block and is stored as a persistent list.
    mask=(1<<(n-1))-1
    out=defaultdict(list)
    vertices=set()
    for e in block:
        x,y=e>>1,e&mask
        vertices.update((x,y))
        out[x].append(e)
    dim=len(block)-len(vertices)+1
    # A directed chain with one incoming and one outgoing arc at
    # every internal vertex carries one common change in surplus.
    # Use its smallest current surplus as the nonnegativity bound.
    need=Counter(e&mask for e in block)
    nodes={x for x in vertices if need[x]!=1 or len(out[x])!=1}
    paths={}
    for x in nodes:
        for e in out[x]:
            chain=[e]
            y=e&mask
            while y not in nodes:
                q=out[y][0]
                chain.append(q)
                y=q&mask
            paths[e]=(y,min(t[q]-1 for q in chain),
                      sum(1 if q&1 else -1 for q in chain),chain)
    assert sum(len(a[3]) for a in paths.values())==len(block)
    # Pick ready vertices favouring edges with a nearby merge.
    topo=[]
    todo={x:need[x] for x in nodes}
    levels=Counter()
    while todo:
        def priority(x):
            change=sum(not levels[paths[q][0]] for q in out[x])-(levels[x]>0)
            return (change,len(out[x])-need[x],phi[x],x)
        x=min((x for x,d in todo.items() if not d),key=priority)
        del todo[x]
        for e in out[x]:
            y=paths[e][0]
            todo[y]-=1
            levels[y]+=1
        topo.append(x)
    states={():({0:1},None,0)}
    peak=1
    for x in topo:
        data=out[x]
        result={}
        for key,(prior,history,best) in states.items():
            rem=dict(key)
            incoming=rem.pop(x,0)
            total=incoming+sum(paths[e][1] for e in data)
            if total<0:continue
            if len(data)==0:
                choices=[()] if total==0 else []
            elif len(data)==1:choices=[(total,)]
            else:
                assert len(data)==2
                choices=((i,total-i) for i in range(total+1))
            for split in choices:
                now=rem.copy()
                answer=history
                inc=0
                for e,c in zip(data,split):
                    y,base,charge,chain=paths[e]
                    change=c-base
                    if not change:continue
                    now[y]=now.get(y,0)+change
                    if not now[y]:del now[y]
                    inc+=change*charge
                    answer=(e,change,answer)
                new=tuple(sorted(now.items()))
                if new in result:
                    p,h,b=result[new]
                    if best+inc>b:result[new]=(p,answer,best+inc)
                else:
                    p=Counter()
                    result[new]=(p,answer,best+inc)
                for d,c in prior.items():p[d+inc]+=c
        states=result
        peak=max(peak,len(states))
        assert peak<=200000
    assert set(states)=={()}
    values,node,high=states[()]
    assert high==max(values) and 0 in values
    chosen={}
    while node:
        e,q,node=node
        for h in paths[e][3]:chosen[h]=q
    return dim,peak,values,chosen


def witness(n,counts):
    mask=(1<<(n-1))-1
    remaining=counts.copy()
    stack=[next(iter(counts))>>1]
    text=bytearray()
    while stack:
        x=stack[-1]
        if remaining[2*x]:e=2*x
        elif remaining[2*x+1]:e=2*x+1
        else:
            stack.pop()
            if stack:text.append(49+(x&1))
            continue
        remaining[e]-=1
        stack.append(e&mask)
    text.reverse()
    assert arcs(n,text)==counts
    return bytes(text)


def profile(n,E,L,R,u,v,w):
    t=arcs(n,w)
    assert t.keys()==E and w.count(49)==w.count(50)
    phi=tight(n,E,L,R,u,v,t)
    z=possible(n,E,t,phi)
    hist=Counter({0:1})
    dim=parts=peak=0
    changed=t.copy()
    for block in blocks(n,z):
        d,p,r,chosen=polynomial(n,block,t,phi)
        dim+=d
        parts+=1
        peak=max(peak,p)
        new=Counter()
        for i,a in hist.items():
            for j,b in r.items():new[i+j]+=a*b
        hist=new
        for e,delta in chosen.items():changed[e]+=delta
    assert all(hist[i]==hist[-i] for i in hist)
    assert bool(dim)==(sum(hist.values())>1)
    assert min(changed.values())>=1 and sum(changed.values())==len(w)
    mx=max(hist)
    best=witness(n,changed) if mx else w
    assert best.count(50)-best.count(49)==mx
    summary=(n,len(E),len(w),dim,parts,peak,sum(hist.values()),mx,hist[0])
    return summary,hist,best



def run(cert,through,write,trial):
    table=[]
    totals=[]
    first=True
    read=gzip.open if cert.suffix==".gz" else open
    with read(cert,"rb") as f:
        for n,E,L,R in language(through):
            row=list(map(int,next(f).split(b",")))
            u,v=[list(map(int,next(f).split())) for _ in range(2)]
            free=next(f).strip()
            local=next(f).strip()
            next(f)
            next(f)
            assert (n,len(E),len(L),len(free),len(local))==tuple(row[:5])
            assert free.count(49)==free.count(50)
            stats,a,best=profile(n,E,L,R,u,v,local)
            table.append(stats)
            for d,r in sorted(a.items()):totals.append((n,d,r))
            if stats[3] or n%25==0:print(*stats,flush=True)
            if max(a) and first:
                print("First asymmetry",n,sorted(a.items()),flush=True)
                assert n==52
                if not trial:
                    target=DATA/"unbalanced52.txt"
                    if write:target.write_bytes(best+b"\n")
                    ref=target.read_bytes().strip()
                    assert len(ref)==len(local) and tape(ref,n,True)==E
                    assert ref.count(50)-ref.count(49)==max(a)
                first=False
    if not trial:
        for name,header,values in (
           ("balance","n,words,period,dimension,blocks,peak_states,vectors,max_excess,balanced",table),
           ("balance_counts","n,excess,vectors",totals)):
            p=DATA/(name+".csv")
            text=header+"\n"+"".join(",".join(map(str,t))+"\n" for t in values)
            if write:p.write_text(text)
            assert p.read_text().startswith(text)
    print("Checked through",through,"varying",sum(v[3]>0 for v in table),
          "unbalanced",sum(v[7]>0 for v in table))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=65)
    p.add_argument("--write",action="store_true")
    p.add_argument("--trial",action="store_true")
    p.add_argument("--cert",type=Path,default=DATA/"cover_tours.txt.gz")
    a=p.parse_args()
    if not 1<=a.through<=300 or a.write and (a.trial or a.through<52):p.error("out of range")
    run(a.cert,a.through,a.write,a.trial)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
