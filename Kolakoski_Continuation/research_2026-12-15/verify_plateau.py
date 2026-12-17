#!/usr/bin/env python3
"""When does seeing all smooth words locally cost the full exact period?"""
import argparse
from collections import deque
import csv
from pathlib import Path
from circle_graph import masks,regimes
from canonical_cycle import DATA,actions


def profiles():
    # v=2*phase+(digit-1). The first input has no integration yet.
    length=[1,1]
    target=[0,0]
    guard=[0]
    delta=[-1,1]
    while True:
        yield length,target,guard,delta
        # Integrate the first digit once, with low phase bit c,
        # then look up its one or two copies at the previous depth.
        longer=[]
        new=[]
        for v,z in enumerate(length):
            t=target[v]
            longer.extend([z,z+length[2*t+(v&1)]])
            new.extend([2*t+1-(v&1),2*target[2*t+(v&1)]+1-(v&1)])
        delta=[w for v,t in enumerate(target) for w in (delta[v],delta[v]+delta[2*t+(v&1)])]
        guard=[z+guard[t] for z,t in zip(length,target)]
        length,target=longer,new


def graph(h,profile,check=False):
    L,G,U,delta=profile
    m=len(U)-1
    ell=[2+z+U[m^(v>>1)]+U[G[v]] for v,z in enumerate(L)]
    S=[2*g+(v&1) for v,g in enumerate(G)]
    D=[s^1 for s in S]
    back=[-1]*len(S)
    for v,t in enumerate(D):
        assert back[t]==-1
        back[t]=v
    assert 3*sum(L)==2*3**h and sum(delta)==0
    if check:
        assert masks(h)==ell
        a=actions(h-1)
        assert all(g==a[v&1][v>>1] for v,g in enumerate(G))
    return L,S,D,back,ell,delta


def link(g,n,x,k):
    L,S,D,back,ell,delta=g
    if k==0:return D[x],L[x]
    if k==1:
        t=S[x]
        return (D[t],L[x]+L[t]) if ell[t]<=n else (t,L[x])
    assert k==2
    t=back[x]
    if ell[t]>n:return t,-L[t]


def swaps(g,n):
    L,S,D,back,ell,delta=g
    return [x for x in range(0,len(L),2) if
            min(ell[v] for v in (x,x+1,back[x],back[x+1]))>n]


def dual(g,n):
    L,S,D,back,ell,delta=g
    N=len(L)
    d=[0]*N
    todo=deque()
    active=bytearray(N)
    for v in range(N):
        if ell[v]>n:
            todo.append(D[v])
            active[D[v]]=1
    steps=0
    while todo:
        v=todo.popleft()
        active[v]=0
        steps+=1
        for i in range(3):
            move=link(g,n,v,i)
            if move is None:continue
            t,z=move
            if d[v]+z>=d[t]:continue
            d[t]=d[v]+z
            if active[t]:continue
            active[t]=1
            todo.append(t)
        assert steps<100*N
    return d


def dimension(g,n):
    L,S,D,back,ell,delta=g
    N=len(L)
    pi=dual(g,n)
    edges=[[] for v in range(N)]
    rev=[[] for v in range(N)]
    order=[]
    for v in range(N):
        for k in range(3):
            move=link(g,n,v,k)
            if move is None:continue
            t,z=move
            assert pi[t]<=pi[v]+z
            if pi[t]==pi[v]+z:
                edges[v].append((t,k))
                rev[t].append(v)
    seen=set()
    for root in range(N):
        if root in seen:continue
        todo=[(root,0)]
        seen.add(root)
        while todo:
            v,k=todo[-1]
            if k==len(edges[v]):
                order.append(v)
                todo.pop()
                continue
            t,_=edges[v][k]
            todo[-1]=(v,k+1)
            if t not in seen:
                seen.add(t)
                todo.append((t,0))
    label=[-1]*N
    d=0
    biased=False
    for v in order[::-1]:
        if label[v]>=0:continue
        label[v]=v
        q=[v]
        for u in q:
            for t in rev[u]:
                if label[t]<0:
                    label[t]=v
                    q.append(t)
        e=sum(t0<2 and label[t]==v for u in q for t,t0 in edges[u])
        d+=e-len(q)+1
        vals={v:0}
        todo=[v]
        for u in todo:
            for t,k in edges[u]:
                if label[t]!=v:continue
                a=-delta[t] if k==2 else delta[u]
                if k==1 and ell[S[u]]<=n:a+=delta[S[u]]
                if t not in vals:
                    vals[t]=vals[u]+a
                    todo.append(t)
                elif vals[t]!=vals[u]+a:biased=True
        assert len(vals)==len(q)
    return d,biased


def negative(g,n,seq,saving):
    assert seq and len({p//4 for p in seq})==len(seq)
    cost=0
    for a,b in zip(seq,seq[1:]+seq[:1]):
        x,k=divmod(a,4)
        assert k<3 and 0<=x<len(g[0])
        y,z=link(g,n,x,k)
        assert y==b//4
        cost+=z
    assert cost==-saving<0


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=13)
    p.add_argument("--path",type=Path,default=DATA/"cover_plateau.csv")
    p.add_argument("--extended",action="store_true")
    a=p.parse_args()
    rows=read(a.path)
    assert 1<=a.through<=len(rows)
    costs={int(r["n"]):int(r["smooth_circle"]) for r in read(DATA/"cover_tours.csv")}
    stats={int(r["n"]):list(map(int,r.values())) for r in read(DATA/"balance.csv")}
    p=profiles()
    for row,(h,lo,hi) in zip(rows,regimes()):
        j,x,y,T,r,b,s,u,d,f,z,k=map(int,list(row.values())[:-1])
        assert (j,x,y,T)==(h,lo,hi,2*3**h)
        assert lo<r<=b<=s<=u<=hi and d>=f and (d==f)==(r==s)
        seq=list(map(int,row["witness"].split()))
        assert len(seq)==k and z>0
        if h>a.through:continue
        g=graph(h,next(p),h<=(12 if a.extended else 7))
        negative(g,r-1,seq,z)
        assert len(swaps(g,r))==f
        assert not swaps(g,u)
        if u>s:assert swaps(g,u-1)
        todo={r,b,s,u}
        todo.update(t-1 for t in (b,s,u) if t>r)
        if a.extended and h<=11:todo.update(range(r,hi+1))
        for n in sorted(todo):
            rank,biased=dimension(g,n)
            count=len(swaps(g,n))
            assert rank>=count
            assert (rank==0)==(n>=u)
            assert (rank==count)==(n>=s)
            assert biased==(n<b)
            if n==r:assert rank==d
            if n in stats:
                j,w,c,dim,parts,peak,vectors,m,balanced=stats[n]
                assert (c,dim,m>0)==(T,rank,biased)
                if n>=s:assert vectors==balanced==2**count
        for n in range(lo,hi+1):
            if n in costs:assert (costs[n]==T)==(n>=r)
            if n>=r and n in stats:
                assert (int(stats[n][3])==0)==(n>=u)
                assert (int(stats[n][7])==0)==(n>=b)
                if n>=s:assert stats[n][6]==2**len(swaps(g,n))
        print("Verified",h,"period",T,"full",r,"balanced",b,"swaps",s,"unique",u,flush=True)
    assert len(rows)<=len(list(regimes())) and int(rows[-1]["h"])==len(rows)


if __name__=="__main__":
    if not __debug__:raise SystemExit("Keep assertions enabled")
    main()
