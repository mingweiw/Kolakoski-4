#!/usr/bin/env python3
"""Extension recursion and support/dimension of the shortest unrestricted samples."""
import argparse
import csv
from pathlib import Path
from verify_tours import DATA,language

HEADER=("n,words,period,ones,pairs11,triples112,triples121,left_strict,"
        "ties,first_forbidden,first_variable,dimension,extra_nwords")


def quotas(layers):
    n=len(layers)-1
    q=[{} for _ in range(n)]+[dict.fromkeys(layers[n],1)]
    codes=[{} for _ in range(n)]
    win=tie=0
    for h in range(n-1,-1,-1):
        old=q[h+1].get
        for v in layers[h]:
            a=old(v,0)+old(v+(1<<h),0)
            b=old(2*v,0)+old(2*v+1,0)
            win+=a>b
            tie+=a==b
            q[h][v]=max(a,b)
            # One bit if the right sum is lower, two if the left is lower.
            if a!=b:codes[h][v]=1 if a>b else 2
    assert 2*win+tie==sum(map(len,layers[:-1]))
    return q,codes,win,tie


def face(layers,codes):
    n=len(layers)-1
    first=variable=dimension=0
    possible=set()
    for k in range(1,n):
        # Row labels a u, column labels u b. The central u has k-1 bits.
        plus={v for v,c in codes[k].items() if c==1}
        plus.update(possible)
        right={v for v,c in codes[k].items() if c==2}
        right.update(possible)
        mask=(1<<(k-1))-1
        nxt=set()
        for p in plus:
            u=p&mask
            if p==u and (u+mask+1 in plus and 2*u in right and 2*u+1 in right):
                dimension+=1
                if not variable:variable=k+1
            if 2*u in right:nxt.add(2*p)
            if 2*u+1 in right:nxt.add(2*p+1)
        if not first and not nxt.issubset(layers[k+1]):first=k+1
        possible=nxt
    return first,variable,dimension,len(possible-layers[n])


def tables(layers,q):
    # All integral completions. Used only at small orders.
    def go(k,nums):
        if k==n:
            yield nums
            return
        end=1<<(k-1)
        work=q[k+1].copy()
        kernels=[]
        nxt=q[k+1].get
        for x in {y&(end-1) for y in nums}:
            a=nums.get(x,0)-nxt(2*x,0)-nxt(2*x+1,0)
            b=nums.get(x+end,0)-nxt(2*x+2*end,0)-nxt(2*x+2*end+1,0)
            c=nums.get(2*x,0)-nxt(2*x,0)-nxt(2*x+2*end,0)
            assert a>=0 and b>=0 and 0<=c<=a+b
            if not a+b:continue
            low,high=max(0,c-b),min(c,a)
            for i,inc in zip((2*x,2*x+1,2*x+2*end,2*x+2*end+1),(low,a-low,c-low,b-c+low)):
                if inc:work[i]=work.get(i,0)+inc
            if low!=high:kernels.append((2*x,high-low))
        def move(j,cur):
            if j==len(kernels):
                yield from go(k+1,cur)
                return
            v,more=kernels[j]
            for t in range(more+1):
                new=cur.copy()
                for i,d in ((v,t),(v+1,-t),(v+2*end,-t),(v+2*end+1,t)):
                    val=cur.get(i,0)+d
                    if val:new[i]=val
                    else:new.pop(i,None)
                yield from move(j+1,new)
        yield from move(0,work)
    n=len(layers)-1
    yield from go(1,q[1])


def brute(layers,q,info):
    n=len(layers)-1
    support=[set() for i in range(n+1)]
    first=[None]*(n+1)
    changed=0
    total=0
    count=0
    for v in tables(layers,q):
        assert sum(v.values())==q[0][0] and set(v)>=layers[n]
        count+=1
        total+=sum(c for key,c in v.items() if key not in layers[n])
        for j in range(n,0,-1):
            if first[j] is None:first[j]=v
            if v!=first[j] and (not changed or changed>j):changed=j
            support[j].update(key for key,c in v.items() if c>q[j].get(key,0))
            low={}
            for key,c in v.items():
                x=key>>1
                low[x]=low.get(x,0)+c
            v=low
    forbidden=next((i for i in range(1,n+1) if support[i]-layers[i]),0)
    assert (forbidden,changed,len(support[n]-layers[n]))==(info[0],info[1],info[3])
    assert (count==1)==(info[2]==0)
    return n,count,total


def seven():
    # A uniform bound for every n>=9 and the exact smaller cases.
    def name(x,j):
        return format(x,"0%db"%j).translate(str.maketrans("01","12"))
    def mirrors(s):return {w[::-1] for w in s}
    def flip(s):return {w.translate(str.maketrans("12","21")) for w in s}
    layers=[{0}]
    for j,E,L,R in language(8):
        layers.append(E)
        q,codes,w,t=quotas(layers)
        assert face(layers,codes)==(0,0,0,0)
    U=[set() for k in range(9)]
    for k in range(8,0,-1):
        vals={name(v,k) for v in layers[k]} if k==8 else {w[1:] for w in U[k+1]}
        U[k]={w for w in vals if w!=w[::-1] and
               not all(a!=b for a,b in zip(w,w[::-1]))}
        assert U[k]==flip(U[k])
    assert not any(U[:5])
    assert U[5]==set("11212 12211 21122 22121".split())
    assert U[6]==set("121122 122121 122122 211211 211212 212211".split())
    V=set()
    for k in range(1,7):
        left=V|U[k]
        right=V|mirrors(U[k])
        for u in {p[1:] for p in left}:
            assert not ({"1"+u,"2"+u}<=left and {u+"1",u+"2"}<=right)
        V={p+b for p in left for b in "12" if p[1:]+b in right}
        assert V<={name(v,k+1) for v in layers[k+1]}
        low=set() if k<5 else ({"112122","122112"} if k==5 else
                  set("1121221 1211221 1221121 1221211 1221221".split()))
        assert V==low|flip(low)
    print("Universal support and agreement through seven checked")


def cancellation(layers,q,free,line,k):
    costs=[]
    signed={}
    n=len(layers)-1
    for j in range(n-1,-1,-1):
        nxt=q[j+1].get
        d={}
        for u in layers[j]:
            s=nxt(u,0)+nxt(u+(1<<j),0)-nxt(2*u,0)-nxt(2*u+1,0)
            if j<n-1:
                z=signed.get
                assert s==(max(0,z(u,0))+max(0,z(u+(1<<j),0))+
                            min(0,z(2*u,0))+min(0,z(2*u+1,0)))
            if s:d[u]=s
        signed=d
        plus=sum(v for v in d.values() if v>0)
        assert plus==sum(q[j].values())-sum(q[j+1].values())
        assert plus<=(costs[-1] if costs else k)
        costs.append(plus)
    assert costs[0]==k and sum(costs)+len(layers[-1])==free
    assert line-free==(sum(x==0 for x in costs)-1 if k else n-1)


def test(nmax,base,through):
    seven()
    layers=[{0}]
    out=[]
    checks=[]
    with (base/"cover_tree.csv").open() as f,(base/"cover_tours.csv").open() as g:
        a=csv.reader(f)
        b=csv.reader(g)
        next(a)
        next(b)
        for n,E,L,R in language(nmax):
            layers.append(E)
            q,codes,w,t=quotas(layers)
            z=face(layers,codes)
            period=q[0][0]
            assert list(map(int,next(a)))==[n,len(E),period,w,t]
            j,words,k,free,local,line,restricted=map(int,next(b))
            assert (n,len(E),len(L),period)==(j,words,k,free)
            cancellation(layers,q,free,line,k)
            assert free<=local and (z[0] or free==local)
            if z[0] and not z[2]:assert free<local
            assert period<6*len(E) and period%2==0
            assert q[1][0]==q[1][1]==period//2
            if n>=3:
                assert q[3][1]==q[3][3]==q[3][4]==q[3][6]==q[2][0]
                assert q[3][2]==q[3][5]==period//2-2*q[2][0]
            out.append((n,len(E),period,q[1][0],q[2][0] if n>=2 else 0,
                      q[3][1] if n>=3 else 0,q[3][2] if n>=3 else 0,w,t,*z))
            if n<=through:checks.append(brute(layers,q,z))
            if n%10==0 or z[2]:print(*out[-1],flush=True)
    return out,checks


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--through",type=int,default=52)
    p.add_argument("--enumerate",type=int,default=26)
    p.add_argument("--data",type=Path,default=DATA)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    assert 1<=a.through<=300 and 0<=a.enumerate<=min(a.through,46)
    out,checks=test(a.through,a.data,a.enumerate)
    for name,head,values in (("cover_support",HEADER,out),
            ("cover_completions","n,vectors,extra_starts_sum",checks)):
        path=a.data/(name+".csv")
        text=head+"\n"+"".join(",".join(map(str,r))+"\n" for r in values)
        if a.write:path.write_text(text)
        assert path.read_text().startswith(text)
    print("Fully enumerated",len(checks),"small orders. Last row",checks[-1:])


if __name__=="__main__":
    if not __debug__:raise SystemExit("Run without -O")
    main()
