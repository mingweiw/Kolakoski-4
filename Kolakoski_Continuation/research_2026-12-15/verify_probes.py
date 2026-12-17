#!/usr/bin/env python3
"""Checks of the probe lattices, last-bit codes, motion and erasure threshold."""
import argparse
from collections import Counter
from functools import lru_cache
from itertools import product

from verify_group import build


def diag(i,j,sign=1):
    assert 0<=i<j and sign in (1,-1)
    return i,j,1 if j==i+1 else sign


def rect(i,j):
    assert min(i,j)>=2 or i==j==1
    return i,j,0


EMPTY=diag(0,1)


def independent(a,b):
    return diag(min(a,b),max(a,b)+1,1 if a<=b else -1)


@lru_cache(None)
def combine(left,right):
    """At least one probe at this node, height >= 2. Coordinates sA,dB."""
    i,j,s=left
    k,l,t=right
    if not s and not t:
        return independent(i,k)
    if not s:
        return independent(i,min(l,max(j,k)))
    if not t:
        return independent(min(j,max(i,l)),k)
    if j<=k:
        return independent(j,k)
    if l<=i:
        return independent(i,l)
    m=min(j,l)
    n=max(i,k)+1
    return rect(m,n) if s==t else rect(n,m)


def merge(l,r):
    return EMPTY if l==r==EMPTY else combine(l,r)


def price(state):
    i,j,s=state
    if state==EMPTY:
        return 0
    if s:
        return (1<<(j-2))+(1<<(i-1))-1
    if i==1:
        return 1
    return (1<<(max(i,j)-1))+(1<<(min(i,j)-2))-1


def bounds(state):
    i,j,s=state
    return (i,i) if s else (i,j)


def observations(h,probes):
    if h<2 or not probes:
        return EMPTY
    return combine(*(observations(h-1,[x>>1 for x in probes if x&1==v])
                     for v in (0,1)))


def fits(state,x,y):
    i,j,s=state
    if s:
        return x%(1<<i)==0 and (x-s*y)%(1<<j)==0
    return x%(1<<i)==y%(1<<j)==0


def covers_previous(state,k):
    # Generators for D(k-1,k), the stabilizer-coordinate lattice at 2k-1.
    z=1<<(k-1)
    return fits(state,z,z) and fits(state,0,2*z)


def orderlog(h):
    return ((1<<h)+3*h+5)//6 if h else 0


def bit(h,a,b,e):
    if h==1:
        return e
    if h%2:
        assert (a-b)%(1<<(h//2))==0
        return ((a-b)>>(h//2))&1
    assert a%(1<<(h//2-1))==0
    return (a>>(h//2-1))&1


def code(h):
    if h==1:
        return {(0,):0,(1,):1}
    old=code(h-1)
    ans={}
    for (x,a),(y,b) in product(old.items(),repeat=2):
        if (h==2 or h%2) and a!=b:
            continue
        word=tuple(v for pair in zip(x,y) for v in pair)
        ans[word]=a if h%2 or h==2 else a^b
    # Parent projection of a test duplicates coordinates at the *last* bit.
    assert all(x+x in ans for x in old)
    if h>=4:
        assert all(ans[x+x]==0 for x in old)
    return ans


def verify_group(h,p,q):
    G=build(h,p,q)
    N=1<<h
    M=1<<((h+1)//2)
    blocks=max(1,N//8)
    by_fixed=[set() for _ in range(1<<blocks)]
    counts=Counter()
    actual={}
    degree=N
    for g,(a,b) in G.items():
        moved=sum(x!=y for x,y in enumerate(g))
        if moved:
            degree=min(degree,moved)
        fixed=sum(1<<i for i in range(blocks) if g[i]==i)
        counts[fixed]+=1
        assert N-moved==fixed.bit_count()*(N//blocks)
        assert all(((x==y)==(g[x%blocks]==x%blocks)) for x,y in enumerate(g))
        if not g[0]&1:
            x,y=(p+q)*a%M,(p-q)*b%M
            by_fixed[fixed].add((x,y))
            if h%2:
                by_fixed[fixed].add((x^(M//2),y^(M//2)))
        if all((x^y) in (0,N//2) for x,y in enumerate(g)):
            w=tuple(g[x]>>(h-1) for x in range(N//2))
            actual[w]=bit(h,a,b,g[0]&1)
    assert degree==(2,4,8,8,16,16)[h-1]
    assert actual==code(h)
    assert len(actual)==1<<(orderlog(h)-orderlog(h-1))
    for i in range(blocks):
        for mask in range(1<<blocks):
            if not (mask>>i)&1:
                by_fixed[mask].update(by_fixed[mask|(1<<i)])
    for mask,pairs in enumerate(by_fixed):
        probes=[x for x in range(blocks) if (mask>>x)&1]
        state=observations(h,probes)
        assert price(state)<=len(probes)
        expected={(x,y) for x in range(M) for y in range(M) if fits(state,x,y)}
        assert pairs==expected,(p,q,h,mask,state,pairs,expected)
        base=all(not any(w) or any(w[x] for x in probes) for w in actual)
        assert base==(sum(n for f,n in counts.items() if f&mask==mask)==1)
    return len(G),len(by_fixed)


def optimum(height):
    costs={EMPTY:0,rect(1,1):1}
    checks=0
    for h in range(3,height+1):
        nxt={}
        for x,y in product(costs,repeat=2):
            z=merge(x,y)
            n=costs[x]+costs[y]
            assert price(z)<=n,(x,y,z)
            nxt[z]=min(nxt.get(z,n),n)
            checks+=1
        costs=nxt
        assert all(costs[z]==price(z) for z in costs)
        k=h//2
        for u in range(1,k+1):
            for v in range(u+1):
                goal=(1<<(u-1))+((1<<(v-2))-1 if v>=2 else 0)
                for x,y in ((u,v),(v,u)):
                    assert min(n for z,n in costs.items() if bounds(z)[0]>=x
                               and bounds(z)[1]>=y)==goal
    combine.cache_clear()
    return checks


def probes(k,l,second=False):
    lists=set()
    for i in range(1<<(k-1)):
        x=sum(((i>>j)&1)<<(2*j) for j in range(k-1))
        if second and k>=2:
            x|=(x&1)<<1
        lists.add(x)
    if l>=2:
        lists|={x<<1 for x in probes(l-1,0)}
    return lists


def read_sums(k,l,second,p,q,answers):
    s,d=p+q,p-q
    def solve(h,src,alt):
        a=src[0]>>1&1
        if h==1:
            return a
        x=solve(h-1,{j>>2:z>>2 for j,z in src.items() if j%4==0},False)
        y=solve(h-1,{j>>2:z>>2 for j,z in src.items() if j%4==(3 if alt else 1)},False)
        M=1<<h
        return ((2*(x-y if alt else x+y)-s*d*a)*pow(s*(d if alt else s),-1,M))%M
    z=solve(k,answers,second)
    if l<2:
        return z,z%(1<<l)
    a0=solve(l-1,{j>>1:v>>1 for j,v in answers.items() if j%2==0},False)
    other=((2*a0-(d if second else s)*z)*pow(s if second else d,-1,1<<l))%(1<<l)
    return z,other


def literal(kmax):
    from verify_group import decoder
    count=0
    for p,q in ((1,2),(2,1),(1,4)):
        for k in range(1,min(4,kmax)+1):
            X={a:decoder(2*k,a,p,q) for a in (p,q)}
            for j in range(7):
                for word in product((p,q),repeat=j):
                    A=sum(word)
                    B=sum(word[::2])-sum(word[1::2])
                    for l in range(k+1):
                        for second in (False,True):
                            tests=probes(k,l,second)
                            table={x:x for x in tests}
                            for a in word:
                                table={x:X[a][y] for x,y in table.items()}
                            e,f=(B,A) if second else (A,B)
                            assert read_sums(k,l,second,p,q,table)==(e%(1<<k),f%(1<<l))
                            count+=1
    for k in range(1,kmax+1):
        for l in range(k+1):
            for second in (False,True):
                tests=probes(k,l,second)
                assert len(tests)==(1<<(k-1))+((1<<(l-2))-1 if l>=2 else 0)
                i,j=bounds(observations(2*k,tests))
                if second:
                    i,j=j,i
                assert i>=k and j>=l
    return count


SCALE=10**210


def sample(P,Q,last):
    """Lower bounds on probabilities in units of 1/SCALE. P/Q = probe rate."""
    denom=Q**4
    miss=(Q-P)**4
    mass={EMPTY:miss*SCALE//denom,rect(1,1):(denom-miss)*SCALE//denom}
    for h in range(2,2*last+1):
        if h%2==0:
            k=h//2
            good=mass.get(rect(k,k),0)
            bad=sum(v for z,v in mass.items() if covers_previous(z,k))
            assert good+bad<=sum(mass.values())<=SCALE
            yield h,good,bad
        nxt=Counter()
        for x,y in product(mass,repeat=2):
            nxt[merge(x,y)]+=mass[x]*mass[y]
        mass={z:v//SCALE for z,v in nxt.items() if v>=SCALE}


def certificate():
    first=list(sample(1,5,5))
    assert all(g*100>93*SCALE for h,g,b in first[-2:])
    p=113451531687983465500417
    q=10**24
    low=list(sample(p,q,118))
    high=list(sample(p+1,q,130))
    assert low[-1][2]*100>62*SCALE
    assert all(g*100>92*SCALE for h,g,b in high[-2:])
    for h,g,b in first[-2:]+[low[-1]]+high[-2:]:
        print("h",h,"good and bad lower bounds (millionths)",g*10**6//SCALE,b*10**6//SCALE)
    print("Strict threshold bracket with denominator",q,"numerators",p,p+1)


def main(extended):
    pairs=((1,2),(2,1),(1,4),(3,2)) if extended else ((1,2),)
    size=number=0
    for p,q in pairs:
        for h in range(1,7):
            n,m=verify_group(h,p,q)
            size+=n
            number+=m
    print("Literal group elements",size,"sets of queried blocks",number)
    print("Sum reconstructions",literal(13 if extended else 8))
    print("Pairs of lattices",optimum(26 if extended else 16))
    certificate()


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    main(parser.parse_args().extended)
