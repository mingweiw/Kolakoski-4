#!/usr/bin/env python3
"""Exhaustive checks of the conditional comparisons at fixed and random heights."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt

Q=F(3,2)
ETA=F(1,4)
UNIT=1<<64
ORDINARY=False


def upward(x):
    a=isqrt((x.numerator<<128)//x.denominator)
    return a+(a*a*x.denominator != x.numerator<<128)


@lru_cache(None)
def words(size):
    return tuple(product((1,2),repeat=size))


@lru_cache(None)
def hierarchy(bits):
    """Independently track boundaries in the whole word and trits of each letter."""
    w=bits[:1]
    layers=[w]
    cuts=[]
    trits=[()]
    for c in bits[1:]:
        out=[]
        above=[]
        ends=[0]
        for v,t in zip(w,trits):
            out.append(c if ORDINARY else 3-c)
            above.append((v-1,)+t)
            if v==2:
                out.append(c)
                above.append((2,)+t)
            ends.append(len(out))
            c=3-c
        w=tuple(out)
        trits=above
        cuts.append(ends)
        layers.append(w)
    return layers,cuts,trits


@lru_cache(None)
def length(v):
    return len(hierarchy(v)[0][-1])


@lru_cache(None)
def X(v,i):
    # The first i bits already determine the i-th length.
    return F(length(v[:i]+(1,)))/Q**i


@lru_cache(None)
def local(bits,h):
    layers,cuts,_=hierarchy(bits)
    d=len(bits)-1
    assert 0<=h<=d
    start=d-h
    entries=[]
    sites=[]
    for j,a in enumerate(layers[start]):
        left,right=j,j+1
        v=(a,)
        for i in range(start,d):
            v+=(3-bits[i+1] if left%2 else bits[i+1],)
            left,right=cuts[i][left],cuts[i][right]
        assert len(sites)==left
        assert hierarchy(v)[0][-1]==layers[d][left:right]
        entries.append(v)
        sites.extend((j,r) for r in range(right-left))
    return tuple(entries),tuple(sites)


@lru_cache(None)
def smaller(v,m):
    # List of all depth-m types in the given depth-l type.
    return local(v,m)[0]


def groups(values,m,stats):
    """Two conditional tests in one tile, including the normalization for each offset."""
    h=len(values[0])-1
    d=m+1
    V=max(X(z,m) for z in words(d))
    tau=ETA**2/(32*V)
    n=1<<d
    p=Counter(values)
    weight=sum(length(v)*a for v,a in p.items())
    flags={}
    mus={}
    for u in sorted(set(v[:-d] for v in values)):
        s=sum(p[u+z] for z in words(d))
        prob={z:F(p[u+z],s) for z in words(d)}
        # Exact decisions with directed dyadic enclosures for all square roots.
        aff_hi=sum(upward(w/n) for w in prob.values())
        hi=1-F(aff_hi,UNIT)
        if hi>tau:
            far=True
        else:
            assert hi+F(n,UNIT)<=tau
            far=False
        idx={z:smaller(u+z,m) for z in words(d)}
        a0=len(idx[words(d)[0]])
        assert all(len(vec)==a0 for vec in idx.values())
        mu=F(0)
        for w in range(a0):
            # At a specified offset the last d bits permute the m-types.
            col={z:vec[w] for z,vec in idx.items()}
            assert set(col.values())==set(words(d))
            avg=sum(prob[z]*X(y,m) for z,y in col.items())
            mu+=avg/a0
            if not far:
                assert avg>=1-ETA
                for z,y in col.items():
                    if prob[z]*n<=1+ETA:
                        assert prob[z]*X(y,m)/avg<=X(y,m)/n*(1+ETA)/(1-ETA)
            stats["offsets"]+=1
        assert mu==sum(prob[z]*X(u+z,h)/X(u+z,h-m) for z in words(d))
        mus[u]=mu
        for z,t in prob.items():
            if not t:
                continue
            v=u+z
            r=t*n
            flags[v]=(r/mu>(1+ETA)/(1-ETA),far or r>1+ETA,r>1+ETA)
        for ix,c in [(1,ETA**2/(128*V)),(2,ETA**2/32)]:
            # 1+c dominates the exponential used in the note.
            val=sum(upward(t/n)*(1+c*flags[u+z][ix]) for z,t in prob.items() if t)
            if val>UNIT:
                assert all(t==F(1,n) for t in prob.values())
        stats["groups"]+=1
        stats["nonunit"]+=int(mu!=1)
    # Direct site probabilities at terminal depth.
    site=Counter()
    for v,a in p.items():
        for y in smaller(v,m):
            site[y]+=length(y)*a
    tv=sum(max(F(site[y],weight)-X(y,m)/n,0) for y in words(d))
    marked=sum(length(v)*a for v,a in p.items() if flags[v][0])
    assert tv<=2*ETA+F(marked,weight)
    return flags,mus,tv


def paths(bits,h,m,history,stats):
    """Check both cumulative likelihood estimates on a complete prefix tree."""
    d=m+1
    levels=range(h,m-1,-d)
    values,_=local(bits,h)
    a=len(values)
    p=Counter(values)
    z=sum(length(v)*n for v,n in p.items())/(Q**h*a)
    assert z==F(length(bits),1)/(a*Q**h)
    V=max(X(t,m) for t in words(d))
    total_p=total_q=0
    affinity=[0,0]
    for v in words(h+1):
        f=g=F(1)
        plus=bad=0
        for i in levels:
            flags,mus=history[i][:2]
            mu=mus.get(v[:i-m],1)
            if mu<1-ETA:
                y=X(v,i)/X(v,i-m)
                f*=y/mu
                g/=y
            if p[v]:
                _,b,c=flags[v[:i+1]]
                plus+=c
                bad+=b
        total_q+=g*X(v,h)/(1<<(h+1))
        if p[v]:
            total_p+=f*F(p[v],a)
            x=upward(F(p[v],a*(1<<(h+1))))
            affinity[0]+=x*(1+ETA**2/32)**plus
            affinity[1]+=x*(1+ETA**2/(128*V))**bad
    assert total_p==total_q==1
    assert max(affinity)<=UNIT or all(x==a//(1<<(h+1)) for x in p.values())
    stats["trees"]+=1
    return z


def partitions(bits,m,k,tests,stats):
    """Test refinements and the target-specific first successful groups."""
    positions,_=local(bits,m)
    T=sum(length(y) for y in positions)
    passed=set()
    parent=None
    # Traverse from the coarsest to the finest. All levels are included.
    for l in range(m,k+1):
        ancestors,_=local(bits,l)
        groups_by_index=[]
        for v in ancestors:
            for i,y in enumerate(smaller(v,m)):
                assert positions[len(groups_by_index)]==y
                groups_by_index.append((v[:-m-1],i))
        assert len(groups_by_index)==len(positions)
        if parent is not None:
            tree={}
            for new,old in zip(groups_by_index,parent):
                assert tree.setdefault(new,old)==old
        parent=groups_by_index
        # For a fixed target each group either accepts every one of its
        # occurrences or none of them.
        choice={}
        i=0
        for v in ancestors:
            for y in smaller(v,m):
                accepts=not tests[l][0][v][1]
                key=(parent[i],y)
                assert choice.setdefault(key,accepts)==accepts
                if accepts:
                    passed.add(i)
                i+=1
        stats["refinements"]+=int(l>m)
    accepted=Counter(positions[i] for i in passed)
    for y,n in accepted.items():
        assert F(n*length(y),T)<=X(y,m)/(1<<(m+1))*(1+ETA)/(1-ETA)
    assert tests[k][2]<=3*ETA+F(sum(length(y) for i,y in enumerate(positions) if i not in passed),T)

def experiment(n,k,m,stats):
    d=m+1
    tests={}
    records={}
    for a in range(m,n+1):
        for bits in words(a+1):
            at={}
            for l in range(m,min(k,a)+1):
                at[l]=groups(local(bits,l)[0],m,stats)
                tests[bits,l]=at[l]
            partitions(bits,m,min(k,a),at,stats)
            for h in range(m,min(k,a)+1):
                levels=list(range(h,m-1,-d))
                history={i:tests[bits[:a-h+i+1],i] for i in levels}
                entries,sites=local(bits,h)
                for i in levels:
                    prefix=local(bits[:a-h+i+1],i)[0]
                    assert tuple(v[:i+1] for v in entries)==prefix
                if a==n or h==k:
                    paths(bits,h,m,history,stats)
                if a<n and h!=k and a-h!=n-k:
                    continue
                trits=hierarchy(bits)[2]
                for x,t in enumerate(trits):
                    v=entries[sites[x][0]]
                    pre=tuple(history[i][0][v[:i+1]][:2] for i in levels)
                    same=[]
                    for l in levels:
                        letter,index=local(bits,l)
                        key=letter[index[x][0]]
                        same.append(at[l][0][key][:2])
                    value=(pre,tuple(same))
                    # Forgetting the bottom digit has no effect on either test.
                    assert records.setdefault((t,h),value)==value
        for h in range(m,min(k,a)+1):
            if a==n or h==k or a-h==n-k:
                assert all((t,h) in records for t in product(range(3),repeat=a))
            total=sum(F(length(v),2*3**a)*X(v,a-h)/X(v,a) for v in words(a+1))
            assert total==1
    for t in product(range(3),repeat=n):
        limit=min(n-k,k-m)
        for j in range(k-m+1):
            h=k-j
            pre,_=records[t[j:],h]
            for i,tag in enumerate(pre):
                u=h-i*d
                assert tag==records[t[j+i*d:],u][1][0]
            # Test every possible count cutoff in this residue class.
            sequence=[records[t[j+i*d:],h-i*d][0] for i in range(len(pre))]
            seen=0
            for path in reversed(sequence):
                if path[0][0]:
                    seen+=1
                assert sum(x[0] for x in path)==seen
        for s in range(limit+1):
            pre,here=records[t[s:],k]
            for i in range(1+(limit-s)//d):
                there=records[t[s+i*d:],k][1]
                assert pre[i]==there[i]
                stats["charges"]+=1
                if all(x[1] for x in there):
                    assert pre[i][1]
            # If this is the first success it covers the full later count.
            for count in range(len(pre)+1):
                if not all(x[1] for x in here) or sum(x[1] for x in pre)>count:
                    continue
                successes=0
                for u in range(s,limit+1,d):
                    prec,listed=records[t[u:],k]
                    successes+=all(x[1] for x in listed) and sum(x[1] for x in prec)<=count
                assert successes<=count
        stats["trit_strings"]+=1


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extended",action="store_true")
    global ORDINARY
    parser.add_argument("--ordinary",action="store_true",help="use ordinary runs at all levels")
    opt=parser.parse_args()
    ORDINARY=opt.ordinary
    for func in (hierarchy,length,X,local,smaller):
        func.cache_clear()
    assert __debug__
    totals=Counter()
    for n,k in [(5,3),(6,4)]+([(7,4),(8,5)] if opt.extended else []):
        stats=Counter()
        for m in range(min(k,3)+1):
            experiment(n,k,m,stats)
        assert stats["nonunit"]>0
        print("Depth",n,"local height",k,dict(stats))
        totals.update(stats)
    print("Checked",totals["trees"],"probability trees and",totals["charges"],"ancestor comparisons.")


if __name__=="__main__":
    main()
