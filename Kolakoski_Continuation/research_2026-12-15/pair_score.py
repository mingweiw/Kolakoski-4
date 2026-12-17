#!/usr/bin/env python3
"""Compute an integer discrepancy score from 2*3**N digits.

With no file, generate W = 22112122... . With a file, take its first
2*3**N digits (ASCII 1 and 2, whitespace allowed). The default score
uses no digit past the endpoint. --full permits lookahead for comparison.
Only the Python standard library is used.
"""
import argparse
from pathlib import Path


def generate(size):
    w=bytearray(b"22")
    i=1
    while len(w)<size:
        c=50-i%2
        w.append(c)
        if w[i]==50:
            w.append(c)
        i+=1
    return bytes(w[:size])


def derivative(x):
    if b"111" in x or b"222" in x:
        raise ValueError("A run in the derivative chain has length > 2")
    if len(x)<2:
        return b""
    # Doubles are marked before exposed singleton runs are dropped.
    a=x.replace(b"11",b"X").replace(b"22",b"X")
    l=int(a[0]!=88)
    r=len(a)-int(a[-1]!=88)
    return a[l:r].translate(bytes.maketrans(b"12X",b"112"))


def labels(w,n):
    """Digit followed by at most n ternary choices, in two-bit fields.

    Use 3 as padding, so one integer sort is sufficient. The explicit
    lengths keep common padding from counting as observed information.
    """
    size=len(w)
    if not size:
        return [],bytearray()
    if n==0 or size==1:
        return [((x-49)<<(2*n))+(4**n-1) for x in w],bytearray([1])*size
    u=derivative(w)
    old,depth=labels(u,n-1)
    out=[0]*size
    height=bytearray([1])*size
    base=4**n
    unit=base//4
    # Run containing position i+1, with the discarded left run removed.
    f=-int(w[0]!=w[1])
    for i,x in enumerate(w):
        v=(x-49)*base
        if i+1==size:
            out[i]=v+base-1
            continue
        different=x!=w[i+1]
        f+=different
        if different and i+2==size:
            out[i]=v+base-1
            continue
        z=0 if not different else (1 if x==w[i+2] else 2)
        assert 0<=f<len(u) and u[f]==(49 if z==1 else 50)
        out[i]=v+z*unit+(old[f]&(unit-1))
        height[i]+=depth[f]
    return out,height


def compute(w,n,full=False):
    t=2*3**n
    if len(w)<t or any(x not in (49,50) for x in w):
        raise ValueError("Need enough digits from the alphabet {1,2}")
    q=w if full else w[:t]
    v=q
    while len(v)>1:
        v=derivative(v)
    code,length=labels(q,n)
    if full and min(length[:t])!=n+1:
        raise ValueError("Need more digits for full lookahead")
    def common(i,j):
        groups=((code[i]^code[j]).bit_length()+1)//2
        return min(length[i],length[j],n+1-groups)

    def block(order,start,width):
        # Off-diagonal B sums in sorted order. Common lengths of all
        # pairs are interval minima of consecutive common lengths.
        if width==2:
            i,j=order
            return length[i]+length[j]+2*common(i,j)
        stack=[]
        running=total=0
        prior=order[0]
        step=width//3
        children=[[],[],[]]
        for i in order:
            children[(i-start)//step].append(i)
            if i!=prior:
                rank=common(prior,i)
                count=1
                while stack and stack[-1][0]>=rank:
                    a,c=stack.pop()
                    count+=c
                    running-=a*c
                stack.append((rank,count))
                running+=rank*count
            total+=length[i]+2*running
            prior=i
        for j,child in enumerate(children):
            total+=block(child,start+j*step,step)
        return total
    order=sorted(range(t),key=code.__getitem__)
    pair_sum=block(order,0,t)
    return pair_sum-(3**(n+1)-1)**2//2


def literal(w,n):
    """Quadratic check of the defining formula, intended only for small n."""
    t=2*3**n
    total=0
    for i in range(t):
        for j in range(i,t):
            a=1
            for k in range(n):
                step=2*3**k
                if i//step==j//step:
                    a+=1
            z=0
            while j+z<len(w) and w[i+z]==w[j+z]:
                z+=1
            prefix=w[i:i+z]
            b=0
            while len(prefix)>1 and b<=n:
                prefix=derivative(prefix)
                b+=1
            b=min(n+1,b+int(len(prefix)==1))
            total+=a*b*(1 if i==j else 2)
    return total-(3**(n+1)-1)**2//2


def test():
    for n in range(6):
        t=2*3**n
        z=t+3*2**n
        a=generate(z+131)
        for start in (0,1,7,63,131):
            q=a[start:start+z]
            for full in (False,True):
                w=q if full else q[:t]
                assert compute(w,n,full)==literal(w,n)
    print("Direct agreement on 60 samples.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("N",type=int,nargs="?",default=7)
    p.add_argument("--input",type=Path,help="text file beginning at the desired site")
    p.add_argument("--full",action="store_true",help="count all labels, allowing lookahead")
    p.add_argument("--test",action="store_true",help="also check against the quadratic formula")
    a=p.parse_args()
    if a.N<0:
        p.error("N must be nonnegative")
    if a.test:
        test()
    t=2*3**a.N
    size=t+(3*2**a.N if a.full else 0)
    if a.input:
        w=b"".join(a.input.read_bytes().split())[:size]
    else:
        w=generate(size)
    value=compute(w,a.N,a.full)
    print("Starting positions",t)
    print("Full score" if a.full else "Score using only the prefix",value)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    main()
