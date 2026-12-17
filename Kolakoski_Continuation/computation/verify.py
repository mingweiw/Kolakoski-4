#!/usr/bin/env python3
"""Direct check from the advancing run starts, independent of the phase tables."""
import csv, math, sys
from collections import Counter
J = int(sys.argv[1]) if len(sys.argv)>1 else 12
D = [2*3**h for h in range(J+1)]
M = D[J]
# Allocate enough symbols to expand a clipped last tile through its full end.
w = bytearray([2,2])
i=1
while len(w)<M+2**J+4:
    w.extend([1 if i%2 else 2]*w[i])
    i+=1
S=[0]
for a in w:
    S.append(S[-1]+a)
p=[]
trit=[]
for j in range(len(w)):
    p.extend([j]*w[j])
    trit.extend([0] if w[j]==1 else [1,2])
    if len(p)>=M: break
assert all(w[i]==2-(p[i]%2) for i in range(M))
def read(path):
    with open(path) as f:
        return list(csv.DictReader(f))
site=read('harmonic_sites.csv')
height={(int(r['N']),int(r['H'])):r for r in read('harmonic_heights.csv')}
checks=0
worst=0
def check(a,b):
    global checks,worst
    checks+=1
    err=abs(float(a)-b)
    worst=max(worst,err)
    assert err<5e-12, (a,b,err)
def expand(i,h):
    for _ in range(h):i=S[i]
    return i
anc=list(range(M))
code=[x-1 for x in w[:M]]
scores=[0.]*(M//6)
for h in range(1,J+1):
    L={}
    for i in range(M):
        code[i]=3*code[i]+trit[anc[i]]
        anc[i]=p[anc[i]]
        j=anc[i]
        if code[i] not in L:
            L[code[i]]=expand(j+1,h)-expand(j,h)
        if i==0 or j!=anc[i-1]:
            width=expand(j+1,h)-expand(j,h)
            assert L[code[i]]==width
    C=[];B=[]
    for i in range(0,M,D[h]):
        cts=Counter(code[i:i+D[h]])
        score=math.fsum(min(n,h*math.sqrt(1.5**h/L[a])) for a,n in cts.items())/D[h]
        bias=(2*(S[i+D[h]]-S[i])-3*D[h])/(3*D[h])
        C.append(score);B.append(bias)
        for k in range(i//6,(i+D[h])//6):scores[k]+=score/h
    for n in range(h,J+1):
        k=D[n]//D[h];u=C[:k];v=B[:k]
        row=height[n,h]
        check(row['blocks'],k)
        check(row['min_C'],min(u))
        for key,values in [('mean_C',u),('mean_b',v),('mean_abs_b',map(abs,v)),
                ('mean_b2',(b*b for b in v)),('mean_C_b',(a*b for a,b in zip(u,v))),
                ('mean_C_abs_b',(a*abs(b) for a,b in zip(u,v))),
                ('mean_C_b2',(a*b*b for a,b in zip(u,v)))]:
            check(row[key],math.fsum(values)/k)
    row=site[h-1]
    t=sorted(scores[:D[h]//6])
    check(row['sites'],D[h])
    check(row['mean'],math.fsum(t)/len(t))
    check(row['sum_mean_C_b2_over_H'],sum(float(height[h,d]['mean_C_b2'])/d for d in range(1,h+1)))
    for part in [0,1,5,10,25,50,75,90,95,99,100]:
        q=max(0,(part*len(t)+99)//100-1)
        key={0:'min',100:'max'}.get(part,f'p{part:02}')
        check(row[key],t[q])
print(f'Direct run-start and trit check through N={J} ({M} sites): {checks} scalar comparisons, max absolute difference {worst:.3g}.')

# Earlier signed full-prefix counts in tiles.csv from the Bounds and Moments archive.
d_full = [0, 2, 0, 2, 4, -4, -4, 0, 16, 42, -28, 48, -98, -48, -460, -1120, -2624, -3832, -9278, -2126]
for (n,h), row in height.items():
    assert round(float(row['mean_b'])*3*(2*3**n))==d_full[n-1]
print(f'Signed integer discrepancies agree with the earlier prefix counts for all {len(height)} height and prefix combinations.')
