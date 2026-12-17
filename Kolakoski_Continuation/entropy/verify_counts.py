"""Run as python3 verify_counts.py from the directory containing the CSVs."""
import csv,math
from collections import Counter
from array import array
rows=list(csv.DictReader(open("global_counts.csv")))
old=list(csv.DictReader(open("tiles.csv")))
assert len(old)==24 and len(rows)>=24
for N,r in enumerate(rows,1):
    assert N==int(r['N'])
    D=2*3**N
    hist=list(map(int,r['histogram'].split()))
    assert D==int(r["sites"])==sum(hist)==sum(j*v for j,v in enumerate(hist))
    assert D-hist[0]==int(r['distinct_full'])
    assert len(hist)-1==int(r['max_n']) and hist[-1]>0
    coll=sum(j*j*v for j,v in enumerate(hist))
    assert coll==int(r['collision_numerator'])
    g=math.fsum(j*v*math.log(j) for j,v in enumerate(hist) if j)/D
    for k,v in [('g',g),('geometric_mean',math.exp(g)),('Gamma',coll/D)]:
        assert abs(float(r[k])-v)<1e-12
    if N<=len(old):
        z=old[N-1]
        assert N==int(z['h'])
        assert int(r['complete_driver'])==int(z['top'])
        assert D-int(r['tail'])==int(z['complete'])
        assert int(r['distinct_full'])==int(z['distinct'])
print("Verified all arithmetic identities through N =",len(rows))
print("Matched drivers, endpoints and distinct counts at all 24 earlier heights.")
# Separate literal run generation. The runs of W alternate 2,1 with lengths W.
M=2*3**12
w=bytearray([2,2])
j=1
while len(w)<M:
    w.extend([2-j%2]*w[j])
    j+=1
p=array('I',[0])*M
trit=bytearray(M)
t=0
for j,b in enumerate(w):
    for r in range(b):
        if t>=M:break
        p[t]=j
        trit[t]=0 if b==1 else 1+r
        t+=1
    if t>=M:break
for h in range(1,13):
    D=2*3**h
    n=array('I',[0])*D
    for i in range(D):
        j=i
        code=w[i]-1
        for _ in range(h):
            code=3*code+trit[j]
            j=p[j]
        n[code]+=1
    hist=Counter(n)
    assert [hist[j] for j in range(max(hist)+1)]==list(map(int,rows[h-1]['histogram'].split()))
print('Independent upward trit counts match all histogram bins for N=1 through 12.')

