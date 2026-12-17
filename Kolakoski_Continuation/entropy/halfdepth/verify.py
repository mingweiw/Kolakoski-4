"""Direct check via upward trits, without any phase or tile transition table."""
import csv
import numpy as np
def rows(path):
    with open(path) as f:return list(csv.DictReader(f))
table=rows('counts.csv')
reported={(int(r['N']),int(r['m'])):int(r['site_count']) for r in rows('histogram.csv')}
end=min(14,int(table[-1]['N']))
w=np.array([2,2],dtype=np.uint8)
while len(w)<2*3**end+2:
    w=np.repeat(np.resize(np.array([2,1],dtype=np.uint8),len(w)),w)
w=w[:2*3**end+2]
for row in table:
    n=int(row['N']);h=n//2
    M=2*3**n; d=2*3**h
    k=9**h//(8**h)
    assert int(row['threshold'])==k
    hist={m:v for (N,m),v in reported.items() if N==n}
    assert sum(hist.values())==M
    assert sum(v for m,v in hist.items() if m<=k)==int(row['good_sites'])
    assert all(v%m==0 for m,v in hist.items())
    if n>end:continue
    # Direct run starts and positions, with one extra site for the end-cut test.
    T=w[:M+1]
    p=np.repeat(np.arange(len(T),dtype=np.int32),T)[:M+1].copy()
    starts=np.cumsum(T,dtype=np.int32)-T
    y=np.arange(M+1,dtype=np.int32)
    trit=np.where(T[p]==1,0,1+y-starts[p]).astype(np.uint8)
    del starts
    z=T[:-1].astype(np.int32)-1
    for _ in range(h):
        z*=3;z+=trit[y[:-1]];y=p[y]
    cut=np.r_[False,y[d::d]!=y[d-1:-1:d]]
    cut[0]=True
    assert (~(cut[:-1]&cut[1:])).sum()==int(row['blocks_with_clip'])
    assert y[M]==int(row['complete_driver_count'])
    del p,trit,y
    # Disjoint address alphabets for distinct aligned blocks.
    z.reshape(-1,d)[:]+=np.arange(0,M,d,dtype=np.int32)[:,None]
    counts=np.bincount(z,minlength=M)
    pairs=np.bincount(counts)
    assert {m:int(m*pairs[m]) for m in range(1,len(pairs))}==hist
    np.putmask(counts,counts>k,0)
    ok=counts.reshape(-1,d).sum(axis=1)
    assert int(ok.min())==int(row['min_good_per_block'])
    assert int(ok.max())==int(row['max_good_per_block'])
    assert int(ok.sum())==int(row['good_sites'])
    print(f'N={n}, h={h}, {M:,} sites. All bins, thresholds, clipped blocks, extrema and complete driver count matched.')
print('Integer histogram identities passed at all reported levels.')
