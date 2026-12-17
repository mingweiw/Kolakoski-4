"""Check the shorter prefix using explicit, upward addresses and sliding windows."""
import csv
from collections import Counter
from array import array

def readfile(name):
    with open(name) as f:
        lines=list(csv.DictReader(f))
    keys=("N","tile_depth","min_k","max_k")
    args=tuple(int(lines[0][k]) for k in keys)
    assert all(tuple(int(r[k]) for k in keys)==args for r in lines)
    assert [int(r['mask']) for r in lines]==list(range(2**(args[3]-args[2]+1)))
    counts=[int(r["sites"]) for r in lines]
    assert sum(counts)==2*3**args[0]
    return args,counts

(N,H,low,high),counts=readfile('small_windows.csv')
assert (N,H,low,high)==(12,9,2,4)
size=2*3**N
w=bytearray([2,2])
j=1
while len(w)<size:
    w.extend([1 if j%2 else 2]*w[j])
    j+=1
p=array("I",[0])*size
trits=bytearray(size)
pos=0
for j,letter in enumerate(w):
    for r in range(letter):
        p[pos]=j
        trits[pos]=0 if letter==1 else 1+r
        pos+=1
        if pos==size:break
    if pos==size:break
# Group consecutive positions by their actual H-level ancestor.
def blocks():
    mark=None
    buf=[]
    for i in range(size):
        x=i
        code=w[i]-1
        z=[]
        for level in range(1,H+1):
            if level<=high:
                code=3*code+trits[x]
                if level>=low:z.append(code)
            x=p[x]
        if mark!=x:
            if buf:yield buf
            mark=x
            buf=[]
        buf.append(z)
    if buf:yield buf

result=Counter()
for buf in blocks():
    mask=[0]*len(buf)
    for k in range(low,high+1):
        j=k-low
        B=2*3**k
        if B>len(buf):continue
        # All D_k-windows. At the first window identify all sole occurrences.
        # Later, only the leaving and entering symbols can change singletons.
        keys=[z[j] for z in buf]
        index={z:set() for z in keys}
        for i,z in enumerate(keys[:B]):index[z].add(i)
        def mark(z):
            if len(index[z])==1:
                i=next(iter(index[z]))
                mask[i]|=1<<j
        for z in index:mark(z)
        for t in range(B,len(buf)):
            first,last=keys[t-B],keys[t]
            index[first].remove(t-B)
            index[last].add(t)
            mark(first)
            mark(last)
    result.update(mask)
assert [result[i] for i in range(len(counts))]==counts
print("All small-prefix masks match explicit sliding windows for",size,"physical sites.")
import os
if os.path.isfile('local_windows.csv') and os.stat('local_windows.csv').st_size:
    (N,H,low,high),counts=readfile('local_windows.csv')
    total=sum(counts)
    for k in range(low,high+1):
        one=sum(q for i,q in enumerate(counts) if i & (1<<(k-low)))
        anyk=sum(q for i,q in enumerate(counts) if i>>(k-low))
        print(f"k = {k}. Exactly {one} witnessed at this height ({one/total:.9%}).")
        print(f"At least one height in {k}..{high} yields {anyk} ({anyk/total:.9%}).")

