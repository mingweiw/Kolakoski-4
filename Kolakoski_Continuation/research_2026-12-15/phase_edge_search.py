#!/usr/bin/env python3
"""Optional search for the free product trial functions in phase_edge.md.

Needs NumPy and SciPy. Floating point is used only to propose the integer
witness. Run phase_edge.py --input FILE to prove the resulting bound.
The eigenspaces and orthogonal factors can vary across BLAS implementations.
"""
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
import scipy.linalg as la
from scipy.sparse import csr_matrix

from phase_edge import INVERSE, arcs


def subdivision(k):
    """Replace length-m template edges by chains with conductance m."""
    size = 1<<k
    links = []
    for u,v,w in arcs(k):
        for j,g in enumerate(w):
            b = v if j+1==len(w) else size
            links.append((u,b,g,len(w)))
            size += int(b==size)
            u = b
    diag = np.zeros(size)
    moves = np.zeros((3,size,size))
    for a,b,g,c in links:
        diag[a] += c
        diag[b] += c
        moves[g,a,b] += c
        moves[INVERSE[g],b,a] += c
    return diag,moves


def response(diag,moves,limit):
    """Eliminate outward subtrees, keeping the transfer at the slowest change."""
    sparse = [csr_matrix(x) for x in moves]
    d = np.diag(diag)
    old = np.zeros_like(moves)
    best, chosen = float("inf"), None
    for t in range(limit):
        common = d-sum(old)
        new, coeff = np.empty_like(old), np.empty_like(old)
        try:
            for i in range(3):
                # Exclude the incoming direction and invert by Cholesky.
                l,_ = la.cho_factor(common+old[INVERSE[i]],lower=True,check_finite=False)
                x,info = la.lapack.dpotri(l,lower=True,overwrite_c=True)
                if info:
                    raise la.LinAlgError("failed inverse")
                x = np.tril(x)
                x[np.diag_indices(len(diag))] *= 0.5
                coeff[i] = sparse[i].dot(x+x.T).T
                new[i] = sparse[i].dot(coeff[i])
        except la.LinAlgError:
            break
        error = np.sum(new-old)
        if t%25==0:
            print("Elimination",t,error,flush=True)
        if error<best:
            best,chosen,step = error,coeff.copy(),t
        elif error>best*1.02 and t>80:
            break
        old = new
    if chosen is None:
        raise ValueError("no usable response")
    print("Chosen step",step,"change",best,flush=True)
    return chosen


def covariances(p,count,limit):
    """Power iteration on the three incoming directions with a common scale."""
    cov = np.stack([np.eye(len(p[0]))]*3)
    active = [np.flatnonzero(np.max(np.abs(a),axis=0)>1e-11) for a in p]
    target = [np.flatnonzero(np.max(np.abs(a),axis=1)>1e-11) for a in p]
    maps = [p[i][np.ix_(u,v)] for i,(u,v) in enumerate(zip(target,active))]
    source = [np.ix_(x,x) for x in active]
    rows = [np.ix_(x,x) for x in target]
    for t in range(limit):
        total = sum(cov)
        new = np.zeros_like(cov)
        for i,b in enumerate(maps):
            new[i][rows[i]] = b@((total-cov[INVERSE[i]])[source[i]])@b.T
        scale = new[:,:count,:count].trace(axis1=1,axis2=2).sum()
        new /= scale
        error = np.max(abs(cov-new))
        cov = new
        if t%25==0:
            print("Covariance",t,error,scale,flush=True)
        if error<1e-11:
            break
    return cov


def propose(cov,p,k,bits=50):
    factors, inverse = [], []
    for b in cov:
        eigen, vectors = np.linalg.eigh((b+b.T)/2)
        ids = [j for j in np.argsort(-eigen) if eigen[j]>1e-9]
        v = vectors[:,ids].T
        factors.append(np.sqrt(eigen[ids])[:,None]*v)
        inverse.append(v.T/np.sqrt(eigen[ids]))
    sizes = [len(x) for x in factors]
    starts = np.cumsum([0]+sizes)
    operators = []
    scale = 1<<bits
    for i in range(3):
        x = np.vstack([a@p[i].T@inverse[i] if j!=INVERSE[i] else np.zeros((len(a),sizes[i]))
                       for j,a in enumerate(factors)])
        u,_,vh = np.linalg.svd(x,full_matrices=False)
        cols = u@vh
        blocks = []
        for j in range(3):
            if j==INVERSE[i]:
                blocks.append([])
            else:
                y = cols[starts[j]:starts[j+1]]
                blocks.append(np.rint(y*(scale*(1-1e-9))).astype(np.int64).tolist())
        operators.append(blocks)
    vectors = [[np.rint(x[:,i]*scale).astype(np.int64).tolist() for x in factors]
               for i in range(1<<k)]
    return dict(height=k,bits=bits,sizes=sizes,vectors=vectors,operators=operators)


def run(k,lam,back,forward,out):
    diag,moves = subdivision(k)
    diag[:1<<k] += lam-4
    p = response(diag,moves,back)
    cov = covariances(p,1<<k,forward)
    data = propose(cov,p,k)
    with out.open("xb") as f:
        with gzip.GzipFile(filename="",mode="wb",fileobj=f,mtime=0,compresslevel=4) as g:
            g.write((json.dumps(data,separators=(",",":"))+"\n").encode())
    print("Run phase_edge.py --input",out,"to check this proposed witness.")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--height",type=int,default=4)
    p.add_argument("--shift",type=float,default=3.619)
    p.add_argument("--back",type=int,default=600)
    p.add_argument("--forward",type=int,default=500)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    run(args.height,args.shift,args.back,args.forward,args.out)
