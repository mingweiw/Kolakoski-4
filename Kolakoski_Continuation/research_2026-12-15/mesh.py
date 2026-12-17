#!/usr/bin/env python3
"""Piecewise quadratic checks for the two-orientation pressure inequality."""
import argparse
from functools import lru_cache
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil, floor

from verify_complexity import DATA, SCALE, compare, log_bounds, rows
from growth import Q, price

D = 144        # vertex lattice in mesh units
UNIT = 10**8   # denominator of rational value parameters
R = F(2, 3)
HEADER = ("h,scalar_q,r_den,K_num,K_den,m,cap,vertices,gain_up_x1e9,"
          "theta_up_x1e9,exponent_upper_x1e15,J_upper_x1e15,"
          "twos_lo_if_tests_x1e15,twos_hi_if_tests_x1e15")
TESTS = [(12,240,720,F(181,100),9,5),
         (33,8192,32000,F(1),12,12),
         (33,28000,84000,F(21,8),42,16)]


def cross(u,v):
    a,b,c = u
    x,y,z = v
    return (b*z-c*y, c*x-a*z, a*y-b*x)


@lru_cache(None)
def vertices(m, cap):
    assert m%3 == 0 and 0 < cap <= m
    u = 2*m//3
    # Coordinates in mesh units. Include both orientations of |x-y|.
    families = [
        ((1,0,0), range(u+1)), ((0,1,0), range(cap+1)), ((0,0,1), range(cap+1)),
        ((2,2,0), sorted(set(range(0,2*m+1,2)) | set(range(0,2*m+1,3)))),
        ((2,-2,0), range(-2*m,2*m+1,3)),
        ((2,2,3), range(0,3*m+1,3)), ((2,-2,3), range(0,3*m+1,3)),
        ((-2,2,3),range(0,3*m+1,3)),
    ]
    seen = set()
    for (a,aa),(b,bb),(c,cc) in combinations(families,3):
        e,f,g = cross(b,c),cross(c,a),cross(a,b)
        det = sum(x*y for x,y in zip(a,e))
        if not det:
            continue
        assert 48%det == 0
        factor = D//det
        for i,j,k in product(aa,bb,cc):
            x = (e[0]*i+f[0]*j+g[0]*k)*factor
            if not 0 <= x <= D*u:
                continue
            y = (e[1]*i+f[1]*j+g[1]*k)*factor
            if not 0 <= y <= min(D*cap,D*m-x):
                continue
            z = (e[2]*i+f[2]*j+g[2]*k)*factor
            if 0 <= z <= D*cap and 2*(x+y)+3*z <= 3*m*D:
                assert x%3 == y%3 == 0
                seen.add((x,y,z))
    assert (0,0,0) in seen and (0,cap*D,0) in seen
    return tuple(sorted(seen))


def points(m, cap):
    return [(x,y) for x in range(2*m//3+1) for y in range(min(m-x,cap)+1)]


def blend(x, y):
    """Barycentric weights on the two triangles, numerators over D."""
    i,a = divmod(x,D)
    j,b = divmod(y,D)
    if a+b <= D:
        triplet = [((i,j),D-a-b), ((i+1,j),a), ((i,j+1),b)]
    else:
        triplet = [((i+1,j+1),a+b-D), ((i+1,j),D-b), ((i,j+1),D-a)]
    return [(p,v) for p,v in triplet if v]


def formula(m, x, y, z):
    """Return constant, A, B and stencil for 2*(m D)^2 times the cost."""
    pos, neg = 2*(x+y)//3, 2*abs(x-y)//3
    a = pos*pos+neg*neg-2*x*x
    b = 2*(z*z-y*y)
    weights = {}
    for xx,yy,t in ((pos,z,1),(neg,z,1),(x,y,-2)):
        for key,v in blend(xx,yy):
            weights[key] = weights.get(key,0)+t*v*m*m*D
    return 2*y*y, a, b, weights


def verify(m, cap, params):
    A,B,*grid = params
    assert A <= 0 <= B and 9*(UNIT-B)+4*A >= 0
    labels = points(m,cap)
    assert len(grid) == len(labels)
    values = dict(zip(labels, grid))
    best = 0
    for x,y,z in vertices(m,cap):
        t,a,b,w = formula(m,x,y,z)
        best = max(best,t*UNIT+a*A+b*B+sum(values[k]*v for k,v in w.items()))
    # Coordinate Lipschitz bounds, and a bound on the oscillation.
    du = max(abs(values[x+1,y]-v) for (x,y),v in values.items() if (x+1,y) in values)
    dv = max(abs(values[x,y+1]-v) for (x,y),v in values.items() if (x,y+1) in values)
    lx = (m*du-2*A*R)/UNIT
    ly = (m*dv+2*B*F(cap,m))/UNIT
    osc = (max(grid)-min(grid)-A*R**2+B*F(cap,m)**2)/UNIT
    return F(best,2*(m*D)**2*UNIT), lx, ly, osc


def fit(m,cap):
    # Optional discovery only. All subsequent verification is rational.
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import coo_matrix
    labels = points(m,cap)
    index = {p:i+3 for i,p in enumerate(labels)}
    rhs,rr,cc,ww = [],[],[],[]
    def add(pairs,r):
        for k,v in pairs:
            if v:
                rr.append(len(rhs)); cc.append(k); ww.append(v)
        rhs.append(r)
    add([(1,-4),(2,9)],9)
    for (x,y),i in index.items():
        for j in ((x+1,y),(x,y+1)):
            if j in index:
                for s in (1,-1):
                    add([(i,s),(index[j],-s)],2/m)
    div = 2*(m*D)**2
    for x,y,z in vertices(m,cap):
        t,a,b,w = formula(m,x,y,z)
        add([(0,-1),(1,a/div),(2,b/div)]+[(index[k],v/div) for k,v in w.items()],-t/div)
    A = coo_matrix((ww,(rr,cc)),shape=(len(rhs),len(index)+3)).tocsr()
    c = np.zeros(A.shape[1])
    c[0] = 1
    bounds = [(0,1),(-2,0),(0,1)]+[(0,2)]*len(labels)
    opt = linprog(c,A,rhs,bounds=bounds,method="highs-ds")
    if not opt.success:
        raise ValueError(opt.message)
    a,b,*rest = [round(x*UNIT) for x in opt.x[1:]]
    b = min(b, (9*UNIT+4*a)//9)
    return [a,b,*rest]


def admissible(test, beta):
    h,q,den,K,m,cap = test
    assert 1 <= K and K*cap >= m
    r = F(1,den)
    bound = F(1,3*q)
    for _ in range(2):
        bound = min(bound,beta/(3*(Q*(1-bound))**h))
    assert bound <= r < F(1,100)
    a = Q*(1-r)
    k0 = beta/(3*r*a**h*(1-a**(-h-1)))
    assert K >= (1+r)*k0+r/(1-r) and R*K >= k0/a
    return r


def prove(test,row,params):
    h,q,den,K,m,cap = test
    beta,_ = price(row)
    r = admissible(test,beta)
    gain,lx,ly,osc = verify(m,cap,params)
    theta = K*K*(gain+lx*R*r/(1-r)+ly*r/((1-r)*K)+osc*((1-r)**-2-1))
    assert 0 < theta < 1
    loq = log_bounds(Q)[0]
    hi2 = log_bounds(F(2))[1]

    def enough(i):
        v = F(i,SCALE)
        b = v*(v+1)*r*r/2+r**4*(5-3*r*r)/(1-r*r)**2
        return v*loq-hi2 >= theta*b

    lo,hi = SCALE,2*SCALE
    assert not enough(lo) and enough(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if enough(mid):
            hi = mid
        else:
            lo = mid
    assert enough(hi) and not enough(hi-1)
    v = theta*r*r/(1-r)
    low, high = Q*(1-v/2)-1, Q/(1-v/2)-1
    print(f"h={h} Q={q} mesh {m}, {len(vertices(m,cap))} vertices, "
          f"gain {float(gain):.9f}, theta <= {ceil(theta*10**9)}/1e9, "
          f"exponent <= {hi+SCALE}/1e15")
    return [h,q,den,K.numerator,K.denominator,m,cap,len(vertices(m,cap)),
            ceil(gain*10**9),ceil(theta*10**9),hi+SCALE,ceil(SCALE*v/2),
            floor(SCALE*low),ceil(SCALE*high)]


def available():
    scalar = {int(r["q"]) for r in rows(DATA/"slope_summary.csv")}
    stack = {}
    for r in rows(DATA/"fixed_summary.csv"):
        if r["mode"]=="final_fixed":
            scalar.add(int(r["q"]))
        if r["mode"]=="stack_fixed":
            stack[int(r["h"])] = r
    for test in TESTS:
        h,q = test[:2]
        if h in stack and q in scalar:
            assert int(stack[h]["base_q"]) <= q
            yield test,stack[h]


def run(fitting,write):
    path = DATA/"mesh_parameters.csv"
    data,p = [],[]
    it = None if fitting else iter(rows(path))
    for test,row in available():
        h,q,den,K,m,cap = test
        if fitting:
            params = fit(m,cap)
        else:
            x = next(it)
            assert (h,q,m,cap) == tuple(int(x[k]) for k in ("h","q","m","cap"))
            params = list(map(int,x["parameters"].split()))
        p.append((h,q,m,cap," ".join(map(str,params))))
        data.append(prove(test,row,params))
    if it is not None:
        assert next(it,None) is None
    if fitting or not write:
        compare(path,"h,q,m,cap,parameters",p,write)
    compare(DATA/"mesh.csv",HEADER,data,write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--fit",action="store_true")
    cli.add_argument("--write",action="store_true")
    args = cli.parse_args()
    run(args.fit,args.write)
