#!/usr/bin/env python3
"""Finite canonical digit variance using integer array bounds and the mesh."""
import argparse
from fractions import Fraction as F
from math import ceil

from growth import price
from mesh import Q, R, available, verify
from verify_complexity import DATA, compare, rows

HEAD = ("h,scalar_q,r_den,K_num,K_den,activation,delay,m,seed2_lower,"
        "eta_up_x1e12,delta_up_x1e12,average_up_x1e12,"
        "energy_up_x1e15,phase_up_x1e15")
DEN = {(12,240):699, (33,8192):31990, (33,28000):83999}


def base_bounds(q, stop):
    sources = [(int(x["h"]), int(x["q"]), int(x["max_charge"]))
               for x in rows(DATA/"slope_summary.csv")]
    if q > max(q0 for _,q0,_ in sources):
        sources += [(int(x["h"]), int(x["q"]), int(x["complete_error_xq"]))
                    for x in rows(DATA/"fixed_summary.csv") if x["mode"]=="final_fixed"]
    h, _, cost = next(item for item in sources if item[1] == q)
    a = Q-F(1,2*q)
    e = F(cost, q)
    c = e/(2*(a-1))
    lower = {int(x["m"]):int(x["minimum_seed2"]) for x in rows(DATA/"phase_certificate.csv")}
    # Use the strongest known complete-tile inequality at each later step.
    j = max(lower)
    for i in range(j,stop):
        lower[i+1] = max(ceil((Q-F(1,2*q0))*lower[i]-F(cost,2*q0))
                         for h0,q0,cost in sources if i>=h0)
        assert lower[i+1] > lower[i]
    assert lower[max(h,j)] > c+1
    return h,a,e,c,j,lower


def analyze(test,row,params,stop=850):
    h,q,_,K,m,cap = test
    den = DEN[h,q]
    r = F(1,den)
    beta,charge = price(row)
    p = h+1
    layers = 4 if h<=12 else 2
    base,a,error,c,j0,lower = base_bounds(q,stop)
    gain,lx,ly,osc = verify(m,cap,params)
    eta0 = beta*sum(a**(-h-i*p) for i in range(layers))+6*a**(-layers*p)
    eta1 = layers*charge+(layers*beta+6)*c
    start = max(base+layers*p,j0)
    for j in range(start,stop-64):
        L = lower[j]
        eta = (eta0+eta1/L)/(3*r*K)
        cap0 = min(eta, (F(1,q)+error/L)/(3*r*K))
        delta = r/((1-r)*K)+1/(2*r*K*L)
        if (eta <= 1-r and cap0 <= min(1/K,F(cap,m))
                and (1+r)*eta+delta <= 1):
            break
    else:
        raise AssertionError("no activation within range")
    J = j+1
    adjusted = gain+lx*R*r/(1-r)+ly*delta+osc*r
    best = None
    for delay in range(12,41):
        for target in range(J+delay,stop+1):
            span = target-J-delay+1
            energy = (3*r*K)**2*(adjusted+osc/span)+F(1,3**delay)
            threshold = F(95,32)*energy*Q**target/lower[target]
            if best is None or threshold < best[0]:
                best = (threshold,energy,delay,target)
    bound,energy,delay,target = best
    assert 0 < energy < bound < 1
    print(f"h={h} q={q} J={J} delay={delay} m={target}, "
          f"energy <= {ceil(energy*10**15)}/1e15, phase <= {ceil(bound*10**15)}/1e15")
    return [h,q,den,K.numerator,K.denominator,J,delay,target,lower[target],
            *(ceil(v*10**12) for v in (eta,delta,adjusted)),
            ceil(energy*10**15),ceil(bound*10**15)]


def run(write):
    params = {(int(x["h"]),int(x["q"])):list(map(int,x["parameters"].split()))
              for x in rows(DATA/"mesh_parameters.csv")}
    data = [analyze(t,r,params[t[0],t[1]]) for t,r in available() if t[:2] in DEN]
    compare(DATA/"finite_energy.csv", HEAD, data, write)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    run(args.write)
