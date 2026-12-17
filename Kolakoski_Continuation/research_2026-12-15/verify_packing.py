#!/usr/bin/env python3
"""Check return packing via existing positive masses and an exact renewal bound."""
from fractions import Fraction as Q

from verify_complexity import DATA, rows


def first_triple():
    data = {}
    for r in rows(DATA/"returns.csv"):
        d,h = int(r["lag"]),int(r["h"])
        assert (d,h) not in data
        m = int(r["cut_return"])-int(r["cut_first"])
        assert m>=0
        assert (m>0) == (int(r["physical_return"])>int(r["physical_first"]))
        data[d,h]=m
    assert set(data)=={(d,h) for h in range(1,25) for d in range(2,1025,2)}
    out = [min(d for d in range(2,1025,2) if data[d,h]) for h in range(1,25)]
    assert out==sorted(out) and out[-1]==292 and data[292,24]==51018336
    return out


def periodic_cutoff():
    tab = [r for r in rows(DATA/"periodic_paths.csv") if r["period"]=="17"]
    assert int(tab[-2]["depth"])==51 and int(tab[-2]["pairs"])==6
    assert int(tab[-1]["depth"])==53 and int(tab[-1]["pairs"])==0
    assert int(tab[-1]["total"])==193700001
    return 18


def renewal(span,N,first):
    row, = (r for r in rows(DATA/"growth.csv") if r["h"]=="33")
    low = Q(int(row["lower_x1e15"]),10**15)
    high = Q(int(row["upper_x1e15"]),10**15)
    u = Q(int(row["prefactor_hi_x1e6"]),10**6)
    assert (low,high,u)==(Q(1499984389662743,10**15),Q(1500015600271525,10**15),
                          Q(2058023,10**6))
    a = high/low
    # An upper bound on expected visits at all j in [0,N).
    assert N>first
    return (1+low**(-first))/(1-1/low)+2*u/span*(a**N-a**first)/(a-1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    values = first_triple()
    print("First positive excesses over first-return mass at all heights",values)
    first = periodic_cutoff()
    upper = renewal(values[-1],4200,first)
    assert upper < Q(64615,1000) < Q(4200,65)
    assert 18-16/Q(149998,100000)**2 > Q(1088,100)
    print("Through 4199 steps the expected visits including time zero are below 64.615")
    print("Mean return exceeds 65. Stationary probability at a letter is at most 1/146.")
