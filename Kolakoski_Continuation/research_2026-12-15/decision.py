#!/usr/bin/env python3
"""Exact classification changes at powers of three and their doubles."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache

from information_profiles import Layer, build, census
from verify_complexity import DATA, compare, rows
from verify_decay import exp_up
from verify_dilation import logs, LQ, GL, GU, Q
from verify_oscillation import INITIAL, S, V, LOW, early


def decisions(law, prior=F(1)):
    """Strictly prefer the uniform model. Ties go to the canonical model."""
    total = sum(law.values())
    canonical = F()
    uniform = F()
    for size, count in law.items():
        if size > total*prior:
            canonical += F(count, size)
            uniform += F(count, total)
    assert sum(F(k, z) for z, k in law.items()) == 1
    gain = sum(max(0, F(k, total)-prior*F(k, z)) for z, k in law.items())
    assert gain == uniform-prior*canonical
    return canonical, uniform, gain


def moment_bounds(horizon, last, cost, bcost, floors, drops):
    # The maximum of F_0 occurs at z = q gamma/(2(gamma-1)).
    zlo = Q*GU/(2*(GU-1))
    zhi = Q*GL/(2*(GL-1))
    peak = F(5136, 100000)
    assert logs(2*(2-Q/zhi))[1]-(GL-1)*logs(6*zlo)[0] < logs(peak)[0]
    assert logs(LOW)[0]+(last-horizon-2)*LQ+last*logs(1-F(1, 3*8192))[0] > 0
    M = INITIAL*exp_up(S*cost)
    va = F(100232, 100000)*exp_up(cost/9)-1
    vb = F(100752, 100000)*exp_up(bcost/9)-1
    small = 1/Q**32
    for level, (z, lower) in enumerate(zip(floors, drops), 1):
        assert logs(peak*M)[1]+GU*logs(z+small)[1] < logs(level)[0]
        assert z*Q**32-3 > 512000
        # Allow for the tail increase and the change of total variation.
        need = lower+small+F(1, 1000)
        if level == 1:
            assert z < 3 and Q*need < 1
            assert (5-Q*z)**2+25*vb < (1-Q*need)**2
        else:
            assert z < 4 and need < 1
            assert (4-z)**2+16*va < (1-need)**2
    print(f"Both decision probabilities drop by more than {drops[0]} and {drops[1]}"
          f" for j = 32 to {horizon}")


def bounds():
    early()
    for name, scale, bound in [("strong", 6, 100232), ("single", 5, 100752)]:
        r = next(r for r in rows(DATA/(name+"_levels.csv")) if r["j"] == "30")
        n, a, s, t = (int(r[k]) for k in ("words", "minimum", "mass", "squares"))
        assert (t+8*s+16*n)/(n*(scale*Q**30)**2) < F(bound, 100000)
        assert a+4 >= 747985
    v = F(43, 10000)
    assert F(1, 8192)+F(3071, 747985) < v
    r = Q-F(1, 16384)
    assert F(1, 8192)+3071/((747985-3071/(2*(r-1)))*r**34) < F(1, 8191)
    for h, first, second, a, b in [(1000000, 2980, 3849, 180, 700),
                                   (6500000, 2957, 3819, 75, 500)]:
        last = h+2000
        late = F(last, 8191**2)
        moment_bounds(h, last, 34*V**2+late, 34*v**2+late,
                      [F(first, 1000), F(second, 1000)], [F(a, 1000), F(b, 1000)])


def main(write):
    bounds()
    strong = [Layer(0, 0, [(0, 1)])]+build("strong")
    single = build("single")
    cap = strong[-1].lo
    assert cap == 1001871
    pow3 = [3**i for i in range(len(strong)+2)]

    @lru_cache(None)
    def count(n):
        return 2*n+sum(b(n) for b in strong[1:])

    @lru_cache(None)
    def window(n):
        t = 0
        while n >= strong[t+1].hi:
            t += 1
        total, d, _, law = census(n, t, strong, single, pow3)
        out = Counter({pow3[h] << e: k for h, e, k in law if k})
        assert total == count(n) == sum(out.values())
        assert F(*d) == decisions(out)[-1]
        return out

    def above(n, j, c):
        k = j+c-2
        assert 0 <= k < len(single)
        x = single[k](n)-strong[k+1](n)
        y = 2*strong[k](n)-single[k](n)
        if c == 1:
            return F(2*x+y, 2*pow3[j])
        return F(y, 2*pow3[j])

    def checked_tail(n, j, c):
        cutoff = c*pow3[j]
        tail = sum(F(k, z) for z, k in window(n).items() if z > cutoff)
        assert tail == above(n, j, c)
        return tail

    direct = {}
    for row in rows(DATA/"cylinder_counts.csv"):
        n, j, e, k = map(int, row.values())
        direct.setdefault(n, Counter())[pow3[j] << e] = k
    for n, z in direct.items():
        assert window(n) == z
        if n == cap:
            n -= 1
            z = window(n)
        for ratio in [F(4, 5), F(1), F(6, 5)]:
            a, b, d = decisions(z, ratio)
            next_d = decisions(window(n+1), ratio)[-1]
            assert abs(next_d-d) <= 1-F(count(n), count(n+1))
        for j in range(1, len(single)):
            for c in (1, 2):
                delta = checked_tail(n+1, j, c) - checked_tail(n, j, c)
                assert 0 <= delta <= F(2, 3)**j
    output = []
    for j in range(1, len(strong)):
        for c in (1, 2):
            level = c*pow3[j]
            if count(cap) < level:
                break
            a, b = 1, cap
            while a+1 < b:
                n = (a+b)//2
                if count(n) < level:
                    a = n
                else:
                    b = n
            m, k = count(a), count(b)
            assert m < level <= k
            prev_level = 2*pow3[j-1] if c == 1 else pow3[j]
            next_level = 2*pow3[j] if c == 1 else pow3[j+1]
            assert prev_level <= m and k < next_level
            old, now = window(a), window(b)
            pa, ua, da = decisions(old)
            pb, ub, db = decisions(now)
            delta = checked_tail(b, j, c)-checked_tail(a, j, c)
            mass = F(old[level], level)
            assert mass-delta == pa-pb and 0 <= delta <= F(2, 3)**j
            assert (ua-ub)-(pa-pb) == da-db
            assert abs(da-db) <= 1-F(m, k)
            output.append((j, c, level, b, m, k, pa, pb, ua, ub, mass, delta, pa-pb, ua-ub, db-da))
    header = ("j,c,level,first_n,count_before,count_after,canonical_before,canonical_after,"
              "uniform_before,uniform_after,mass_before,tail_gain,canonical_drop,uniform_drop,tv_change")
    compare(DATA/"decision.csv", header, output, write)
    print(f"{len(output)} crossings through length {cap}, {len(direct)} reference spectra")
    for j, c, _, n, *v in output[-5:]:
        print(f"{c} * 3^{j} at n={n}: canonical drop {float(v[-3]):.10f}, "
              f"uniform drop {float(v[-2]):.10f}, TV change {float(v[-1]):+.10g}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    main(p.parse_args().write)
