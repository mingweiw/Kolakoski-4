# Whole window laws at each individual length

17 December 2026 · Proposed proof for review

Use \(V_m\) from the [two-digit criterion](bulk_equivalence.md), the mean square of \(\Delta/m\) for a uniform right-special word of length \(m\). Define
\[
              e_N=\frac1N+\sup_{m\ge N}V_m,\qquad q=3/2 .
\]
At length \(n\), take a uniform word from the full smooth language. Observe \(k\) digits either at its first possible site, at the last, or at a uniform admissible site. Denote any of these three laws by \(\mu_{n,k}\). No wrap-around is needed.

**Theorem.** For integers \(N\ge 4,\ h\ge1,\ 2N^2q^h\le n,\ 1\le k\le n/2\),
\[
 \boxed{\qquad
 \|\mu_{n,k}-\rho_k\|_{\rm TV}
       \le C\left(h e_N^{1/3}+(k-1)q^{-h}+\frac{k}{n}\right).\qquad}       \tag{1}
\]
Here \(\rho_k\) is the [canonical window law](circular.md) and \(C\) is an absolute constant.

In particular \(V_m\to0\) implies all three convergences at each fixed \(k\), first letting \(n,N\) grow with \(h\) fixed and then sending \(h\) to infinity. If \(V_m=O(m^{-\delta})\) for some \(\delta>0\), every \(k\le n^{1-\eta}\), for any fixed \(0<\eta<1\), is allowed. Take \(h=\lfloor(1-\eta/2)\log_q n\rfloor\) and \(N=\lfloor n^{\eta/5}\rfloor\) for large \(n\). The estimates on \(V_m\) are hypotheses.

## 1. An exact decomposition

Use vectors of counts of \(k\)-digit words. Let \(F_A(m)\) total all linear windows over the set \(A\) of length \(m\), and \(P_A(m)\) total the first windows. Use \(L,R,B\) for all smooth, right-special and strong words. Counts vanish for \(m<k\). Write \(u=P_L(k)\), the vector with one at every admissible word, and \(\check v\) for the vector on reversed strings.

The [one-step identities](bulk_changes.md) give for \(n\ge k\)
\[
\begin{aligned}
 P_L(n)&=u+\sum_{m<n}P_R(m),\\
 F_L(n)&=(n-k+1)u+\sum_{m<n}(n-m)\big(P_R(m)+\check P_R(m)\big)\\
       &\hspace{16mm}+\sum_{m<n}(n-1-m)F_B(m).
\end{aligned}                                                        \tag{2}
\]
All sums start at 1. In detail \(F_R(l)=\sum_{m<l} F_B(m)+\sum_{m\le l}P_R(m)\), since \(F_R(k)=P_R(k)\). Sum \(F_L(l+1)-F_L(l)=F_R(l)+\check P_L(l+1)\) from \(k\) onwards. The coefficient on the last line of (2) is important for a window that can start at every site.

For a real cutoff \(x\) use three unnormalized measures on nonempty words with a mark.

| Sample | Mark | Mass per mark at length \(m\) |
|---|---|---:|
| Right special, sharp cutoff | First site | \(\mathbf1_{\{m<x\}}\) |
| Right special, linear weight | First site | \((x-m)_+\) |
| Strong, linear weight | Every site | \((x-m)_+\) |

At \(x\ge 8\) the masses of the three measures are comparable respectively to \(P(\lceil x\rceil), xP(\lceil x\rceil), xP(\lceil x\rceil)\). Here and below use \(P(n)\asymp nR(n)\) and \(R(2n)\le8R(n)\) from the [overlap bound](bulk_sides.md). The first two estimates follow by summation, restricting to \(m<x/2\) for the second lower bound. For the strong upper bound there are at most \(R(\lceil x\rceil)\) words to consider. For the lower bound stop the two binary strong trees the first time the length reaches \(t=\lfloor x/6\rfloor\). There are \(R(t)\) leaves, since each shorter nonempty strong word adds one leaf starting from two. Length at stopping is at most \(2t\). Each leaf therefore contributes at least a constant times \(x^2\).

## 2. A one-step comparison

Write \(\nu_x\) for one of the three measures normalized to mass one. In the right-special cases send a mark at a parent equally, with **one third of its mass per child**, to all its right-special children under integration. In the strong case integrate with both colors, giving one third of the mass at a marked digit to each site of its literal expansion in both children. Use \(T\) for the appropriate map.

The input digit \(a\) gives \(2a\) marks in both constructions. On measures invariant under exchange of digits the map preserves total mass. It always produces an exchange-symmetric image. On exchange-symmetric signed measures it contracts the sum of absolute values because \(|T\sigma|\le T|\sigma|\).

We claim uniformly for \(x\ge N^2\) that
\[
                  \|\nu_x-T\nu_{x/q}\|_1=O(e_N^{1/3}).               \tag{3}
\]
A child of \(v\) of length \(m\) has length \(qm+\Delta(v)/2+a\), where \(a\) is one or two extra sites. Each child has a unique parent, except for the bounded roots. Only parents of length at most \(x\) need be considered in this comparison. Put \(p=P(\lceil x\rceil)\). We have
\[
 \sum_{v\in R,\ |v|\le 2x}\Delta(v)^2=O(e_N x^2 p),\qquad
 \sum_{v\in B,\ |v|\le x}|\Delta(v)|^3=O(e_N x^2 p).                \tag{4}
\]
For the first estimate sum \(V_m m^2 R(m)\), bounding the short lengths by \(N^2\) per word and using doubling. For the second use the [disjoint paths](bulk_variance.md). Every strong word of discrepancy magnitude \(a\) contributes at least \(a^3/3\) in squared discrepancies along the first \(a\) new right-special extensions. Their lengths are at most \(2x\).

Compare unnormalized masses first, writing \(M_x\) for the unnormalized measure. For a linear weight compare \(M_x\) with \(3q TM_{x/q}\). Each ordinary mark in the latter receives \((x-qm)_+\), so the difference per matched mark is at most \(2+|\Delta(v)|/2\). For the right-special case, Cauchy–Schwarz and (4) bound the sum by \(O(p+e_N^{1/2}xp)\). For the strong case there are at most \(4m\) literal marks per parent over both children. With \(O(p/x)\) parents, Hölder and (4) bound their error by
\[
             O\big(p+x(p/x)^{2/3}(e_N x^2 p)^{1/3}\big)
                =O(e_N^{1/3}xp).
\]
The at most four new padded marks per parent together cost \(O(p)\). The bounded roots cost \(O(x)\).

For the sharp cutoff compare to \(3TM_{x/q}\). Put \(r=e_N^{1/3}\). Apart from \(O(1)\) root terms, disagreement requires either \(|m-x/q|\le 4rx\) or \(|\Delta(v)|>rx\). The first band has \(O(rp)\) right-special parents by doubling and monotonicity of \(R\). For the second use (4), which gives \(O(e_N p/r^2)=O(rp)\). Each parent gives at most four children. The estimates prove (3), since normalizing two positive measures adds at most another copy of their absolute mass error relative to the first mass.

## 3. Marks after many steps

Iterate (3) using the contraction. For \(x=n\) or \(n-1\) the accumulated cost through \(h\) steps is \(O(he_N^{1/3})\) under our size condition.

Under \(T^h\nu_{x/q^h}\) the digit of the original mark, entering colors and offset have the uniform slot law. For the strong case this is the [literal tile construction](dirichlet_windows.md). Each step follows all literal sites, and the earlier rows determine the parity flips of the entering colors at the tracked digit. For the right-special case this is the [shifted construction](bulk_windows.md), since the left guard and its optional deletion give all offsets of the shifted first tile. In either case each possible slot has mass \(1/(2\cdot3^h)\). Matching the same slot to the canonical law fixes the next \(k\) digits except at up to \(k-1\) terminal offsets per tile type. The failure probability is at most \((k-1)q^{-h}\).

For the original measures we may fill an incomplete window arbitrarily before applying the comparison. In (2) these incomplete marks are simply omitted. At the sharp cutoff, at most \(P(k)\) marks are lost. At a linear cutoff at most \(nP(k)\) right-special mass is lost, or at most \(knR(n)\) strong mass. For example each strong word loses at most \(k-1\) sites. These costs divided by the respective masses are \(O(k/n)\), using convexity of \(P\) or \(P(k)\le1+kR(n)\). The terms involving \(u\) cost the same fraction. Reversal preserves the canonical law. Add the estimates in (2) and divide by \(P(n)\) or by \((n-k+1)P(n)\). This proves (1).

The argument applies directly to a single length at a time, including the two endpoints. It does not require a limiting leading coefficient for \(P(n)\) or a power law for the number of words of an individual derivative height.
