# Exponential length tails and the speed from one collision count

15 December 2026

Let \(q=3/2\). For a height \(h\), choose the seed and entering colors independently and fairly, and let \(L_h\) be the output length. Its distribution at cuts is \(P_h\). Write \(m_h=L_h/q^h\) and \(dQ_h=m_h\,dP_h\). This latter probability is the law at a canonical physical site. We can work on the \(2^h\) complementary pairs since neither probability distinguishes their orientations. At \(h=0\) use the unit length.

The canonical log growth is \(\chi=\log q+J\), where \(J=\int g\log g\,d\sigma\), \(g(e)=(1+e[2])/q\) on horizontal ergodic components with distribution \(\sigma\). See the [component formula and almost sure growth theorem](../background/985.md). This note gives a one-sided exponential deviation estimate, then a quantitative conditional conclusion for the prescribed sequence. There is no assumption that the digit mean exists in the growth estimates.

## Length moments under concatenation

Define \(F_h(t)=E_{P_h}m_h^t\). Then
\[
 F_{j+k}(t)\ \begin{cases}
     \le F_j(t)F_k(t)&t\le0\ \text{or}\ t\ge1,\\
     \ge F_j(t)F_k(t)&0\le t\le1 .
 \end{cases}                                                       \tag{1}
\]
Indeed after \(j\) expansions the length \(\ell\) is already known before revealing the color of that row, or the seed for \(j=0\). The normalized length after \(k\) further expansions is \(m_j\) times the mean of the \(\ell\) normalized descendant lengths of its letters. Each summand has law \(m_k\) under \(P_k\), conditionally on the revealed history. Each particular letter is fair by complementation. For either choice of that row the lower starting colors at a given letter are a permutation of the original \(k\) independent colors, by passing through the preceding letters. No assertion of independence between the summands is needed. Apply Jensen. This uses the [conditional convexity argument in the archive](../spikes.md).

The limit \(\Phi(t)=\lim_h h^{-1}\log F_h(t)\) exists for all real \(t\) by (1) and the elementary subadditive lemma. The values are finite by \(1\le L_h\le2^h\). The function is convex, with \(\Phi(0)=\Phi(1)=0\). For \(t>1\) or \(t<0\) it is the infimum of the finite rates. In particular
\[
                  \boxed{\quad \Phi'_+(1)=J .\quad}               \tag{2}
\]
For the lower bound, Jensen gives \(\log F_h(1+t)\ge t E_{Q_h}\log m_h\) for \(t>0\). The last expectation divided by \(h\) tends to \(J\) by the canonical growth theorem and bounded convergence. For the reverse bound, at any fixed \(j\ge1\), \(\Phi(1+t)\le j^{-1}\log F_j(1+t)\). Divide by \(t\), send \(t\downarrow0\) and then \(j\to\infty\). The derivative of the finite sum at one is \(E_{Q_j}\log m_j\). This proves (2). It says nothing about the left derivative at one.

For every fixed \(\epsilon>0\), some \(c_\epsilon>0\) therefore satisfies
\[
         Q_h\{\log L_h\ge h(\chi+\epsilon)\}\le e^{-c_\epsilon h}
             \quad\text{for all sufficiently large }h .          \tag{3}
\]
Choose \(t>0\) with \(\Phi(1+t)<t(J+\epsilon/2)\), and use Markov's inequality on \(m_h^t\) under \(Q_h\). No comparable exponential lower-tail bound at \(\chi\) is used.

## The observed average length of complete tiles

In the two-start word let \(M\) be the complete prefix at \(D_N=2\cdot3^N\) in [the collision test](tile_selection.md). For any \(1\le h=h(N)\le N\), write \(t_h\) for the number of its \(h\)-tiles, \(p_h(u)=c_h(u)L_u/M\) for the probability of a pair at a physical site, and
\[
 v_{N,h}=\frac1h\log(M/t_h),\qquad
 C_{N,h}=\sum_u \frac{p_h(u)^2}{Q_h(u)}.
\]
The following inequalities are along **any** sequence of observations with \(h\to\infty\).

* If the relative entropy \(D(p_h\Vert Q_h)=o(h)\), then \(\limsup v_{N,h}\le\chi\).
* If \(\log C_{N,h}=o(h)\), then
\[
   \boxed{\quad \log q-\tfrac12\Phi(-1)
           \ \le\ \liminf v_{N,h}\ \le\ \limsup v_{N,h}
           \ \le\ \log q+J .\quad}                                \tag{4}
\]
* In the upper bound, \(\log q\) itself suffices if \(D(p_h\Vert P_h)=o(h)\). For example it suffices that the other collision factor \(T_{N,h}\) in the direct test has subexponential growth.

For the first assertion, an event of reference probability at most \(e^{-ch}\) has actual probability at most \((D(p_h\Vert Q_h)+\log2)/(ch)\), by the binary entropy bound. Apply (3). We have \(v_{N,h}\le h^{-1}E_{p_h}\log L_h\), by Jensen applied to \(E_{p_h}(1/L_h)=t_h/M\). The normalized log length is bounded, proving the claim. The entropy is at most \(\log C_{N,h}\), whereas Cauchy–Schwarz gives
\[
       e^{h(\log q-v_{N,h})}=E_{p_h}m_h^{-1}
         \le\sqrt{C_{N,h}E_{Q_h}m_h^{-2}}
         =\sqrt{C_{N,h} F_h(-1)} .
\]
This proves (4). For the third assertion use \(P_h\{m_h\ge e^{\epsilon h}\}\le e^{-\epsilon h}\) instead of (3). Equivalently \(h(v_{N,h}-\log q)\le E_{p_h}\log m_h=D(p_h\Vert P_h)-D(p_h\Vert Q_h)\).

The same estimates hold for any union of consecutive complete \(h\)-tiles using its own \(M,p_h\). For example if the ordinary digit mean exists and equals \(\lambda\), then \(v_{N,h}\to\log\lambda\) even along the single selected sequence. In fact
\[
            v_{N,h}=\frac1h\sum_{j=0}^{h-1}
              \log\frac{S^{j+1}(t_h)}{S^j(t_h)},\qquad
            S(x)=\sum_{i<x} W_i .
\]
All arguments tend to infinity uniformly since \(t_h\ge M/2^N\to\infty\). Consequently (4) bounds **any existing mean** from just a subexponential collision count on a subsequence. This differs from the [aligned-block fractional test](../fractional.md), which controls a different set of observations and has a central upper bound.

## Numerical consequence of an unconditional smooth bound

Suppose a [completed interval search](smooth_bound.md) has given \(Q\) with \(|\Delta(I)|\le |I|/Q+O(1)\). We use that its bound, with a finite additive error, applies also to a single tile after sufficiently many integrations, uniformly in the seed and colors. Indeed its last \(h_0\) levels decode a row produced by at least \(d\) prior integrations, so the driver passes the \(d\) trimmed tests. In the fixed-cost version apply the prior length estimate at each intermediate level as well, by starting after enough integrations for both tests.

Put \(r=1/(3Q)\). Then
\[
  0\le J\le \frac{(1+r)\log(1+r)+(1-r)\log(1-r)}2
       \le -\tfrac12\log(1-r^2),\qquad
  \Phi(-1)\le -\log(1-r^2).                                      \tag{5}
\]
For \(J\), the smooth bound gives \(|g-1|\le r\) on components, and \(\int g\,d\sigma=1\). Use the extremal chord of \(g\log g\), then compare the power series, with coefficients \(1/(2j(2j-1))\) and \(1/(2j)\) at \(r^{2j}\).

For the inverse moment begin with seed 2. The minimum length at height \(j\) eventually exceeds \(c(4/3)^j\) for an absolute \(c>0\). Indeed the minimum reaches at least four at a fixed finite height, and every later expansion has length at least \(4L/3-1\). The magnitude \(z_j=|\Delta|/(3L_j)\) is thus at most \(r+O((3/4)^j)\) at large heights. On revealing the next fair bit, the mean reciprocal multiplier for \(m_j\) is \(1/(1-z_j^2)\). Iteration gives a bound \(O((1-r^2)^{-h})\) for the seed-2 inverse moment, using \(z_j\le1/3\) at early stages. For a fair seed, each delay of one more singleton before reaching letter 2 has probability cost \(1/2\) and contributes a factor \(q\) to the reciprocal. The resulting series is bounded since \(q/2<1\). This proves (5).

Exponentiating (4), all limit points of the geometric growth in that test lie in
\[
             \left[q\sqrt{1-r^2},\ \frac{q}{\sqrt{1-r^2}}\right].   \tag{6}
\]
The conclusion is conditional on the counts. The unconditional interval result alone has a much larger error of first order in \(1/Q\).

## Uniformity over expanding chains

If the single-height subexponential test holds for **every** sufficiently large \(N\), with any \(h(N)\to\infty\) up to \(N\), then (4) holds also for \(b^{-1}\log(S^b(x)/x)\) when \(b\to\infty\), \(\log x=o(b)\), including any fixed positive integer start. Here is the endpoint argument.

Work backward from the chain endpoint \(y\). Take the least \(N\) with \(D_N\ge3y\), so \(M\ge y\) for large \(y\), and \(M<9y\). If at least \(h(N)\) steps remain, the prefix of length \(y\) is a union of complete tiles at that depth. Its pair counts are at most those measured in \([0,M)\). The collision bound therefore costs a factor at most 81, which is subexponential. Use (4) on this piece of the chain and repeat from its shorter end. For any prescribed tolerance, (4) applies uniformly once \(y\) exceeds a fixed cutoff, by the sequential assertion for arbitrary complete prefixes. Below that cutoff there can be only boundedly many steps because \(S(x)\ge x+1\). If \(b'\) steps remain and \(b'<h(N)\), then
\[
       b'<N\le\log_3 y+O(1)\le \log_3 x+b'\log_3 2+O(1),
\]
so these remaining terms are \(o(b)\). This proves the assertion by adding the log ratios.

For bounded \(C_{N,h(N)}\) the restriction on \(x\) disappears. At any fixed depth \(l\) the shorter marginal has \(C_{N,l}\le C_{N,h(N)}\) once \(h(N)\ge l\), by conditional Jensen on the trits. For a given tolerance take one sufficiently large fixed \(l\) in (4), with the factor 81, and use it for all large endpoints. There are at most \(l\) leftover steps and the bounded initial portion below the cutoff. This proves the uniform assertion over all starts.

## Finite checks and a conditional numerical bound

The [integer verification](verify_pressure.py) checks (1) at \(t=2\) for each of the 465 nontrivial splits through height 31, using the sum of unweighted squared lengths. It also checks \(t=-1\) by literal expansion at small heights. The [numerical consequences](data/pressure.csv) round (6) outwards at scale \(10^{15}\). For example \(Q=8192\) gives
\[
   0.499999998758236\le \lambda-1\le0.500000001241764
\]
**if** the digit mean \(\lambda\) exists and the log collision test of (4) holds on an unbounded sequence. No coincidence of the count and growth subsequences needs to be assumed when a limit exists. A sufficient observation at \(h=N\) is \(\log\Gamma_N=o(N)\) on that sequence, where \(\Gamma_N\) is the mean global full-address multiplicity. Indeed pairing and deletion of the incomplete tile give \(C_{N,N}\le (D_N/M)^2\Gamma_N\), by \((a+b)^2\le 2(a^2+b^2)\). The published finite values of \(\Gamma_N\) are small. Their required long-term growth remains unknown.

[The stopping-time proof](stopped_pressure.md) extends the pressure bounds to adaptive cuts and gives simultaneous upper and lower tail inequalities under the two path laws.

The [piecewise quadratic calculation](mesh.md) uses information on a stack of successive rows. At stack height 33 and scalar height 35 it gives \(J\le6.9498\cdot10^{-11}\). Under the same subexponential collision condition as in (4), an existing two-frequency then lies in \([0.499999999895753,0.500000000104247]\). The hypotheses on the classical word remain essential for this last statement.
