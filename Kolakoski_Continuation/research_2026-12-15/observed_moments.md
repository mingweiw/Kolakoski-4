# Two sums on the classical word

15 December 2026

The first test uses one count of repeated keys and one sum of squared lengths. Both concern the **same list of tiles in the prescribed prefix**. No measurement on unused keys is needed. A second version weights the repeat count by length. We give summability and rates for the digit, then a separate theorem about [growing words](observed_words.md).

## 1. What to count

Use \(W=221121\ldots\), \(S(n)=\sum_{u<n} W_u\), \(q=3/2\), \(D_N=2\cdot3^N\). Let \(t=t_N\) be the largest integer with \(m=S^N(t)\le D_N\). Keep the first \(t\) complete \(N\)-tiles. Pair the two orientations of a tile by omitting the final color. Thus its key consists of its seed digit and the next \(N-1\) entering colors, in order of integration. Denote a key's count by \(c\) and its length by \(L\). All sums below are over keys, with zero counts allowed. Define
\[
   A_N=\frac{\sum c^2}{4\cdot 2^N},\qquad
   R_N=\frac{\sum c L^2}{D_N q^N},\qquad
   G_N=\frac{\sum c^2 L}{4\cdot 3^N}.                               \tag{1}
\]
In particular the numerator of \(R_N\) can be found without identifying any repeated keys. It is the sum of the squares of the successive differences in the list \(S^N(0),\ldots,S^N(t)\). The normalizing length here is \(D_N\). The [overlap note](overlap.md) uses \(m\) for its length statistic instead. Their ratio tends to one.

Write \(\Delta(n)=\sum_{u<n}(2W_u-3)\), \(\Xi_N=\max_{n\le D_N}|\Delta(n)|/D_N\).

**Theorem 1.** Either of the following pairs of bounds would imply ordinary half-density in \(W\) and \(1W\).

* If \(A_N,R_N\) are bounded, then \(\sum_N\Xi_N^3<\infty\) and
  \(\Delta(n)=o(n/(\log n)^{1/3})\). These bounds also imply the [logarithmic word theorem](observed_words.md) including subpolynomial word lengths.
* If \(G_N,R_N\) are bounded, then \(\sum_N\Xi_N^2<\infty\) and
  \(\Delta(n)=o(n/\sqrt{\log n})\).

In either conclusion with exponent \(p=3,2\) respectively, also
\[
                 \sum_{n\ge1}\frac1n\left|\frac{\Delta(n)}n\right|^p<\infty.
\]
The normalized mean full-address multiplicity \(\Gamma_N\) of the [census](censuses.md) can replace \(G_N\) in the hypotheses, since \(G_N\le\Gamma_N\). Indeed \(c^2\le2(c_1^2+c_2^2)\) for the separate orientations. Every offset in each complete copy contributes to the address count and the omitted end can only increase it.

The [physical moment extension](physical_powers.md) gives a cubic estimate for sets of words in the first case, and a quadratic estimate with a top-count factor in the second.

There are weaker hypotheses. For some \(0<\alpha<1\), assume **either**
\[
     \liminf_N A_N R_N^{2-\alpha}<\infty
          \quad\text{or}\quad
     \liminf_N G_N R_N^{1-\alpha}<\infty .                          \tag{2}
\]
Then just \(A_N R_N=O(N)\) or \(G_N=O(N)\) suffices for ordinary half-density. Boundedness of the respective product \(A_N R_N\) or of \(G_N\) gives the corresponding digit conclusions of Theorem 1. The two tests in (2) need the indicated observations together only along one unbounded subsequence. The all-height bounds may use a different statistic. All the asymptotic hypotheses above remain unproved.

## 2. Finite inequalities and their summation

Choose a fair key, so that \(P\) assigns probability \(2^{-N}\) to each key. Write
\[
 a=c/2,\qquad X=M_N=L/q^N,\qquad
 U=|\text{digit-sign average of the tile}|,\qquad e=m/D_N .
\]
The two orientations have the same \(U\). Then
\[
 E_P aX=e,\qquad A_N=E_P a^2,\quad R_N=E_P aX^2,\quad G_N=E_P a^2X.
\]
Every prefix ending by \(D_N\) costs at most the summed absolute discrepancies of the retained tiles and one partial tile. Hence
\[
    Z_N:=(\Xi_N-2^N/D_N)_+\le T_N:=E_P aXU,\qquad
    1-2^N/D_N<e\le1 .
\]
Put \(K_{N,\alpha}=E_P X^\alpha U^2\). For \(0<\alpha\le1\) the following are unconditional:
\[
 \boxed{\qquad
 T_N^{4-\alpha}\le A_N R_N^{2-\alpha}K_{N,\alpha},\qquad
 T_N^{3-\alpha}\le G_N R_N^{1-\alpha}K_{N,\alpha}.
 \qquad}                                                          \tag{3}
\]
Indeed multiply \(a^2,(aX^2)^{2-\alpha},X^\alpha U^2\), take the \((4-\alpha)\)-th root and use \(U\le U^{2/(4-\alpha)}\) and Hölder. For the other inequality use \(a^2X,(aX^2)^{1-\alpha},X^\alpha U^2\). Omit a zero power in this argument.

For \(0<\alpha<1\) we have \(\sum_N K_{N,\alpha}<\infty\) **unconditionally**. In fact \(M_{N+1}/M_N=1\pm U/3\) with equal probabilities on extending a fair key. The second derivative of \(x^\alpha\) is at most \(-\alpha(1-\alpha)(4/3)^{\alpha-2}\) on \([2/3,4/3]\). Taylor's inequality and telescoping from \(M_0=1\) give
\[
 \sum_{N\ge1}\max\left\{\frac{Z_N^{4-\alpha}}{A_N R_N^{2-\alpha}},
                         \frac{Z_N^{3-\alpha}}{G_N R_N^{1-\alpha}}\right\}
       \le\sum_{N\ge1}K_{N,\alpha}
       \le\frac{18(4/3)^{2-\alpha}}{\alpha(1-\alpha)}.              \tag{4}
\]
In particular this controls sparse exceptional geometric scales even when the two products vary greatly with depth.

## 3. How the observations give the endpoint exponent

Repeat (3) with the function \(U\) replaced by 1. The left sides then use \(e\) and the last factor on the right is \(E_P X^\alpha\). Either alternative in (2) therefore forces \(E_P M_N^\alpha\) to be bounded below by a positive number along a subsequence. The nonnegative martingale \(M_N\) converges almost surely and its \(\alpha\)-powers are uniformly integrable, since \(E_P M_N=1\). The limit is positive with positive probability.

Theorem 2 of [the regularity proof](regularity.md) now gives
\[
    \sum_{N\ge1} K_{N,1}<\infty,\qquad N K_{N,1}\longrightarrow 0,
       \qquad \sup_N E_P M_N^{1+\epsilon}<\infty                   \tag{5}
\]
for some \(\epsilon>0\). The canonical squared average called \(A_N\) in that proof is \(K_{N,1}\) here. The rate uses its monotonicity under averaging tile means. It does not follow from summability of an arbitrary sequence alone. At \(\alpha=1\), (3) becomes
\[
             Z_N^3\le A_N R_N K_{N,1},\qquad Z_N^2\le G_N K_{N,1}.
                                                                    \tag{6}
\]
Equations (5)–(6), the geometric bound on the end and \(D_N/3\le n\le D_N\) give all the digit assertions. These intervals have bounded harmonic weight. Inserting one initial 1 changes the discrepancy at a given endpoint by at most two.

For a useful interpretation let \(Q_N\) be the canonical probability \(X\,dP\) of the paired key at a physical site. The empirical complete-prefix density relative to \(Q_N\) is \(a/e\). We have
\[
                 E_{Q_N} a^{3/2}\le\sqrt{A_N R_N}.                 \tag{7}
\]
This is Cauchy–Schwarz on \(a\) and \(a^{1/2}X\). Equations (6) are also the direct transfer of (5) with the \(3/2\)- and 2-moments of this density. In particular \(A_N,R_N\) bounded gives simultaneous control at a uniform cut and at a uniform physical site. We use both samplings in the [word argument](observed_words.md).
