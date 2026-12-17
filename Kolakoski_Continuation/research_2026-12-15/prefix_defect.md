# Exactly what the global test measures

17 December 2026 · Proposed proof for review

Global address counts serve two purposes. They test for excessive concentration at the height of the observation, and they let one transport results from the canonical law to the classical word. If the height can grow arbitrarily slowly, the second purpose has an exact answer in terms of limiting prefix laws. The same quantity is obtained even if every site searches all larger heights for a favorable count.

Let \(D_N=2\cdot3^N,\ W=221121\ldots\). Choose any unbounded set \(\mathcal T\) of positive prefix lengths, for instance the \(D_N\), or all lengths. For \(n\in\mathcal T\) sample a site uniformly among the first \(n\), writing \(P_n\) for its law. Write \(\mathcal L\) for the set of all weak limits of the empirical row laws as \(n\to\infty\) in \(\mathcal T\). All these laws are stationary on the smooth shift. Use arbitrary padding at the left and the actual infinite continuation on the right. At each fixed depth, the initial exception in reading addresses has vanishing mass. The [address fields](speed.md#what-global-tightness-supplies) are increasing and generate the row up to null sets for each stationary law used here.

With \(\rho\) the canonical law, put
\[
 \begin{split}
 \Delta_M(\mathcal L)&=\sup_{\nu\in\mathcal L}\ \sup_E
                          \{\nu(E)-M\rho(E)\},\\
 \Delta(\mathcal L)&=\lim_{M\to\infty}\Delta_M(\mathcal L)
    =\lim_{\epsilon\downarrow0}\ \sup_{\nu\in\mathcal L,\ \rho(E)\le\epsilon}\nu(E).
 \end{split}                                                       \tag{1}
\]
Use Borel sets \(E\). Call \(\Delta\) the defect. To see the equality, a positive difference in the first line requires \(\rho(E)<1/M\). Conversely use the first line at fixed \(M\) to bound the small-set supremum by \(\Delta_M+M\epsilon\). Thus \(\Delta=0\) means uniform absolute continuity of this whole family. Equivalently all its members have densities with respect to \(\rho\) and these densities are uniformly integrable. Absolute continuity of each member alone is a weaker assertion in general.

## Exact loss at a fixed cap

Let \(p_{n,h}(z)\) be the fraction of sites with marked address \(z_h=z\), including the digit. Define
\[
   G_h(x)=D_h p_{n,h}(z_h(x)),\qquad
   L_{n,h}(M)=\sum_z(p_{n,h}(z)-M/D_h)_+ .
\]
Thus \(1-L\) is the full-prefix credit if each address can be credited at most \(M\) times its uniform mass. Allow fractional credits. At cap one the loss is total variation from uniformity.

**Theorem 1.** For every \(M\ge0\),
\[
 \boxed{\quad \Delta_M
     =\lim_{h\to\infty}\limsup_{n\in\mathcal T} L_{n,h}(M)
     =\min_{h(n)\to\infty}\limsup_{n\in\mathcal T} L_{n,h(n)}(M).\quad}  \tag{2}
\]
A single deterministic choice of \(h(n)\), as slow as desired, attains the minimum simultaneously for every cap. Limits and upper limits in \(n\) throughout this note go to infinity.

Indeed \(L_{n,h}\) is the maximum of \(P_n(E)-M\rho(E)\) over unions of address cells at depth \(h\). It increases with \(h\). For \(h\) fixed, compactness and continuity of this finite maximum identify its upper limit with the maximum over \(\mathcal L\) for that field. Taking the supremum over \(h\) commutes with taking the supremum over laws. The finite fields approximate every Borel event in measure for the sum of any one law and \(\rho\). This proves the first equality and the lower bound for every moving depth.

For the reverse inequality list the nonnegative rationals. At each integer \(i\ge1\), choose a length threshold past which depth \(i\) has loss at most \(\Delta_M+1/i\) at the first \(i\) caps. Make these thresholds strictly increasing, delaying further if necessary to stay below any prescribed diverging ceiling on depth. Use \(h(n)=i\) between successive thresholds. The losses and the quantities \(\Delta_M\) are 1-Lipschitz in \(M\). This proves the simultaneous assertion.

## Searching for a passing height

Let \(g_h\) denote the smallest of the normalized ratios from the [two-height test](adaptive_pairs.md), using the marked address and optionally either or both forward stopping words. Set
\[
 T(B)=\lim_{H\to\infty}\limsup_{n\in\mathcal T}
       P_n\{\text{no }h\ge H\text{ has }g_h\le B\}.
\]
This limit in \(H\) exists by monotonicity. The search is finite at fixed \(n,B\) since \(g_h\ge D_h/n\).

**Theorem 2.** For \(0\le M<B\),
\[
    \Delta_{cB}\ \le\ T(B)\ \le\ \frac{B}{B-M}\Delta_M,\qquad
     \boxed{\quad\lim_{B\to\infty}T(B)=\Delta.\quad}                 \tag{3}
\]
Use \(c=1\) for addresses alone and \(c=6\) if forward words are allowed.

For the lower bound, take any event \(E\) readable from the marked address at level \(s\le H\). By the [first passing cell inequality](adaptive_pairs.md#why-searching-the-upper-heights-is-free),
\[
 P_n(E)\le P_n\{\text{no pass from }H\}+cB\rho(E).
\]
Take limits at fixed \(s\), then increase \(s\). For the upper bound, failure requires \(G_H>B\). On all such cells the excess over \(M/D_H\) is at least the fraction \(1-M/B\) of their observed mass. Apply (2). First send \(B\) to infinity, then \(M\) to infinity. This proves (3).

There is also a simultaneous result for the address rule. The event of any \(G_s>B\) for \(s\le H\) belongs to the depth-\(H\) field and has canonical mass at most \(1/B\), by retaining only the first offending cells. Consequently
\[
     P_n\{\max_{0\le s\le H} G_s>B\}
                 \le L_{n,H}(M)+M/B .                            \tag{4}
\]
For the slow diagonal in (2), the limit as \(B\to\infty\) of the upper limits of the left side is exactly \(\Delta\). The lower bound follows from \(L_{n,H}(B)\le P_n\{G_H>B\}\) and (2). In particular condition (8) of the two-height test is equivalent to tightness of the entire maximum up to **some** deterministic diverging depth, for \(\mathcal T=\{D_N\}\).

## If the canonical law is ergodic

Write \(\nu_{\rm s}\) for the singular part of \(\nu\) relative to \(\rho\). For stationary \(\nu\), the absolutely continuous part has shift-invariant density. If \(\rho\) is ergodic this density is constant. Hence for every \(M\ge1\)
\[
   \Delta_M=\Delta=\sup_{\nu\in\mathcal L}\|\nu_{\rm s}\|
           =\sup_{\nu\in\mathcal L}\|\nu-\rho\|_{\rm TV}.            \tag{5}
\]
Here total variation is the supremum of the difference on events. In this case a **single cap of one** already measures the defect by (2). Also, for any **one** fixed \(B>1\), \(T(B)=0\) if and only if every limit in the sampled family is canonical. This follows from (3) with \(M=1\). Ergodicity in these statements is an assumption. The [paired test](adaptive_pairs.md) gives sufficient observations for it.

The next [prefix comparison](prefix_scales.md) bounds the defect at arbitrary lengths by that on the geometric sequence \(D_N\), with a loss below one percent in the odds. It also gives a bounded distortion consequence of a positive fraction of passing sites. The results here allow very slow depths. They give no rate for the diagonal and imply no asymptotic estimate at \(h=N\) merely from fixed-depth convergence.
