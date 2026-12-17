# Two heights chosen after seeing the counts

17 December 2026 · Proposed proof for review

The [half-depth criterion](../entropy/Half_Depth.md) has a version in which **both** heights may be chosen separately at each site. The tests can also use forward words and the local interval need not be on a grid. We give a summable bound, then separate what suffices for all ordinary frequencies from what is needed only for canonical ergodicity.

Let \(q=3/2,\ D_h=2\cdot3^h\), and write \(\rho\) for the canonical horizontal law. Use any nonempty finite interval \(I\) of a smooth hierarchy. Sample \(x\) uniformly from \(I\), with law denoted by \(\mu_I\). Denote the digit and first \(h\) ancestral trits by \(z_h\). In addition to this address allow the [two forward stopping words](stopping_test.md) \(C_h,V_{h+1}\). Write \(\mathcal R_h\) for the set of these three rules. Their cell counts \(d(R)\) are \(D_h,D_h,2D_h\), respectively, with each cell of probability \(1/d(R)\) under \(\rho\). Use the actual continuation at every start, even at the right edge of \(I\). Put
\[
 \begin{split}
 g_h(x)&=\min_{R\in\mathcal R_h}
   \frac{d(R)}{|I|}\#\{y\in I:R(y)=R(x)\},\\
 m_k(x)&=\min_{R\in\mathcal R_k}\ 
   \min_{\substack{x\in J\subset I\\1\le |J|\le D_k}}
   \frac{d(R)}{|J|}\#\{y\in J:R(y)=R(x)\}.
 \end{split}                                                     \tag{1}
\]
Here \(J\) runs over intervals. One can omit any rules from either minimum, even restrict to one rule throughout. A large range of heights is harmless for \(g\). In fact \(g_h\ge D_h/|I|\).

## A restriction on every smooth row

Let
\[
 r_0=\log(4\cdot1.13675/3).
\]
Take \(\gamma>1,\ A\ge1\) with
\[
              \log A+(\log3-\gamma\log q)_+\le r_0.                 \tag{2}
\]
In particular take \(\gamma=2,\ A=1.13675\). Let \(u_k>0\) be deterministic with \(\log u_k=o(k)\).

**Theorem.** Suppose \(\rho\) is nonergodic. For any \(\lambda>1\), write \(b_i=\lambda^i\), \(i\ge0\), and let \(P_i(I,M)\) be the probability of
\[
 \exists k\in[b_i,b_{i+1}),\ \exists h\ge\gamma k:
            \quad m_k(x)\le u_k A^k,\quad g_h(x)\le M .             \tag{3}
\]
Then
\[
       \boxed{\qquad\sum_{i\ge0}\ 
          \sup_{I,\ M\ge1}\frac{P_i(I,M)}{M}<\infty .\qquad}          \tag{4}
\]
The supremum includes all smooth hierarchies. No adaptedness of the choice of \(k,h,J\) or either rule is assumed. For fixed \(M\) the probability of even one pair with \(k\ge K\) tends uniformly to zero as \(K\to\infty\).

In particular a fixed positive upper limit along **any** observations with \(k\to\infty\) and bounded \(M\) proves canonical ergodicity. More generally one can allow \(M=M_i\) to grow if the observed probabilities divided by \(M_i\) have divergent sum over the bands. This is a conditional test. The divergence has not been shown for the classical word.

## Why searching the upper heights is free

Let \(\mathcal P_h\) be nested finite partitions of the observation, \(\nu\) a reference probability and \(\mu\) any sampled law. Use the ratio \(G_h=\mu(P)/\nu(P)\) in the observed cell \(P\), with \(+\infty\) on a positive-mass cell of zero reference probability. Let \(s\) be a stopping time and \(E\subset\{s<\infty\}\) an event known at time \(s\). Then
\[
        \mu\{E,\ \exists h\ge s:G_h\le M\}\le M\nu(E).             \tag{5}
\]
Indeed retain the first passing cell after or at \(s\), on \(E\). All retained cells are disjoint. Sum the inequality on them. The proof applies also to the countable union over all finite times. It is the maximal inequality for the reciprocal likelihood, a nonnegative supermartingale under the sampled law.

For an event \(F\) readable from \(z_s\) at a **fixed** \(s\), this gives
\[
 \mu_I\{F,\ \exists h\ge s:g_h\le M\}\le 6M\rho(F).                \tag{6}
\]
For the address part use (5) directly. For the forward part replace \(F\) by the union of the \(C_s\) cells compatible with at least one \(z_s\) in \(F\). Each address has at most five such cells by [the cut comparison](stopping_test.md). Their combined canonical mass is at most \(5\rho(F)\). Both forward tests are refinements in the one sequence
\(C_s,V_{s+1},C_{s+1},V_{s+2},\ldots\).
Thus (5) gives the other term. This argument uses the count of compatible cells only at the entry height. An estimate multiplied by the number of upper heights tried would not give (4).

## The lower height and its interval

Use \(m_k^z\) for (1) with just addresses. For \(L\ge1\),
\[
                 \mu_I\{m_k^z>L m_k\}\le 24/L.                    \tag{7}
\]
Fix a value \(z\) and a compatible value \(v\) of a forward rule. At each offending site with this pair take a minimizing interval \(J\) for the latter rule. It has fewer than \(\#_J(z)/L\) occurrences of \(v\), since the rule has at least \(D_k\) cells. A minimal subfamily covering the union has overlap at most two. In fact among three intervals sharing a point, the leftmost and rightmost extents suffice to cover all three. The number of offending sites for this pair is thus at most \(2\#_I(z)/L\). Sum over the at most five and seven compatible words for the two rules, then over addresses. This proves (7) even when different rules and entirely different intervals win at successive sites.

## Proof of summability

In the nonergodic case the component entropy \(r\) satisfies \(r>r_0\) by [the integer margin](stopping_test.md#3-the-numerical-margin-in-the-half-depth-argument). First take the band ratio \(\lambda>1\) close enough to one. Choose
\[
 \begin{gathered}
 0<C<\min(\log3,\gamma\log q),\qquad
 \lambda\max(1,C/\log q)< S<\gamma,\\
 0<a<1,\qquad \log A+\log3-C<\theta<(1-a)r .
 \end{gathered}
\]
These choices are possible by the strict slack. Use (7) with \(L=e^{\xi k}\) for \(\xi>0\) sufficiently small. Except for probability at most \(\sum_{b_i\le k<b_{i+1}}24 e^{-\xi k}\), a successful local test gives a \(z_k\)-interval with normalized count at most \(e^{\xi k}u_k A^k\). Shorten it, keeping \(x\), if it exceeds \(\lfloor e^{Ck}\rfloor\). The normalized count increases by at most \(4\exp((\log3-C)k)\), since the number of copies cannot increase. At all sufficiently large heights the new count is at most \(e^{\theta k}\).

By the [localization lemma](many_bands.md#localization-lemma), such a site must have a flag \(F_i\) readable from \(z_{s_i}\), \(s_i=\lceil S b_i\rceil\), and \(\sum_i\rho(F_i)<\infty\). This is a necessary condition on actual sites. The flags and their canonical probabilities are independent of the interval being sampled. In (3) one has \(h\ge s_i\), so (6) bounds the remaining probability by \(6M\rho(F_i)\). Division by \(M\) and summation prove (4). Any other fixed geometric grouping follows by covering its bands by the small-ratio bands. Each small band is used a bounded number of times.

## Transfer to the prescribed word

In \(W=221121\ldots\) take \(I_N=[0,D_N)\) and suppose
\[
 \lim_{B\to\infty}\lim_{H\to\infty}\limsup_{N\to\infty}
   \mu_{I_N}\{\text{no }h\ge H\text{ has }g_h\le B\}=0.               \tag{8}
\]
This allows the upper height to grow arbitrarily slowly. It is important that the limit over \(N\) is innermost. The test at \(h=N\) in the original theorem suffices for (8).

**Proposition.** Under (8) every limiting prefix law is absolutely continuous with respect to \(\rho\). If any test for canonical ergodicity succeeds, all ordinary canonical word frequencies follow, including digit density \(1/2\) in \(W\) and \(K=1W\). Conversely, all ordinary canonical word frequencies imply (8), even with any fixed \(B>1\) in place of the outer limit and the address rule alone.

Fix \(\eta>0\) and choose \(B\) so that the inner two limits are less than \(\eta\). For a fixed address event \(F\) at depth \(s\), the no-pass probability starting at \(s\) is bounded by that starting at any larger height. By (6),
\[
       \limsup_{N\to\infty}\mu_{I_N}(F)\le \eta+6B\rho(F).
\]
For arbitrary \(D_N/3\le n\le D_N\) multiply by three. Fixed addresses are determined in a bounded collar away from the initial endpoint. Thus the inequality passes to every limiting prefix law, and then from finite addresses to all Borel sets as in [the transfer proof](speed.md#what-global-tightness-supplies). In detail the limit is stationary, the finite address fields increase and generate the row modulo the two laws, and the inequality for fixed \(\eta,B\) is preserved by monotone limits. Send \(\eta\) to zero on null sets. A stationary law absolutely continuous with respect to an ergodic law equals that law. Conversely fixed-depth empirical address probabilities converge to the uniform values under the stated frequency hypothesis. For each fixed \(H\), all \(D_H\) ratios then converge to one, so height \(H\) suffices.

To combine the two tests one can use (8) and a positive limiting upper probability of (3) with \(k\to\infty\) and \(M\) fixed. A particularly simple single condition asks, for each tolerance, for both inequalities on the same sites except for that tolerance, with \(k\) tending to infinity and the cap \(M\) depending only on the tolerance. This implies both earlier hypotheses. The order of quantifiers matters. Separate successes at incompatible heights need not constitute a pair.
