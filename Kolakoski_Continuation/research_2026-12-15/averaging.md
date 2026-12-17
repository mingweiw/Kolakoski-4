# A two-level test on the prescribed word

15 December 2026

The calculation here uses numbers of visits to *pairs* of complementary tile types. It discards the information about which orientation was used in each visit. It keeps all multiplicities, without capping them. It requires no hypothesis about the canonical measure.

At a height \(h\ge1\) a type \(\theta\) consists of the seed and \(h\) starting colors, in order from top to bottom. Its length is \(L_\theta\). The partner \(\bar\theta\) flips only the bottom color, so its word is the digit complement and its length is unchanged. Write \(u=[\theta]\) for a pair. Use the member with bottom color 1 as representative. A real function \(f\) on types is odd if \(f(\bar\theta)=-f(\theta)\).

## The finite experiment

Write \(W=221121\ldots\), \(D_N=2\cdot3^N\), \(S(i)=\sum_{j<i}W_j\). From the first \(D_N\) sites omit the terminal incomplete \(N\)-tile if present. Call the resulting prefix \(J_N\), of length \(M\). It is simultaneously tiled at every height from 1 through \(N\). The loss of length is at most \(2^N\). For each \(h\) let \(c_h(u)\) count the full tiles in \(J_N\) belonging to pair \(u\), adding both orientations. Give \(u\) probability
\[
 \pi_h(u)=L_u c_h(u)/M.
\]
The norm of an odd function uses its squared value on each representative with these weights. Zero-weight pairs are discarded.

For \(H=h+s\le N\), decompose an \(H\)-tile \(\eta\) into its successive \(h\)-tiles \(\theta_1,\ldots,\theta_t\), with their actual orientations. Define the linear map
\[
 (R_{h,H}f)(\eta)=\sum_{i=1}^t \frac{L_{\theta_i}}{L_\eta} f(\theta_i).
 \tag{1}
\]
This maps odd functions to odd functions, and \(R_{h,K}=R_{H,K}R_{h,H}\). It is a contraction in the indicated norms, by Jensen and the count of all constituent tiles. In particular no unsupported child is used by a supported parent. Put
\[
 \gamma_{h,H}=1-\|R_{h,H}\|^2,\qquad 0\le\gamma_{h,H}\le1 .
\]
The norm is the operator norm. The cases \(H=h+2\) involve at most four terms in every row.

**Theorem for \(W\).** If
\[
 \boxed{\qquad \sum_{h=1}^{N-2}\gamma_{h,h+2}(J_N)
                   \ \longrightarrow\ \infty,\qquad} \tag{2}
\]
then the classical word has every canonical word frequency, including ordinary half-density. In (2) one may instead use any family of intervals \([h,H]\) with disjoint interiors and sum the corresponding \(\gamma_{h,H}\). The intervals may be chosen anew for each prefix. Divergence at an unspecified rate suffices. The condition is open.

Here is a quantitative digit bound. Take any such disjoint family with sum \(G\). At every \(n\in[D_N/3,D_N]\),
\[
 \left|\frac1n\sum_{j<n}(2W_j-3)\right|
 \ \le\ 3e^{-G/2}+3\,2^N/D_N. \tag{3}
\]
For (2) keep the parity of \(h\) giving the larger sum. This costs at most a factor two in \(G\).

To prove (3), start with the digit-sign mean on each 1-tile. Its norm is at most one and it is odd. By (1) its successor at every height is exactly the digit-sign mean of that tile. Each selected transition reduces the squared norm by a factor at most \(1-\gamma_{h,H}\). The other transitions are contractions. Thus the squared norm at level \(N\) is at most \(e^{-G}\). By Cauchy–Schwarz, *any* selection of full \(N\)-tiles in \(J_N\) contributes signed sum of absolute value at most \(M e^{-G/2}\). A prefix has at most one further partial tile. This proves (3).

For the word-frequency assertion start instead with any fixed bounded odd function on \(k\)-types, viewed as constant on all offsets of the tile. Discard the selected intervals starting below \(k\), losing at most \(k-1\) from \(G\). The same proof makes its mean on every such prefix tend to zero. For any raw word \(v\), take on each \(k\)-tile the number of internal copies of \(v\) minus the number of internal copies of its complement, divided by the tile length. This is a bounded odd function. Missed crossings have upper density \(O(|v|(3/4)^k)\) as the prefix length tends to infinity. Indeed an interval of \(m\) letters expands to length at least \(4m/3-1\), by the absence of triples, and this lower bound iterates to \((4/3)^k(m-3)+3\). Sending \(k\) to infinity makes every prefix limit complement symmetric.

All parent rows in this problem are again \(W\). Along any convergent subsequence of prefix laws we may take simultaneous limits of the parent prefixes at all fixed levels. They all have complement symmetry by the same argument. At a run start complementing the row leaves the entire parent unchanged and reverses the entering color. Thus the color is conditionally fair given the parent and the run intensity is \(2/3\). At every level a cylinder of length at least two, if allowed, has probability one third of the probability of its trimmed derivative on the next row. This follows by anchoring at a run change, or the start of a fully observed double. A singleton is fair. Repeated trimming ends at a singleton or the empty word, which determines the canonical values uniquely. This is the argument of [the earlier pairing note](../background/883.md). It proves the claimed convergence for \(W\), hence also for \(1W\).

## A version that ignores small disconnected sets

There is a finite combinatorial alternative to the first singular value. Choose an \(H\)-tile proportionally to physical length among those present, and then choose two independent uniform sites inside it. Let \(X,X'\) be their oriented \(h\)-types. Simultaneously complementing both has no effect on the following costs. For odd \(f\),
\[
 \mathcal E_{h,H}(f)=\|f\|_h^2-\|R_{h,H}f\|_H^2
   =\tfrac12 E(f(X)-f(X'))^2 . \tag{4}
\]
For \(0<\eta<1\), let \(b_{h,H}(\eta)\) be the minimum of this cost over odd labelings by \(0,1,-1\) with nonzero mass at least \(\eta\).

In (2), or for the disjoint family, it is sufficient that the sum of \(b_{h,H}(\eta)^2\) diverge for **each fixed** \(\eta>0\) sufficiently small. Indeed if \(|f|\le1\) and \(\|f\|_h^2\ge2\eta\), every threshold \(0<t\le\sqrt\eta\) gives an odd labeling
\(g_t=\operatorname{sgn}(f)\mathbf1_{|f|\ge t}\)
of nonzero mass at least \(\eta\). For two real numbers \(a,b\in[-1,1]\), integrating \((g_t(a)-g_t(b))^2/2\) from 0 to 1 costs at most \(|a-b|\), by considering equal and opposite signs. Hence
\[
 \sqrt\eta\, b_{h,H}(\eta)
 \le E|f(X)-f(X')|\le\sqrt{2\mathcal E_{h,H}(f)} .
\]
If a propagated bounded odd function retained squared norm \(2\eta\) at the end, the sum of the selected losses would be at least \(\eta/2\) times the indicated sum, yet is at most one. This proves the alternative by letting \(\eta\) decrease. Small components may carry perfectly consistent signs under this criterion.

## Obtaining the counts

Store the seed minus one in bit zero, followed by the phase bits from top down. A pair key omits the last bit. If the key of an \((h+1)\)-pair is \(2k+b\), the first \(h\)-child belongs to pair \(k\). For \(b=1\) the second child has the same seed as the first and its upper \(h-1\) colors are obtained by applying the phase permutation for that seed. Call the resulting key \(P_h k\). It is a permutation. Consequently
\[
 c_h(k)=c_{h+1}(2k)+c_{h+1}(2k+1)
                 +c_{h+1}(2P_h^{-1}k+1). \tag{5}
\]
Thus the total number of complete \(N\)-tiles in each pair alone determines the experiment at **all** lower heights. The rule uses the orientation of the second child in (1), even though the counts in (5) discard it. [paired.cpp](paired.cpp) adds the two terminal orientations of the complete-copy table from [global.cpp](global.cpp), then applies (5).

In the canonical version, \(\pi_h(u)=L_u/3^h\). Taking the top counts equal to one gives \(c_h=3^{H-h}\) on all pairs by (5). For \(s\ge2\) the canonical gap is strictly positive at every fixed height. Equality in Jensen would require identical values on all siblings of a common parent. The eight two-step top words include each of \(11,12,21,22\) as adjacent letters. For any pair \(ab\) the first lower phases \(\phi\) range over the full graph by bijectivity, giving \(f(a,\phi)=f(b,g_a\phi)\). This forces seed independence and invariance under both phase permutations. They act transitively, as shown in [the phase graph argument](phase_gap.md), so oddness forces zero. This qualitative proof has no uniform bound as \(h\) varies.

The empirical two-step test is different from testing for an immediate complementary pair in each group of four tiles. Equation (4) permits comparisons between different types, since the same function has to work in every occurrence of the group.

## Comparing empirical and canonical losses

Write \(\gamma^\rho\) for the canonical loss. From (4) and the norm of \(f\),
\[
 \gamma_{h,H}(J_N)
 \ \ge\ \frac{3^{H-h}\min c_H}{\max c_h}\,\gamma^\rho_{h,H}.
 \tag{6}
\]
If the minimum is zero the lower estimate is simply zero. Otherwise both supports are full. In the energy the ratio of empirical to canonical weights is at least \(3^H\min c_H/M\). In the input norm it is at most \(3^h\max c_h/M\). This proves (6). Neither uniformity of the two orientations separately nor any sign of the digit discrepancy is used in this comparison.

See [the spectral series](spectral_series.md) for a canonical ergodicity criterion using the same operators, and [the finite checks](weighted_checks.md) for the integer and numerical evidence.
