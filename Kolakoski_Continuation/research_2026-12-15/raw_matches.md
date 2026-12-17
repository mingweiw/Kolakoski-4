# A half-density test from the longest matches of raw substrings

15 December 2026

The test in this note uses only the digits of one prefix. No tile boundaries or ancestral positions are needed in the statistic. It is useful to retain two attributes of a match, its length and how many times it can be reduced by taking run lengths.

## One number per prefix

Take \(W=221121\ldots\), so the usual one-start word is \(1W\). Set
\[
        q=3/2,\qquad m=D_N=2\cdot3^N,\qquad l_N=\lfloor q^N\rfloor .
\]
For two distinct starting positions \(x,y\) of \(W[0:m]\), read in the same direction until the digits disagree, one copy reaches the boundary of the prefix or \(l_N\) letters have been read. Let \(w_+(x,y)\) and \(w_-(x,y)\) be the common words reading right and left respectively, including the starting digits when they agree. For any word \(w\) let \(H(w)\) count the steps until its length is at most one, using the following operation at each step. List the lengths of the runs, then drop any exposed singleton at either end of the list. Use \(H=0\) for the empty word and for one letter.

Define
\[
 \boxed{\quad
    B_N=\frac1{2m^2}\sum_{0\le x\ne y<m}\sum_{\sigma=\pm}
          \sqrt{|w_\sigma(x,y)|\,6^{\min(N,H(w_\sigma(x,y)))}} .
 \quad}                                                        \tag{1}
\]
This uses ordered pairs. A first-letter mismatch contributes zero. For example a common word \(221121\) has derivative \(221\), then \(2\), so it contributes \(\sqrt{6\cdot6^2}\) when the caps allow it.

**Theorem.** If \(B_N=O(N^2)\), then the digit 2 has ordinary density \(1/2\) in both \(W\) and \(1W\).

A local form holds for every length-\(m\) interval in any two-sided smooth row. Along any sequence of such intervals for which \(N\to\infty\) and \(B_N/N^2\) stays bounded, the maximum absolute discrepancy on their subintervals, divided by \(m\), tends to zero. In particular along any sequence witnessing a discrepancy of at least \(\eta m\), \(\eta>0\) fixed, **\(B_N/N^2\) must tend to infinity**. A bound on \(B_N\) at just a sparse sequence of prefix lengths would only give the corresponding subsequence conclusion.

The theorem does not assume ergodicity or any prescribed sampling law on the infinite word. Its quadratic hypothesis remains open. A lower bound of order \(N\) is automatic for every smooth word, as shown at the end.

## 1. Why a match detects a branching tile

A letter at height \(h\) expands through \(h\) alternating run integrations to an \(h\)-tile. A **branching** tile has top letter 2, hence two children at height \(h-1\). The other tiles have one child. At a given height and fixed top letter there are \(2^h\) possible oriented types, described by the successive entering colors. Their expansions need not all occur in \(W\).

Two elementary facts connect the internal tiling to (1).

1. If \(H(v)\le j\), the word \(v\) touches at most seven \(j\)-tiles. Indeed at each derivative the retained sites agree with the true ancestral interval except for at most three sites on each side. The assertion starts with no loss. On the left, all lost runs at the next step must be covered by the at most three missing sites and at most one trimmed site of the retained word. Only one letter of the first lost run might be visible, but the next three runs have combined length at least four by the absence of triples in the run-length row. So four lost runs are impossible. Reversal treats the right end. At the last trim there are at most \(3+1+3\) sites, and further ascent never increases the number. See also [the endpoint estimate](word_entropy.md).
2. Every branching \(h\)-tile for \(h\ge8\) contains at least 14 tiles of height \(h-8\), since the first eight integrations of the seed 2 have minimum length 14. This is a 256-case check by direct substitution in [the verifier](verify_raw.py), also recorded in [the length table](data/seed_levels.csv).

Split a branching tile at any offset, keeping that site in **both** the forward and backward arms. The counts of \((h-8)\)-tiles touched by these arms add up to at least 15 because they share one. At least one arm has \(H>h-8\). Reversal preserves \(H\), and enlarging a word cannot decrease \(H\). The last property follows by taking derivatives of a factor and its containing word. Every retained run of the factor is retained with the same length in the larger word, so the factor relation is preserved at every step before stopping.

If two branching \(h\)-tiles have the same oriented type, compare their identical offsets. For at least half the offsets both arms have length at least one quarter of the tile length \(L\). For these central offsets, at least one direction therefore produces a match of length at least \(L/4\) and height at least \(h-7\), provided the caps permit this much. We will use only \(h\le b=\lfloor N/2\rfloor\), so \(L\le2^h\le l_N\).

## 2. A bound on collisions over many heights

Use the complete \(b\)-tiles in the interval of length \(m\) and all their descendants. For a branching oriented type \(\theta\) at height \(h\le b\), let \(L_\theta\) be its length, \(c_\theta\) its number of occurrences in this list, and \(a_\theta\) the absolute value of its mean sign \(2x_i-3\). Set
\[
 \begin{aligned}
 M_\theta&=L_\theta/q^h,\\
 X_h&=\frac1{m^2}\sum_\theta L_\theta c_\theta^2\,3^h\sqrt{M_\theta},
 & K_h&=2^{-h}\sum_\theta\sqrt{M_\theta}\,a_\theta^2 .
 \end{aligned}
\]
The sum for \(K_h\) uses all \(2^h\) branching types, even those with \(c_\theta=0\). We claim
\[
 \boxed{\quad
 \sum_{h=8}^{b}X_h\le C(B_N+1/2),\qquad
 C=\frac{8\cdot 6^{7/2}}{1-1/\sqrt6} .
 \quad}                                                         \tag{2}
\]

For each ordered pair of copies of a type, including two copies that coincide, charge every matching central offset the amount
\[
                3^h\sqrt{M_\theta}=\sqrt{6^h L_\theta}.
\]
The total divided by \(m^2\) is at least half the sum on the left of (2). For a fixed pair of sites there is at most one charge at each height. If \(h_*\) is the greatest charged height, earlier tiles containing the first site are nested inside that one, so the total is at most its last charge divided by \(1-1/\sqrt6\).

Write \(W^+,W^-\) for the weights in (1) reading forward and backward at this pair, now allowing the diagonal. The arm argument bounds the last charge by \(2\cdot6^{7/2}\max(W^+,W^-)\). Use the sum of the two weights as an upper bound for their maximum. Each diagonal term in either direction costs at most \(\sqrt{q^N6^N}=3^N=m/2\), so adding the diagonal to (1) costs at most \(1/2\). These comparisons prove (2). The length distributions in the two directions agree by reversal, but their joint distributions with height can differ.

## 3. The square-root potential

A uniformly chosen branching type at height \(h\) is the ordinary expansion of the seed 2 through \(h\) fair colors. Starting at \(h=1\) its normalized lengths \(M_h\) are a martingale if the terminal color is left unrevealed. The length and absolute mean sign \(a_h\) are already known. The next normalized length is \(M_h(1\pm a_h/3)\) with equal probabilities. Thus
\[
 E\sqrt{M_h}-E\sqrt{M_{h+1}}\ge K_h/72,\qquad
                     \sum_{h\ge1}K_h\le72\sqrt{4/3}.
\]
Indeed \((\sqrt{1+z}+\sqrt{1-z})/2\le1-z^2/8\) and \(M_1=4/3\). This is [the archive's potential](../length_credit.md) with a fixed seed. Define \(R_k=\sum_{h\ge k}K_h\), which tends to zero with **no assumed rate**.

At each height the sum of the absolute discrepancies on the branching tiles, divided by \(m\), is at most \(\sqrt{K_h X_h}\). Apply Cauchy–Schwarz to \(\sum_\theta L_\theta c_\theta a_\theta/m\), using \(2^{-h}\sqrt{M_\theta}=L_\theta/(3^h\sqrt{M_\theta})\). Another use of Cauchy–Schwarz and (2) gives
\[
           \sum_{h=k}^b\sum_\theta L_\theta c_\theta a_\theta/m
               \le\sqrt{C R_k (B_N+1/2)}\qquad(k\ge8).            \tag{3}
\]

## 4. Why enough branching levels cover the interval

It is important here that (3) omits every tile with top digit 1. A chain of singletons can delay expansion by an arbitrary number of levels. We show that such delays cannot leave a significant physical fraction with too few branching ancestors.

In one complete \(b\)-tile, give weight one to its root, transmit weight unchanged at a single child and split weight equally at a double. The weights of the individual physical sites therefore sum to one, with a site of \(d\) branching ancestors receiving \(2^{-d}\). If there are \(t\) complete \(b\)-tiles, at most \(t\,2^{b/3}\) sites in them can have fewer than \(b/3\) branching ancestors in heights \(1,\ldots,b\).

The driver of those \(t\) consecutive tiles is smooth. Each integration on a word of length \(l\) yields at least \(l+\lfloor l/3\rfloor\ge(4/3)l-1\) sites. Thus \(t\le m(3/4)^b+3\). With the possible partial tiles at the two ends, the total exceptional fraction is at most
\[
       \zeta_N=\frac{2^{b+1}}m+
            2^{b/3}\left((3/4)^b+\frac3m\right)=o(1).
\]

Take \(k=\lfloor b/6\rfloor\ge8\). Every remaining site has at least \(k\) branching ancestors at heights from \(k\) through \(b\). Moving from the root down, choose the first \(k\) branching ancestors in this range, or all of them if there are fewer. Whether a tile is chosen depends only on that tile and its ancestors. Hence whenever it is chosen its full set of sites is chosen there. Allocate weight \(1/k\) at each such visit. Total weight at a site is at most one, and exactly one off the exceptional set.

For any subinterval \(I\), sum signs using these allocations. The unallocated contribution costs at most \(m\zeta_N\). At most two selected tiles are cut by the endpoints at any one height, and the sum of the maximum possible lengths of all such pieces over the heights is at most \(2^{b+2}\). For complete selected tiles use (3). In total, with \(\Delta=\#_2-\#_1\),
\[
 \boxed{\quad
       \max_I\frac{|\Delta(I)|}{m}\le
            \zeta_N+\frac{2^{b+2}}{mk}
                    +\frac{\sqrt{C R_k(B_N+1/2)}}{k}.
 \quad}                                                         \tag{4}
\]
Since \(k\) grows linearly in \(N\), the asserted quadratic condition suffices. Every long prefix has length between \(D_N/3\) and \(D_N\) for some \(N\), costing at most a factor three. Restoring the initial 1 changes the discrepancy by at most one after shifting the endpoint.

## 5. The scale of the test

There is also a universal **lower** bound \(B_N\ge c N\) for all sufficiently large \(N\), with \(c>0\) independent of the word. The reason for the factor \(6^{H/2}\) becomes particularly transparent from the [canonical mass spectrum](renyi.md).

Let \(s=\log\sqrt6/\log3=1-1/(2\gamma)\), \(\gamma=\log3/\log q\). For every integer \(l\ge1\),
\[
 \sum_{|v|=l,\ v\text{ smooth}}\frac1{\sqrt{l\,6^{H(v)}}}
               \le\frac{2^s}{\sqrt l} Z_s(l)\le C_1.               \tag{5}
\]
The first inequality is the cylinder rule. For the second, (8) of the mass spectrum gives \(Z_s(l)\le C(1+\sum_{j\ge0}q^{-j/2}\min(l,2q^j))\) because \(X_j+Y_j\le\min(l,2q^j)\). Split at \(j=\lfloor\log_q l\rfloor\).

For \(l=2^i\le q^{N/2}\), the height cap has no effect at length \(l\) once \(N\) is large. Indeed if a length-\(d\) word has derivative of length \(d'\), then \(d\ge d'+\lfloor d'/3\rfloor\) by counting retained run lengths. In particular \(d'-2\le(3/4)(d-2)\). This gives \(H(v)\le 2+\log_{4/3}l\) for \(l\ge2\), and \(\sqrt q<4/3\).

Write \(c(v)\) for the number of starts of the whole word \(v\) in the tested interval. Then by (5),
\[
       \sum_{|v|=l} c(v)^2\sqrt{l\,6^{H(v)}}
                   \ge (m-l+1)^2/C_1 .
\]
Sum over the indicated powers of two. For each ordered pair including the diagonal, the charges are over matching prefix lengths. They grow by a factor at least \(\sqrt2\) between successive lengths by monotonicity of height. The last charge is bounded by the forward weight in (1). A geometric sum and the diagonal bound therefore prove \(B_N\ge c N\).

An unusual match that survives many derivatives can cost far more than another match of the same length. The upper bound on the sum of reciprocal weights in (5) forces some collisions even for the most evenly distributed word counts.

## 6. A sharper obstruction if the canonical law has a bias

The linear lower bound can be strengthened uniformly over the tested words. Let \(M_j^\circ=L_j^\circ/q^j\) be the normalized length starting from a **fair seed** with fair colors. Put
\(u_N=\lfloor N\log q/(8\log2)\rfloor\). Then for an absolute \(c>0\),
\[
            \boxed{\quad B_N+1\ge cN/(E\sqrt{M_{u_N}^\circ}).\quad}  \tag{6}
\]
This has consequences even for experiments on specially selected intervals.

* A linear upper bound \(B_N=O(N)\) on one unbounded subsequence, with any choice of smooth interval at those lengths, implies the [positive length condition](regularity.md). In particular \(\sum_j E_\rho U_j^2<\infty\) for the mean sign \(U_j\) of a canonical marked tile, and the word entropy deficit is bounded by [the entropy comparison](word_entropy.md).
* Any polynomial upper bound on such a subsequence implies almost sure half-density under \(\rho\). Indeed if the canonical excess speed were positive, [the overlap estimate](overlap.md) would give \(E\sqrt{M_{u_N}^\circ}\le\exp(-c'\log N\log\log N)\) for some \(c'>0\) and all sufficiently large \(N\).
* When testing the actual \(W\), the **quadratic** upper bound for all large \(N\) already gives the ordinary digit conclusion by (4). This step uses the sites actually available in the word.

For the first consequence, if \(M^\circ_j\to0\) almost surely, then \(E\sqrt{M^\circ_j}\to0\) by uniform integrability of the square roots, which have bounded second moments. This contradicts (6).

For the proof of (6), use the integral comparison (10) of [the mass spectrum](renyi.md), now with \(r=q^{-1/2}\), and the first passage \(T=T(x)\) from the literal seed 2. For \(x\ge q^{N/8}\), we have \(T\ge u_N\) since each step at most doubles the length. At fixed \(x\) the stop is bounded. The normalized seed-2 length \(L_j/q^j\) is a martingale from height one. For large \(N\), optional sampling and concavity give
\[
  E q^{-T/2}\le x^{-1/2}E\sqrt{L_T/q^T}
           \le x^{-1/2}E\sqrt{L_{u_N}/q^{u_N}}
           \le 2x^{-1/2}E\sqrt{M_{u_N}^\circ}.
\]
The same bound with a constant in place of the last expectation holds for \(x\ge2\). Integrate up to \(l-1\), using the coarser bound through \(q^{N/8}\), for \(q^{N/4}\le l\le q^{N/2}\). It gives
\[
         Z_s(l)/\sqrt l\le C(q^{-N/16}+E\sqrt{M_{u_N}^\circ})
                         \le C' E\sqrt{M_{u_N}^\circ}.
\]
For the last step use \(M_j^\circ\le(4/3)^j\) and \(E M_j^\circ=1\). Apply the Cauchy–Schwarz argument of section 5 just to the powers of two in the indicated interval. There are at least a constant times \(N\) of them. This proves (6).

## 7. Trading length against height

The square root in (1) can be varied. For any fixed \(0<\alpha<1\) replace the weight by
\[
           |w|^\alpha(3/q^\alpha)^{\min(N,H(w))}.
\]
Both the quadratic sufficient condition and the linear lower bound hold, with constants depending on \(\alpha\). In (2) the charge becomes \(3^h M_\theta^\alpha\) with successive growth at least \(3/q^\alpha>1\). In (3) replace \(\sqrt{M_\theta}\) in \(K_h\) by \(M_\theta^{1-\alpha}\). Summability follows by the potential \(E M_h^{1-\alpha}\), since
\[
  1-\tfrac12\big((1+z)^{1-\alpha}+(1-z)^{1-\alpha}\big)
              \ge c_\alpha z^2\quad(|z|\le1/3)
\]
by strict concavity with second derivative bounded away from zero in magnitude on the relevant compact interval. The diagonal still costs at most \(1/2\). For (5) use \(s=1-\alpha/\gamma\) and \(q^{-(1-\alpha)j}\) in the geometric sum, giving \(Z_s(l)\le C_\alpha l^\alpha\). The geometric comparison on dyadic matches now uses ratio \(2^\alpha\). The same first-passage argument gives (6) with \(E(M_{u_N}^\circ)^{1-\alpha}\) in the denominator. Neither endpoint of the parameter interval is included.

## 8. One reading direction is sufficient

In fact the quadratic test can be run with just the forward matches. Let \(B_N^+\) be (1) with only \(w_+\) and denominator \(m^2\). Then \(B_N^+=O(N^2)\) suffices, also for every fixed \(\alpha\) in section 7. The analogous statement holds in reverse by reflecting each tested interval. This proof costs a larger absolute constant. It does not require equality between the two directional scores.

Here are the changes to the argument. In the hierarchy of complete \(b\)-tiles call a split balanced in length when each child has at least \(1/1000\) of the parent length. Call a balanced split **good** if on descending from its right child a branching vertex is reached after fewer than 32 single-child steps. At heights below 33 an unfinished search may be left undecided. Count only good splits at heights at least 33.

All but \(o(m)\) sites have at least \(b/64\) counted good ancestors. Indeed from [the length-only argument](length_matches.md) the fraction of sites with at least \(b/64\) choices of the tiny child in unbalanced splits is exponentially small. To count paths with fewer such choices and fewer than \(b/64\) good ancestors, prescribe the sole child, the heavier child of an unbalanced split and the left child of a balanced split by default. Record the depths at which the path chooses the other child. At a bad balanced split at height at least 33, choosing the right child consumes the next 32 steps without any split. There are thus at most \(b/32\) such choices, and the remaining bottom steps cost at most 32 exceptions. A path is uniquely specified by the set of exceptions. This gives at most
\[
      \sum_{j\le b/16+32}\binom bj
          \le 16^{32}\big((1+1/16)16^{1/16}\big)^b
\]
paths per complete tile. The exponential base is less than \(4/3\), which proves the assertion by section 4.

Take \(k=\lfloor b/128\rfloor\) large and select the first \(k\) good ancestors from above in heights \([k,b]\), again using all available in case of a shortfall. Charge only the first \(\lceil L/1000\rceil\) offsets of each matching pair of good tiles. Every such offset lies in the left child. Its forward arm contains the whole right child, and has length at least \(L/2\) for large \(k\). The right child contains a branching tile at height at least \(h-32\), hence touches at least 14 tiles of height \(h-40\). Its height is therefore greater than \(h-40\) by section 1. The geometric sum, potential estimate and allocation proof apply to these good tiles alone, with a fixed multiple of the forward score. This proves the one-direction claim.

## 9. Exact pair measurements

The [histograms](data/raw_pairs.csv) are for all \(1\le N\le15\). The following scores are rounded from [integer enclosures](data/raw_summary.csv) for (1). The column of counts is per direction.

| \(N\) | Sites | Length cap | Ordered pairs at the cap | \(B_N\) |
|---:|---:|---:|---:|---:|
| 7 | 4,374 | 17 | 123,134 | 4.246693 |
| 10 | 118,098 | 57 | 4,816,312 | 7.318853 |
| 12 | 1,062,882 | 129 | 46,748,618 | 9.464532 |
| 14 | 9,565,938 | 291 | 434,356,750 | 11.644531 |
| 15 | 28,697,814 | 437 | 1,314,025,044 | 12.747151 |

The [enumerator](raw_pairs.cpp) sorts suffixes by doubling the sorted prefix length up to the cap. In that order the common-prefix length of two suffixes is the minimum on the intervening edges between neighbors, all lengths capped. Assign the pair to the **rightmost** minimum edge. A monotone stack then gives each edge a count equal to twice the product of the two available spans. Its shared word determines the derivative height of all its pairs. For the reverse direction the code maps the matched interval back to the original word before differentiation. Reversing a word leaves its derivative height unchanged.

The [independent checks](verify_raw.py) compare both directions with a direct comparison of every pair through \(N=6\) and a separate count of words of every length through \(N=10\). In the latter, subtract the pairs with a common one-letter extension. Checks at every level include the exact total \(m(m-1)\), the mismatch count from the prefix discrepancy and the agreement of both length marginals. Integer square roots enclose the final sums. No bound on the scores beyond the tested prefixes follows from the table.

## 10. Projecting one direction

[The projection theorem](raw_projection.md) now gives a separate proof of the forward test and the stronger series \(\sum N\xi_N^2/(1+B_N^+)<\infty\) for the maximal relative subinterval discrepancy. It transfers forward comparisons to the **full** distribution of shorter addresses. In particular [a logarithmic word theorem](physical_windows.md) follows at the growth rate \(O(N^2/\log^2 N)\), and a linear upper bound gives control of growing word lengths. No upper bound of this kind has been proved for all prefixes.
