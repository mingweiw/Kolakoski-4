# Charging a block by the credit it actually earns

17 December 2026 · Proposed proof for review

The [harmonic bound](harmonic_caps.md) charges each observation by its cap, even if almost no credit is earned. Sorting the blocks by their realized credit gives a summability result **without a horizon in the bound**. A second version controls the best block chosen separately at a site in each geometric range of heights.

Put \(D_h=2\cdot3^h,\ \Lambda=\log3/\log(3/2)\). Take any finite interval of length \(D_N\) in a smooth hierarchy. At every height \(h=1,\ldots,N\) partition it into blocks \(B\) of length \(D_h\) beginning from its left endpoint. Give each block its own cap \(1\le R_B\le R_h^*\), where the deterministic envelope satisfies \(\log R_h^*=o(h)\). With \(n_z(B)\) the multiplicities of the \(D_h\) possible addresses in \(B\), set
\[
 w_h(x)=\min(1,R_B/n_{z_h(x)}(B)),\quad
 c_B=\frac1{D_h}\sum_z\min(R_B,n_z(B)),\quad
 t_B=c_B/R_B .
\]
Thus \(E_Bw_h=c_B\). The fraction \(t_B\) equals the proportion of distinct addresses at cap one. Write \(B_h(x)\) for the block containing a uniform site \(x\), and \(E\) for expectation over that site. All logarithms are natural.

## A bound by credit level

For each \(0<\delta\le1\) take **any** subfamily of blocks with \(t_B\ge\delta\), and let
\[
      Z=\sum_{h=1}^N \frac{w_h(x)}h\,
                    1_{\{B_h(x)\text{ selected}\}}.
\]
The subfamily may depend on all the data. It must select entire blocks.

**Theorem.** Suppose the canonical law \(\rho\) is nonergodic. Then for \(0<c<1/\log\Lambda\),
\[
       E\exp(cZ\log(1+Z))\le 1+C_c\,\delta^{-1}E Z.                 \tag{1}
\]
The constant can depend on the fixed cap envelope. In particular, taking the supremum over all the other choices including the horizon,
\[
 \limsup_{\delta\downarrow0}
  \frac{\log\log(1/\delta)}{\log(1/\delta)}\sup E Z
                  \ \le\ \log\Lambda .                            \tag{2}
\]
For each fixed positive \(\delta\) the supremum is finite. No effective cutoff in these bounds is known.

To state the summability conclusion put \(L(t)=\log(e/t)\) and \(J(t)=\log(eL(t))\) for \(0<t\le1\). For each \(\epsilon>0\),
\[
 \boxed{\quad
    \sup E\sum_{h=1}^N
        \frac{c_{B_h}}{h\,L(t_{B_h})\,J(t_{B_h})^\epsilon}<\infty .
 \quad}                                                          \tag{3}
\]
If a single cap \(R_h\) is used at a given height, one may replace \(c_{B_h},t_{B_h}\) in (3) by the means \(\bar c_h,\bar c_h/R_h\). In particular for cap one,
\[
       \sup\sum_{h=1}^N \frac{\bar c_h^{\,1+\alpha}}h<\infty
                        \qquad(\alpha>0).                         \tag{4}
\]
The logarithmic denominator in (3) is smaller than any fixed inverse power of \(t\) near zero.

The bound also applies to an arbitrary lacunary list, even if its reciprocals have finite sum. We prove this below. For the harmonic test itself, decaying means can work. Take a positive multiple of \(1/\log h\) and use \(\epsilon=1\) in (3). The test series dominates a multiple of
\[
        \sum_{h\ \mathrm{large}}\frac1{h\log h\log\log h\log\log\log h},
\]
which diverges.

## Proof of (1)–(4)

Set \(F(y)=\exp(cy\log(1+y))\). We use two estimates proved in [the harmonic argument, equations (5) and (6)](harmonic_caps.md#proof). For any such \(c\) there are nonnegative functions \(U_h\) of the \(h\)-address alone with
\[
             1+\sum_{j<h} w_j/j\le U_h(z_h),\qquad
             \sup_h E_\rho F'(U_h)<\infty.                         \tag{5}
\]
Indeed bound \(w_j\) by the local credit for the envelope \(R_j^*\) on the best subinterval. The first inequality there uses \(U_h=C+(\log\lambda)Z_h\), where \(Z_h\) counts earlier flags readable at height \(h\). If \(Z_\infty\) counts all flags, then \(\rho(Z_\infty\ge n)\le e^{-c_1 n\log n}\) at large \(n\), with \(c_1>c\log\lambda\) by the choice of parameters. Since \(\log F'(C+n\log\lambda)=(c\log\lambda+o(1))n\log n\), the expectation is bounded.

Let \(Z_h^*\) be the selected sum through height \(h\). At any selected block the conditional mean of \(F(Z_h^*)-F(Z_{h-1}^*)\) is at most
\[
  \frac1h E_B[w_h F'(U_h)]\le\frac{R_B}h E_\rho F'(U_h)
                            \le\frac{C_c}{h\delta}c_B .
\]
The first inequality is convexity and (5). The second just counts each address with total weight at most \(R_B\) and uses the uniform reference probability \(1/D_h\). At unselected blocks the increment vanishes. Summation gives (1), since averaging \(c_B\) over selected whole blocks is the same as averaging \(w_h\) with that selector.

By Jensen, \(m=EZ\) satisfies \(cm\log(1+m)\le\log(1+C_c m/\delta)\). This forces a uniform bound at fixed \(\delta\). Along \(m\to\infty\) absorb \(\log(1+C_cm)=o(m\log(1+m))\) into the left side to get the upper limiting coefficient \(1/c\) in (2). Let \(c\) increase to \(1/\log\Lambda\).

Group whole blocks by \(2^i\le L(t_B)<2^{i+1}\), \(i=0,1,\ldots\). By (2) the total expected harmonic credit in the group is \(O(2^i/(1+i))\), using \(\delta=\exp(1-2^{i+1})\). The denominator in (3) apart from \(h\) is at least a constant times \(2^i(1+i)^\epsilon\). Summation proves (3). With a common cap, at least half the mean credit comes from blocks with \(c_B\ge\bar c_h/2\), where \(L(t_B)\le L(\bar c_h/R_h)+\log2\). This proves the mean version and then (4).

## No condition on the gaps

Take any fixed \(b>1\) and a list \(h_{j+1}\ge b h_j\). Then (3) and (4) hold along the list **without** the factors \(1/h\), with constants depending also on \(b\). Indeed take \(\lambda=b\) in the proof of (5). At most one listed height lies in any half-open band. Use \(C+Z_h\) instead of \(C+(\log\lambda)Z_h\) and take \(c>0\) sufficiently small to keep the derivative integrable. The proof then goes through with unit charges at the listed heights. In particular at cap one
\[
        \sup\sum_{i\ge0}
          \max_{\substack{2^i\le h<2^{i+1}\\h\le N}}
          \frac{\bar c_h}{L(\bar c_h)J(\bar c_h)^\epsilon}<\infty ,
\]
using zero for empty bands. Choose a maximizing height in each nonempty band and separate even and odd indices, yielding two lists with \(b=2\).

Thus a uniform positive lower bound for the mean distinct proportion along **any** infinite list, up to expanding horizons, would prove canonical ergodicity. It suffices even to have unboundedly many occupied bands at that lower bound in a single observation, along a sequence of observations. All the means being added must use the same ambient interval within each observation. Positive values appearing one at a time in unrelated intervals do not establish this.

## The best block in a band

Take any \(b>1\) and set
\[
  M_i(x)=\max_{\substack{b^i\le h<b^{i+1}\\h\le N}}t_{B_h(x)},
        \qquad i\ge0 ,
\]
with zero for an empty maximum. Under the same nonergodicity hypothesis,
\[
         \sup E\sum_{i:M_i>0}
                 \frac{M_i}{L(M_i)^2 J(M_i)^\epsilon}<\infty
                         \qquad(\epsilon>0).                       \tag{6}
\]
This permits choosing the best height inside **each** band, separately at each site, with no harmonic discount for that observation.

In each band select the largest eligible height at the site with \(t_{B_h}\ge\delta\), if one exists. This selects disjoint whole blocks within the band by nesting. Put \(Z'\) equal to the sum of their site credits, at most one unit per band. Now
\[
            E Z'\ \ge\ \delta\sum_i\Pr\{M_i\ge\delta\}.              \tag{7}
\]
There is a version of (5) for this sum with a sufficiently small positive \(c\) depending on \(b\). Use the same flag proof with \(\lambda=b\). Each flagged band costs at most one. Among bands meeting heights below \(h\), only a bounded number of flags are not yet readable from \(z_h\). The sum over unflagged bands is bounded by a constant because the unflagged credit is exponentially small in height. Thus \(1+Z'_{h-1}\le C+Z_h\). The factorial tail still gives the derivative bound when \(c>0\) is sufficiently small. Repeat the proof of (1) without \(1/h\) on each increment. This gives
\[
       \sup E Z'\le C_b L(\delta)/J(\delta).
\]
Group values \(2^{-n-1}<M_i\le2^{-n}\) for \(n\ge0\). By (7) their contribution to the left of (6) is at most a constant times \(1/((1+n)(1+\log(1+n))^{1+\epsilon})\), as claimed.

For cap one a sequence of observations violating any of (3), (4) or (6) would suffice for canonical ergodicity. For ordinary frequencies one still needs transfer, for instance the [moving global test](adaptive_pairs.md#transfer-to-the-prescribed-word), or the separate [sparse block criterion](sparse_blocks.md) when many bands pass a fixed cutoff with high probability. No violation in the limit is established here.
