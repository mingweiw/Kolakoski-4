# Long parity lists and relative errors for rare words

16 December 2026 · Proposed proof for review

For the classical word \(W=221121\ldots\), the [unweighted tests](plain_clocks.md) ask whether a fixed number of bits becomes evenly distributed. Here the number of bits can grow almost as fast as the number of binary digits of the sample size. We give a transfer in every \(L^p\) norm and an exact correspondence with **relative** errors in ordinary word counts. The smallest canonical probabilities matter in this question. Total variation of the raw word distribution can be small even if some of the rare words are absent.

All results below are implications or equivalences. No positive exponent of uniformity for the prescribed word is assumed to be known.

## 1. The two ranges of heights

Use \(S(t)=\sum_{i<t}W_i\), \(q=3/2\), and the parity list \(\theta_h(i)\) of \(i,S(i),\ldots,S^{h-1}(i)\). We measure functions of a phase, or of a digit and phase, with **uniform probability** on the \(2^h\) or \(2^{h+1}\) possible labels. Fix \(1\le p\le\infty\), \(0<\alpha\le1\), \(c\ge0\). All logs without a subscript are natural.

Use the following conventions for a height \(h\ge1\) and a diverging size \(x\).

* **Driver range**, with size \(x=n\):
  \[
              \alpha\log n-c\log\log n-h\log2\longrightarrow+\infty .
  \]
* **Word range**, with size \(x=m\):
  \[
        \alpha\log m-c\log\log m-h(\log2+\alpha\log q)
                                               \longrightarrow+\infty .
  \]

A limit in a range is required along every sequence satisfying its condition. Height need not tend to infinity. Any bounded change to either log expression leaves the range unchanged. The extra margin can grow arbitrarily slowly. For example when \(\alpha=1,c=1\), the driver condition is \(n/(2^h\log n)\to\infty\), the word condition is \(m/(3^h\log m)\to\infty\). The two ranges correspond under \(m\sim n q^h\), since \(\log n\) and \(\log m\) are then comparable. These definitions allow a loss such as \(\log\log n\) at the top while keeping the full exponent.

For a chosen sample \(I\subset[0,n)\) of positions define the phase density
\[
           D_{I,h}(v)=\frac{2^h}{|I|}
                     \#\{i\in I:\theta_h(i)=v\}.
\]
Use any of the three rules in [the short-list theorem](plain_clocks.md), retaining all positions, those at ones, or those at twos. Define also the joint density
\[
           f_h(n;a,v)=\frac{2^{h+1}}{n}
                      \#\{i<n:W_i=a,\ \theta_h(i)=v\}.
\]
For \(p=1\), the norm of the density minus one is twice the variation distance. For \(p=2\), its square is the score of the short-list theorem.

**Theorem 1.** The following two conditions are equivalent.

1. For the selected rule, \(\|D_{I,h}-1\|_p\to0\) in the driver range with \(n=2^N\).
2. \(\|f_h(n)-1\|_p\to0\) in the driver range at **all** integers \(n\).

In particular any one of the sampling rules gives all three, and all fixed ordinary word frequencies are canonical.

**Theorem 2.** Take \(p=\infty\). The conditions of Theorem 1 are equivalent to the following raw-word estimate in the word range. Write \(H(v)\) for the number of trimmed derivatives to reach an empty word or a singleton. Use all smooth words, with canonical weight \(\rho[v]=3^{-h}2^{-e}\) at height \(h\) and terminal length \(e\). Let \(C_m(v)\) count the occurrences wholly inside \(W[0:m]\). Then
\[
            \boxed{\displaystyle
               \max_{H(v)=h}
                \left|\frac{C_m(v)}{m\rho[v]}-1\right|\to0 .}       \tag{1}
\]
It also suffices to fix **one** of the three terminals, empty, 1 or 2, and to test just **one** representative word of that terminal per phase. In the forward direction, the result includes the same estimates for \(K=1W\), since the two counts at the same length differ by at most one.

At \(p<\infty\) we give a version in Section 4 that makes a possible extra length condition explicit.

## 2. Transferring whole distributions

Assume condition 1. The fixed heights give ordinary half-density by [the comparison of endpoints](plain_clocks.md), so
\[
                     S^j(t)\sim q^j t
                       \quad\text{for each fixed }j.              \tag{2}
\]
The distinction between fixed \(j\) and the moving height \(h\) is essential.

For \(B\ge0\), say that the joint densities satisfy the bound \(B\) if
\[
                  \big\|(|f_h(n)-1|-B)_+\big\|_p\to0              \tag{3}
\]
throughout the driver range. We will start with a finite \(B\) at the sampled lengths and reduce it geometrically. Equivalently a density is the sum of a function with values in \([1-B,1+B]\) and an error tending to zero in norm.

At \(n=2^N\) it is enough to start with \(B=1\).

* If all sites are used, the two nonnegative entries at a given phase add to \(2D_{I,h}\). The part of either entry above 2 is bounded by \(2|D_{I,h}-1|\).
* For one digit \(a\) its entries already tend to 1 in norm, by (2) and the sampling hypothesis. For the other digit use (1)–(2) of [the short-list proof](plain_clocks.md). Its entry is at most the sum of two entries for \(a\) at permuted lists, plus \(2^{h+2}/n\). This last quantity tends to zero.

Suppose now that (3) holds at the sampled lengths. At the first expansion the new \(f\) is obtained by averaging the three entries in (4) of the short-list proof and multiplying by \(qn/S(n)=1+o(1)\). Under the all-site rule the first two terms add to \(2+o(1)\) in norm. Under either single-digit rule at least one entry is \(1+o(1)\). In every case the new bound is at most \(2B/3\). Further expansions preserve this bound. The errors remain negligible for **every fixed number** of steps. Each restriction to one seed or one sheet costs at most a factor \(2^{1/p}\), permutations preserve the norm, and each passage adds only a fixed number of restrictions. Input height \(h+j\) is used for output height \(h\) after \(j\) steps.

To pass this bound to arbitrary \(t\), fix a small \(\delta>0\). As in the [geometric grid argument](sparse_clocks.md), bracket \(t\) by nominal lengths \(2^N q^j\) on either side with log distances between \(\delta\) and \(3\delta\), using \(1\le j\le J_\delta\). By (2) the corresponding actual endpoints still bracket \(t\) for large \(t\). The changes in log size and input height are bounded at fixed tolerance. Hence all inputs remain in the driver range. At the two bracketing endpoints the bound \(2B/3\) holds by the preceding paragraph. The unnormalized entries \(t f_h(t;a,v)\) are nondecreasing. Bounding them above and below at the respective endpoints proves that the limsup of the norm in (3), with \(2B/3\) in place of \(B\), is at most \(O_B(e^{3\delta}-1)\). Send \(\delta\) to zero.

We have proved that a sampled bound \(B\) gives a bound \(2B/3\) everywhere. Iterate any fixed number of times and then let the number increase. This proves condition 2. Projection and division by the retained fraction tending to \(1\) or \(1/2\) prove the converse.

A useful consequence for an application is that a bound at a single largest tested height also controls every smaller one by conditional expectation. It is the vanishing **norm** that is required, with no specified convergence rate.

## 3. Translating counts into raw words

Define the top endpoint
\[
                t_h(m)=\max\{i:S^h(i)\le m\},\qquad t_0(m)=m .
\]
The [cut lemma](coverage.md) gives, uniformly over every word of a given code,
\[
 C_m(v)=
 \begin{cases}
 \#\{i<t_h(m):\theta_h(i)=z\}+O(1), &\text{empty terminal},\\
 \#\{i<t_h(m):\theta_h(i)=z,\ W_i=a\}+O(1), &\text{terminal }a.
 \end{cases}                                                       \tag{4}
\]
Here \(z\) is the intrinsic phase, and the constants are independent of the height, phase and choices of flanks. Indeed an occurrence identifies its terminal cut uniquely. The literal image of the cut lies in the closed interval of the occurrence, giving at most one extra terminal cut. All compatible cuts with three available letters on either side of the terminal interval among the first \(t_h(m)\) letters give occurrences inside the prefix. At most seven indices are lost. In particular after scaling by \(1/(m\rho[v])\) the error is \(O(3^h/m)=o(1)\) in the word range.

For the forward direction, the uniform bound of condition 2 controls even length-weighted sums. The sum of the lengths \(L_{a,z}\) of all oriented \(h\)-tiles is \(2\cdot3^h\). Thus
\[
     \frac{S^h(n)}{n q^h}=\sum_{a,z}\frac{L_{a,z}}{2\cdot3^h}
                                  f_h(n;a,z)\longrightarrow1        \tag{5}
\]
in the driver range. It follows that
\[
                          t_h(m)\sim m/q^h                         \tag{6}
\]
in the word range. To see this, use \(n=\lfloor(1\pm\epsilon)m/q^h\rfloor\) in (5) and then let \(\epsilon\) tend to zero. Now \(t_h(m)\) and \(h\) are in the driver range. Substituting condition 2 and (6) in (4) proves (1).

For the converse, suppose (1) only for one representative of each phase and a fixed terminal. All such representatives exist by the cut lemma. First recover (6). For the empty terminal it follows on summing (4) over the phases. For a singleton write \(t_j=t_j(m)\), \(b_j=m/q^j\). Then
\[
                   0\le t_{j-1}-S(t_j)\le1                       \tag{7}
\]
because \(t_j=\max\{i:S(i)\le t_{j-1}\}\). Summing the tested counts over all phases, using (4) and (7), yields
\[
    \begin{array}{ll}
              2t_j-t_{j-1}=b_j/2+o(b_j),&\text{terminal 1},\\
              t_{j-1}-t_j=b_j/2+o(b_j),&\text{terminal 2}.
    \end{array}                                                     \tag{8}
\]
In the first case the errors \(t_j/b_j-1\) satisfy a forward recursion with multiplier \(q/2<1\) from zero at \(j=0\). The perturbations tend uniformly to zero for \(1\le j\le h\), since every such choice stays in the range. This proves (6).

In the second case sum from \(j=h+1\) to \(h+k\) for fixed \(k\). These heights are still in the range. It follows that
\[
               t_h-t_{h+k}=b_h(1-q^{-k})+o(b_h).
\]
Since \(S(i)\ge4i/3\) in the two-start word, \(0\le t_{h+k}\le(3/4)^k t_h\). The growth inequality follows by taking \(i\bmod3\) leading twos, then groups of three letters of total at least four. Take lower and upper limits, then let \(k\to\infty\). This proves (6) here as well.

We have recovered the selected counts in (4) with uniformly small relative errors at \(t_h(m)\). To obtain them at a requested driver length \(n\), take \(m=\lfloor(1\pm\epsilon)n q^h\rfloor\). By (6) the two top endpoints bracket \(n\). The unscaled counts are nondecreasing in the prefix. Divide by \(n/2^{h+e}\) and let \(\epsilon\) decrease to zero. This proves the selected uniformity in Theorem 1, even when using just one terminal, and completes the equivalence.

## 4. Average errors over phases

For \(1\le p<\infty\), replace the maximum in (1) by
\[
       \left(2^{-h}\sum_z
            \max_{v\text{ of phase }z,\ H(v)=h}
                  \left|\frac{C_m(v)}{m\rho[v]}-1\right|^p
                              \right)^{1/p}.                       \tag{9}
\]
The maximum inside the sum includes all three terminals. This form of relative error measures phases equally. It differs from sampling at a physical site.

Then (9) tending to zero in the word range is equivalent to Theorem 1's driver condition **together with** (5). As before one can test just one representative of a fixed terminal at each phase. In fact the proof from (4) onwards works in this norm. Summing over phases costs at most the normalized \(L^p\) error. In the reverse direction the recovered (6) implies (5) by the same two-sided bracket. For the forward direction there are just three different count vectors in (4), up to a uniformly negligible endpoint term.

When \(p>1\), one sufficient additional condition for (5) is
\[
       \sup_h\ \frac1{2^{h+1}}\sum_{a,z}
                    (L_{a,z}/q^h)^{p/(p-1)}<\infty
\]
by Hölder. This is an assumption about fair choices. Without additional control it would be unsafe simply to replace the uniform norm in (5) by an average. For other ways of estimating growing windows see [the length-weighted tests](dyadic_rates.md) and [the total variation threshold](sharp_windows.md).
