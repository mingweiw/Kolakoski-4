# Exact information at one end of an ordinary word

17 December 2026 · Proposed proof for review

Assume the [stationary ancestor test](ancestor_law.md) succeeds for the \(D\)-invariant probability \(\tau\) on horizontal ergodic laws. Keep the notation \(\mu=\int e\,d\tau\) and [the three rates](ancestor_entropy.md) \(\chi,F,C\). Write \(V_N(x)=x[0:N]\). Both information calculations below concern a word **starting at one fixed random site**, with no access to the digits on its left.

**Theorem.** For \(\tau\)-almost every \(e\) and \(e\)-almost every row,
\[
 \boxed{\begin{aligned}
  \lim_N\frac{-\log e[V_N(x)]}{\log N}
                      &=1+\frac{F(e)\log 2}{\chi(e)},\\
  \lim_N\frac{-\log\mu[V_N(x)]}{\log N}
                      &=1+\frac{F(e)\log 2+C(e)}{\chi(e)} .
 \end{aligned}}                                                    \tag{1}
\]
Also \(H(V_N)/\log N\to1/\chi(e)\) where \(H\) counts trimmed derivatives to reach at most one letter. Thus \(e\) is exact dimensional in the [inverse prefix length metric](raw_metric.md) with the first dimension in (1). The mixture is exact dimensional whenever the second expression is constant almost surely. The Shannon entropy of the \(N\)-word divided by \(\log N\) tends to the corresponding average. In particular the mutual information of the component and the \(N\)-word divided by \(\log N\) tends to \(\int C/\chi\,d\tau\).

The formula extends the [original entropy calculation](../background/985.md) and gives a one-sided almost sure version. The [balanced hierarchy argument](periodic_cylinders.md) controls all cylinders under stronger metric hypotheses. Here exceptionally heavy or light cylinders may occur.

## 1. Growth along the chain containing the mark

We first work under the invariant law \(m=h\mu\) for the ancestor map \(P\). Write \(e_j=D^j e(x)\), \(x^{(j)}=P^j x\). For \(\epsilon>0\), let \(B_L\) consist of those marked rows with some interval of length at least \(L\) containing the mark whose mean digit differs from the horizontal component mean by more than \(\epsilon\). Then \(\mu(B_L)\downarrow0\) by the forward and backward ergodic theorems, by splitting the interval at the mark. Short sides cost at most their length divided by the total. This gives \(m(B_L)\downarrow0\) as well. By Birkhoff along \(P\),
\[
        \lim_{L\to\infty}\lim_{n\to\infty}
             \frac1n\sum_{j=1}^n \mathbf1_{B_L}(x^{(j)})=0
                  \quad(m\text{-almost surely}).                  \tag{2}
\]
The limits for fixed \(L\) decrease and their integrals tend to zero. Also \(n^{-1}\sum_{j=1}^n\log\lambda(e_j)\to\chi(e)\).

Expand seven successive letters beginning at the mark of \(x^{(n)}\), using the actual integrations down to \(x\). At every stage the interval contains the then mark. Its length \(l\) grows by at least \(\lfloor l/3\rfloor\) by absence of triples. Thus after a bounded number of steps depending on \(L\), every further factor of growth is within \(\epsilon\) of \(\lambda(e_j)\) except at the indices in (2). All factors are between one and two. Add logarithms and then let \(L\) increase and \(\epsilon\) decrease through a sequence. This proves that the final length is
\[
                            \exp(n\chi(e)+o(n)).                     \tag{3}
\]

Let \(R_n\) be the length from the original mark to the right end of its \(n\)-tile, including the mark. We claim
\[
                            \log R_n=n\chi(e)+o(n).                 \tag{4}
\]
In coming down from a singleton at level \(n\), keep only the sites at or to the right of the then mark. The size never decreases and gains at least one whenever the mark is the first child of a double. This trit has positive frequency almost surely. Otherwise on the invariant set of zero frequency it has zero probability under \(m\), so it never occurs there almost surely. Then \(R_n=1\) for every \(n\), which is impossible on a set of positive \(m\)-measure by the boundary estimate (5) of the [ancestor argument](ancestor_law.md#1-the-operator-and-the-horizontal-average). Positive frequency also means that the last six such trits among the first \(n\), read from the mark upward, are within \(o(n)\) of the top. Indeed every final segment of a fixed positive fraction of the list contains a number tending to infinity.

Consequently after \(o(n)\) downward steps the retained interval has length \(l\ge7\). Each further integration loses at most one site at the marked end, so the gain is at least \(\lfloor l/3\rfloor-1\ge l/8\). The growth factor differs from the interval mean by at most \(1/l\). The sum of these errors in logarithms is bounded by a geometric series. Apply (2) as for (3) to get (4). The \(o(n)\) initial steps each cost at most \(\log 2\). Both (3) and (4) also hold \(\mu\)-almost surely. In fact (2), the positive trit frequency and the mean growth average transfer by eventual entrance into \(\{h>0\}\), as in the [transfer argument](ancestor_law.md#3-invariant-events-and-the-domain-of-the-formulas).

If \(N\le R_n\), the prefix is inside one \(n\)-tile, giving \(H(V_N)\le n\). Conversely, if \(H(V_N)\le n\), at most seven \(n\)-tiles touch it by the [endpoint lemma](word_entropy.md#the-window-estimate). Hence \(N\) is at most (3). Using these implications with \(n\) near \((1\pm\epsilon)\log N/\chi(e)\) proves the height assertion.

## 2. From trits to one-sided cylinders

Let \(\xi=e\) or \(\mu\) and write \(U_n\) for the depth-\(n\) address. When \(R_n\ge N\), \(U_n\) determines the word \(w=V_N\). The number of different addresses with this property for the **same** \(w\) is at most
\[
                                2\cdot3^{n-H(w)} .                 \tag{5}
\]
Indeed their cylinders are disjoint and under the canonical law each has mass \(1/(2\cdot3^n)\). They all lie inside the cylinder of \(w\), whose canonical mass is at most \(3^{-H(w)}\) by the [trimmed word formula](returns.md#two-probability-spaces). This counting argument uses no relation of absolute continuity between \(\xi\) and the canonical law.

For fixed \(N,n\), except on an event of \(\xi\)-probability at most \(\exp(-\epsilon n)\), when \(R_n\ge N\) we have
\[
     \xi(U_n(x))\le\xi[w]\le
       \exp(\epsilon n)\,2\cdot3^{n-H(w)}\,\xi(U_n(x)).              \tag{6}
\]
To see this sum the masses of the violating addresses separately for each word and use (5). At \(N=2^k\), sum the exceptional probabilities over all \(k\le n\le 10k\) and over \(k\ge1\). The result is finite. Use Borel–Cantelli, with the component estimate also integrated over \(\tau\). For each sufficiently small fixed \(\delta>0\) we may now take \(n=\lceil(1+\delta)\log N/\chi(e)\rceil\) inside this range, since \(4/3\le\lambda(e)\le5/3\). Then (4) gives containment and \(n-H(w)=\delta\log N/\chi(e)+o(\log N)\). Use the [address limits](ancestor_entropy.md#4-transferring-the-pointwise-assertion) in (6), then let \(\epsilon,\delta\) decrease. Monotonicity of information fills the gaps between the powers of two.

The number of smooth words of length \(N\) is at most \(cN^a\) for absolute constants by [the complexity bound](complexity.md). The probability of normalized information greater than \(u>a\) is therefore at most \(cN^{a-u}\), uniformly for the component or mixture. This proves uniform integrability for \(N\ge2\) and justifies taking expectations in (1).

## 3. Consequences at a noncentral mean

If almost all means lie strictly on one side of \(3/2\), a fair lift is impossible because it would be invariant under complement. Of the two possible graph lifts of a parent, at most one has mean on the required side. Thus \(F=C=0\). In particular the component system has zero entropy and both dimensions in (1) are **exactly one**. The same holds for the limits of all Rényi block entropies of orders \(1\le p\le\infty\), divided by \(\log N\). Indeed every stationary law here has maximum \(N\)-word probability at most \(14/N\) by [bounded powers](greedy_counts.md#1-qualitative-covering). Use monotonicity between the maximum-probability bound and Shannon entropy.

For a common noncentral mean \(r\) the parent row determines the orientation almost surely in the entire ensemble. The two alternating integrations are complementary and only one can have the required limiting average. The actual integration has that average because the law at a run start is a conditioning of the horizontal mixture. This rule applies successively, so the marked row of infinite keys is determined by the unmarked row. Hence the density \(M_n\) in the [ancestor test](ancestor_law.md) is exactly the length \(L_n/r^n\) of the tile at that top site in this integration. For ergodic \(\tau\) it suffices that, along an infinite subsequence, a fixed positive fraction of top sites have \(L_n\ge c r^n\) for some \(c>0\). This is weaker than requiring summability of mean errors as in [the countable-library result](greedy_keys.md). The dimension conclusion alone supplies no atoms or summability.

If the means are noncentral almost surely but may occur on **both** sides, \(F=0\) still holds. Each component has dimension one. The mixture has the additional term \(C(e)/\chi(e)\), which measures the ambiguity of the component at the next integration. No existence of such a noncentral stationary example is asserted here.
