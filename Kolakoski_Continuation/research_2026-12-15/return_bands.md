# Many returns in short lists of consecutive tiles

15 December 2026

This note uses the cut distance in [the return-time test](../background/15.md). It strengthens the almost sure upper bound on the first return to a simultaneous estimate for **numbers of returns**. It also gives an integrable tail for the number of exceptional height ranges. The probabilities in the theorem are at physical sites of the canonical law.

Write \(q=3/2,\ D_h=2\cdot3^h\). An oriented \(h\)-tile has a seed digit and \(h\) entering colors from top to bottom. At the origin of a canonical row let \(R_h\) be the first strictly positive lag in the list of consecutive \(h\)-tiles at which the identical oriented type occurs. Write \(N_h(B)\) for the number of copies in the \(B\) consecutive tiles beginning with the current one, including it. Thus \(N_h(B)=1\) iff \(R_h\ge B\).

Use natural logarithms. Let \(p\) be the probability of a split under the stationary component law \(\tau\), write \(m(e)=1+e[2]\) and put
\[
 J=\int\log(m(e)/q)\,d\tau(e),\qquad r=p\log2-J .
\]
Here \(r\) is the backward choice entropy. These are the quantities of [the component calculation](../background/985.md), with \(p\) used for its split probability.

## The theorem

Suppose \(\rho\) is horizontally nonergodic. Fix \(\beta>0,\ \gamma\ge0\) with
\[
 \beta-\gamma>(1-p)\log2,\qquad B_h=1+\lceil e^{\beta h}\rceil .
\]
Let \(Z\) count dyadic bands \([2^i,2^{i+1})\), \(i\ge0\), containing **any** height \(h\) for which \(N_h(B_h)\le e^{\gamma h}\). Then for constants depending on the parameters and the canonical law,
\[
 \boxed{\quad \Pr_\rho\{Z\ge t\}\le C\exp(-c t\log(t+1)),\qquad t\ge1 .\quad} \tag{1}
\]
All exponential moments of \(Z\) are finite. In particular, the band probabilities are summable. Reversal of the order of inspection gives the same bound for backward returns.

With only the no-triples bound on digit frequencies, the [sibling argument](../background/15.md) gives \(p\ge13/22\) on this branch. Since \(5/12>9/22\), a sufficient test for canonical ergodicity is
\[
 \sum_i \sup_{2^i\le h<2^{i+1}}
       \Pr_\rho\{R_h>\lceil2^{5h/12}\rceil\}=\infty . \tag{2}
\]
Even the larger event \(N_h(1+\lceil2^{5h/12}\rceil)\le2^{h/264}\) may be used, since \(5/12-1/264>9/22\). A different useful pair is \(B_h=1+2^h\) and cap \(2^{(13/22-\delta)h}\) for any \(0<\delta<13/22\). The computations in [the return experiment](returns.md) test only finite values. Canonical ergodicity itself still requires a transfer argument for the classical row.

## A length comparison at a common upper height

Fix a dyadic band starting at \(b=2^i\) and a power of two \(K>2\) with \(K\log q>2(\beta+\log2)\). Put \(s=Kb\). Let \(L\) denote the physical length of the full \(s\)-tile containing the origin, and \(M_h\) its number of constituent \(h\)-tiles. In this section we show that for any \(\eta>0\)
\[
 \log\frac{L}{M_h q^h}\ \ge (J-\eta)h,\qquad b\le h<2b, \tag{3}
\]
outside events \(A_i\) with \(\sum_i\rho(A_i)<\infty\). Moreover each \(A_i\) can be taken to depend only on trits \(\lfloor a b\rfloor+1,\ldots,s\) for some fixed small \(a>0\). The localization is what permits a tail bound on the *number* of failures.

Let \(\Phi\) differentiate a marked row, and let \(P_d\) be the fraction of twos in its containing \(d\)-tile. Set \(G_d=\log((1+P_d)/q)\). On descending through the \(h\) integrations, the marked precursor tiles expand with factors \(1+P_{s-j}(\Phi^j x)\). Therefore
\[
 \log\frac{L}{M_hq^h}=\sum_{j=1}^h G_{s-j}(\Phi^j x).
\]
Under \(\rho\) each \(\Phi^j x,\ j\ge1\), has law \(\widehat\rho=(x_0/q)\rho\). Its digit is read from trit \(j\) and its subsequent trits are independent uniform. By [the reverse martingale description](../background/985.md), \(E_{\widehat\rho}G_d\to J\) and, for \(d\le l\),
\[
 E_\rho|P_l-P_d|^2=V_d-V_l,\qquad V_d=E_\rho P_d^2 .
\]
Since the logarithm on \([1,2]\) is 1-Lipschitz and the tilt is at most \(4/3\), the corresponding squared difference of the \(G\)'s under the tilt is at most \(4(V_d-V_l)/3\).

To bound the centered sums uniformly it suffices to check a bounded number of grid points in \([b,2b]\), at spacings at most \(\delta b+1\), dropping the first \(\lfloor a b\rfloor\) terms. Indeed \(|G_d-J|\le 2\) and we may take \(2(a+\delta)<\eta/4\). The remaining expectations differ from their target sums by \(o(b)\) uniformly. At each grid point the standard deviation of the truncated sum divided by \(b\) is bounded by
\[
 C_K\left(b^{-1/2}+\sum_{d=1,2,4,\ldots<s}
                   \sqrt{d/b}\sqrt{V_d-V_{2d}}\right). \tag{4}
\]
To see this, expand each term from depth 1 by dyadic increments, ending with its own cutoff \(s-j\). For an increment at \(d\), use zero when \(s-j\le d\) and the difference from \(G_d\) to \(G_{\min(2d,s-j)}\) otherwise. Terms at separation greater than \(2d\) use disjoint trits. Bound the other covariances by Cauchy–Schwarz, use the squared difference estimate, then sum standard deviations over increments. The depth 1 contribution has bounded dependence range. This proves (4).

The weights \(\sqrt{d/b}\mathbf1_{d<Kb}\) have bounded row and column sums on dyadic \(b,d\). Weighted Cauchy–Schwarz and the telescoping differences show that the squares of (4) sum over \(i\). Take for \(A_i\) any centered grid deviation larger than \(\eta b/2\) in absolute value, together with all finitely many small bands needed for the deterministic errors above. Chebyshev gives the claimed summability and dropping the first terms gives the trit support. This proves (3).

## From a sparse list of returns to a low-frequency interval

Choose \(\eta>0\) so small that
\[
 \log2-J+\gamma-\beta+2\eta<r .
\]
At a fixed height \(h\) in the band, condition on the unmarked oriented \(s\)-tile. The offset is uniform. The marks for which the forward list of \(B_h\) tiles goes past its end have conditional probability at most \(B_h2^h/L\). Since \(E_\rho(1/L)=q^{-s}\), their unconditional probability is exponentially small in \(b\) even after summing over the band.

Now consider all starting \(h\)-tiles with a complete list of \(B_h\) inside the \(s\)-tile, such that the physical length of that list is below
\[
 U_h=B_h q^h e^{(J-2\eta)h}.
\]
Pick the leftmost such start, discard all starts in its list, and repeat. The selected lists are disjoint and cover every bad starting tile. There are at most \(M_h/B_h\) selected lists. Whenever (3) holds their total physical fraction is at most
\[
 (M_h/B_h)U_h/L\le e^{-\eta h}.
\]
The ratio in (3) is fixed by the unmarked tile. Thus the cost of short lists **on tiles satisfying (3)** is bounded unconditionally by that same number, with no independence assumption about \(A_i\). Summing over the band costs \(O(e^{-c b})\).

Otherwise use the physical interval \(I\) formed by the whole list. Every tile of the sampled type contributes exactly one copy of the marked address at its specified offset. No other type contributes. If \(N_h(B_h)\le e^{\gamma h}\), then
\[
 d_h(I,0)=\frac{D_h N_h(B_h)}{|I|}
      \le 2\exp\big((\log 2-J+\gamma-\beta+2\eta)h\big).
\]
Here \(|I|\le B_h2^h\le e^{C_1 h}\) for a fixed \(C_1\). Choose \(0<\theta<r\) strictly above the exponent on the right. For large heights apply the [localization lemma](many_bands.md) with band ratio 2 and sufficiently small lower fraction so \(\theta<(1-a')r\).

The bad band event is now contained in a union of events of two kinds. First come events of summable probabilities supported on trits between \(\lfloor a'' b\rfloor+1\) and \(\lceil S b\rceil\), for fixed \(a''>0\), \(S<\infty\). This includes \(A_i\) and the localized part of the lemma. All remaining events have total probability \(O(e^{-c b})\) per band. In the first kind split the band indices into a fixed number of residue classes with disjoint trit sets within each class. Independence gives \(\Pr\{\text{at least }u\text{ hits in a class}\}\le\mu^u/u!\), where \(\mu\) is its sum of probabilities. Having \(u\) hits of the second kind requires one at index at least \(u-1\), of total probability \(O(e^{-c'2^u})\). A union bound proves (1). For backward lists select rightmost starts first.

The subtraction of \(J\) in the exponent is material. Using only an average physical length \(q^h\) would give the weaker threshold \(\log2-r\). The length comparison above recovers the same exponent as the earlier first-return theorem while counting many returns and controlling exceptional bands.
