# A phase spectrum test using length quantiles

15 December 2026

In the [unweighted phase graph](phase_gap.md) write \(\delta_{h,j}\) for gap number \(j\) in increasing order on the odd subspace. At each height \(h\ge1\) take uniform phases \(\phi\) on a **fixed seed 2**. Define
\[
 W_h(\phi)=L_h(2,\phi)/q^h,\quad q=3/2,\qquad
 t_h=\min\{t:E[W_h\mathbf1_{\{W_h>t\}}]\le1/4\}.
\]
Here \(E W_h=4/3\), so \(t_h\ge13/12\). Let \(w_h(v)\), \(0<v<1\), denote the increasing quantile function of \(W_h\) under the uniform phase law. The finite function
\[
      J_h(a)=\int_0^a w_h(v)\,dv,\qquad 0\le a\le1,
\]
is a sorted partial sum of lengths with linear interpolation. These tests use quantiles because the very shortest and the very longest tiles can receive little weight in an energy comparison.

[Recursive estimates](phase_transfer.md) now bound these gaps below at every rank. At the two ranks in (1) below the bound still decreases exponentially. The divergence criteria remain open.

## The result

If the canonical law \(\rho\) is nonergodic, then
\[
 \boxed{\quad
    \sum_{h\ge1}J_h\left(\frac{\delta_{h,1}}{48t_h}\right)<\infty,\qquad
    \sum_{h\ge1}\frac1h
       J_h\left(\frac{\delta_{h,\lfloor q^h\rfloor}}{48t_h}\right)<\infty .
 \quad}                                                        \tag{1}
\]
The two expressions inside the sums before weighting by \(1/h\) also tend to zero. The second conclusion works with \(q^h\) replaced by \(e^{bh}\) for \(0<b<r\), where \(r\) is the backward component entropy, omitting any initially undefined ranks. The [strict entropy bound](summable_bands.md) permits \(b=\log q\).

For \(s>0\), write \(I_h(s)=E W_h^{-s}\). Hölder on the interval \((0,a)\) gives
\[
             J_h(a)\ge a^{1+1/s}I_h(s)^{-1/s}.
\]
This gives moment versions of both tests without any further conditions. Three consequences on the nonergodic branch are useful.

* If the [positive-length condition](regularity.md) holds, then \(t_h\) is bounded by uniform integrability and \(I_h(s)\) is bounded for some \(s>0\). Thus both gaps tend to zero. Both series in (1) remain convergent with their \(J_h\)-expressions replaced by \(\delta^{1+1/s}\).
* If the normalized smooth count \(P(n)/(n+3)^\gamma\) has a bounded subsequence as \(n\to\infty\), one can take \(s>d_0=\log2/\log q\) by [the short-tile theorem](weak_tails.md). Consequently
\[
 \sum_h \delta_{h,1}^{\log_2 3}<\infty,\qquad
 \sum_h \frac{\delta_{h,\lfloor q^h\rfloor}^{\log_2 3}}{h}<\infty.
\]
Indeed \(1+1/d_0=\log_2 3\) and the gaps are at most 2. In this case one can even reduce the power by some positive amount. Hence a divergent series here, together with the stated hypothesis on the counts, would imply canonical ergodicity.
* If \(E W_h^{-2}\) stays bounded it suffices to use power \(3/2\). The [finite seed-2 calculation](data/seed_moments.csv) gives \(E W_{31}^{-2}<0.876691\) and \(t_{31}=537088/q^{31}<1.86731\). These measured values do not supply uniform bounds.

## The two weighted comparisons

Here are the needed facts from [the counting argument](phase_rank.md) and [the summability argument](spectral_series.md), with the change of norm made explicit. Assume nonergodicity. Let \(B\) take values \(0,\pm1\) according to the complementary-sibling label of the horizontal component. Then \(p=E_\rho B^2\ge13/22\). Write \(B_h=E_\rho(B\mid z_h)\), a function of the unmarked tile type, and \(v_h=E_\rho(B_h-B)^2\downarrow0\).

For rank one take \(Y_h=1\). For rank \(\lfloor e^{bh}\rfloor\) choose \(b/r<\alpha<1\), \(k=\lfloor\alpha h\rfloor\), and let \(Y_h\) be the unit tensor of normalized predictions for the first \(k\) ancestral labels, as in the counting argument. For rank one set \(k=0\). In both cases take
\[
                 C_h=B_hY_h
\]
on both seeds. It is odd under the terminal flip and has norm at most one pointwise. For the record, \(Y_h\) has coordinates in the tensor product of \(k\) copies of \(\mathbb R^3\). A factor is the vector of the three conditional probabilities given the corresponding ancestral address, divided by its Euclidean norm. The lowest color has no effect on these ancestral predictions.

For the rest of the proof, at a uniform seed-2 phase choose with equal probabilities
\[
              \psi=g_2\phi\quad\text{or}\quad\psi=g_1g_2\phi .
\]
Define
\[
    H=\frac{W_h(\phi)W_h(\psi)}{W_h(\phi)+W_h(\psi)},\qquad
    Z=\frac14\|C_h(2,\phi)-C_h(2,\psi)\|^2,\qquad K_h=E HZ .
\]
Then \(0\le Z\le1\). The [two-endpoint inequality](phase_gap.md) in \(22\) and \(212\), with a common prediction in the enclosing tile, gives for an absolute constant \(c\)
\[
        K_h\le c\left(v_h-v_{h+5}
            +\sum_{i=1}^k(V_{h-i}-V_{h+5-i})\right),             \tag{2}
\]
where \(V_j\downarrow0\) is the squared error of the conditional three-coordinate label vector at depth \(j\). Indeed the two endpoint losses have factors 6 and \(486/50\) with enclosing heights \(h+1,h+5\). The enclosing predictor uses the same \(k\) labels. The tensor difference is bounded in mean square by 16 times the sum of the prediction variance decrements, and the scalar difference costs \(v_h-v_{h+s}\). The \(h+1\) bound may be increased to \(h+5\) in this estimate. Thus \(K_h\to0\), \(\sum_h K_h<\infty\) at rank one and \(\sum_h K_h/h<\infty\) in the other case. For the last sum, a decrement at index \(a\) occurs at most five times at each \(h\) and only when \((1-\alpha)h\le a\le h+5\). The sum of \(1/h\) over that range is bounded uniformly in \(a\).

The second fact concerns any orthogonal projection \(\Pi\) in the **value space** of the tensor of rank less than \(j=\lfloor e^{bh}\rfloor\),
\[
                      E_\rho\|\Pi C_h\|^2=o(1)                   \tag{3}
\]
uniformly in the projection. For \(j=1\) this is automatic. To see it at higher rank, use the typical-label truncation in the counting argument on both seeds with their original physical weights. The discarded squared norm tends to zero. Each retained row is supported on a ternary Hamming ball of radius \(\lambda k\), of size at most \(L_1\). Each retained column has squared physical norm at most \(2L_2e^{-(r-\zeta)k}\), where \(L_2\) uses radius \(2\lambda k\). Consequently the squared operator norm of the column map from the value space into scalar \(L^2(\rho)\) is at most \(2 L_1 L_2 e^{-(r-\zeta)k}\). Choose \(\lambda,\zeta\) small enough that even after multiplication by \(j\) this tends to zero, possible by \(\alpha r>b\). Sum over an orthonormal basis for the range of \(\Pi\), and use contractivity on the discarded part. This proves (3).

## Passing to the unweighted graph

Write \(F(\phi)=C_h(2,\phi)\). Let \(G\) be the projection of its coordinate functions onto the first \(j-1\) odd eigendirections of the graph in **uniform** phase measure. The row vectors \(G(\phi)\) lie in some single subspace of the value space of dimension at most \(j-1\). Choose \(\Pi\) projecting onto that subspace. The following pointwise bound avoids any uniform bound on the entries of \(G\),
\[
            \|F-G\|^2\ge\|(I-\Pi)F\|^2,\qquad
                   \|(I-\Pi)F\|^2\le1 .
\]
Using (3) on both seeds and removing at most \(1/3\) of the physical mass for seed 1 gives
\[
 E W_h\|(I-\Pi)F\|^2\ge2(p-v_h-1/3-o(1))\ge17/33-o(1).
\]
The factor 2 comes from the fair seed at cuts. Removing the part with \(W_h>t_h\) costs at most \(1/4\). Thus for all sufficiently large \(h\) the remaining weighted mass exceeds \(1/4\), and \(E\|F-G\|^2\ge1/(4t_h)\). By the eigenvalue ordering,
\[
 \frac{\delta_{h,j}}{4t_h}
   \le\frac14\sum_{a=1,2} E\|F-F\circ g_a\|^2
   \le 6 E Z .
\]
For the last inequality the \(g_1\) difference after changing variables by \(g_2\) costs at most twice the sum of the squared \(g_2\) and \(g_1g_2\) differences. The \(g_2\) term itself is then added once more.

Finally \(H\ge\min(W_h(\phi),W_h(\psi))/2\). Both endpoints have the same marginal. With \(b_h=\delta_{h,j}/(24t_h)\) and \(F_h^*(u)=\Pr\{W_h\le u\}\), integrate the tails of \(H\),
\[
 \begin{aligned}
 K_h &=\int_0^\infty E[Z\mathbf1_{\{H>u\}}]\,du\\
     &\ge\int_0^\infty (b_h-2F_h^*(2u))_+\,du
       =J_h(b_h/2).
 \end{aligned}
\]
The last equality follows by integrating the subgraph of the increasing quantile function. Together with (2) this proves (1). The only asymptotic input in the implication is the nonergodic component structure. The summability tests have no lower bounds extrapolated from the measured phase spectra.
