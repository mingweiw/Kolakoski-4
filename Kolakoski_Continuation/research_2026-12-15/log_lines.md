# Fitting a line fails even for logarithms of the absolute errors

17 December 2026 · Proposed proof for review

Let \(S(n)\) be the sum of the first \(n\) digits of \(K=122112\ldots\) or \(W=221121\ldots\), and let \(a(n)=S(n)/n\). Use the normalized harmonic average \(\langle\cdot\rangle_{m,N}\) on \(m\le n\le N\), giving weights proportional to \(1/n\). Write \(\ell(u)=\log(1+|u|)\).

**Theorem.** Uniformly as \(N/m\to\infty\),
\[
        \boxed{\qquad \inf_{r,c\in\mathbb R}
             \langle\ell(S(n)-rn-c)\rangle_{m,N}
                    \ \longrightarrow\ \infty .\qquad}            \tag{1}
\]
This also holds for a common slope with separate intercepts on consecutive intervals whenever their boundaries have vanishing total normalized harmonic weight. One may, for example, start a new interval at each power of two. The slope and the partition may change with the range. Subtracting \(n\) from \(S(n)\) shows the result for counts of twos.

There is a local form. Fix \(0<\delta<1\) and suppose \(N/m\to\infty\), \(R\to\infty\), \(R\le N^{1-\delta}\). Then
\[
       \boxed{\quad
       \left\langle\min_c \frac1R\sum_{j=0}^{R-1}
          \ell\big(S(n+j)-S(n)-a(n)j-c\big)\right\rangle_{m,N}
                   \ \longrightarrow\ \infty .\quad}              \tag{2}
\]
One can also replace \(a(n)\) by a freely fitted **common** slope. A separate free slope in every short window is outside these statements.

Exponentiating (1) gives divergence of the weighted geometric mean of one plus the absolute error. Every positive moment diverges too. For the moment assertion use \((1+x)^p\le C_p(1+x^p)\) for \(x\ge0\), then apply Jensen to its logarithm. The same comparison works for (2) with the arithmetic average over the joint sample of positions and offsets. This strengthens [the mean-square result](moving_lines.md). It supplies no growth rate, and is compatible with ordinary half-density.

## 1. A transfer from a tight sample

Use the marked bilateral rows \(x_n\) and the slopes \(r_n\) of [the mean-square proof](moving_lines.md#1-a-limit-of-marked-rows-and-residuals). A slope is either common within each sample or \(r_n=a(n)\). Suppose the sampled \((x_n,r_n)\) converge in law to \(\nu\) along a subsequence with bounded slopes. Suppose also that \(\nu\) is the marginal of a probability on \((x,r,u)\) with finite expectation of \(\ell(u)\), invariant under
\[
                   (x,r,u)\longmapsto(Tx,r,u+x_0-r).               \tag{3}
\]
We show this to be impossible.

The conditional law of \(u\) at \((Tx,r)\) is the law at \((x,r)\) translated by \(x_0-r\), almost surely. This follows by disintegration since the base map is invertible. Take the lower median \(f(x,r)\), the infimum where the cumulative probability reaches \(1/2\). It is measurable and translation equivariant. At least half the conditional mass has absolute value at least \(|f|\), so
\[
            \ell(f)\le 2 E[\ell(u)\mid x,r],\qquad
            f(Tx,r)-f(x,r)=x_0-r .                                \tag{4}
\]
Consequently the conditional row laws \(\mu_r\) are shift invariant and have a transfer with one logarithmic moment for almost every \(r\). Telescoping (4) over \(k\) sites and dividing by \(k\) gives convergence of the average of \(x_j-r\) to zero in probability as \(k\to\infty\). These averages are bounded. Thus
\[
       \int\left|\frac1k\sum_{j<k}(x_j-r)\right|\,d\nu=o(1).
\]
In particular the conditional mean digit is \(r\) almost surely. One may see this by testing against any bounded function of \(r\) before taking the limit.

The [dilation and run-start argument](moving_lines.md#2-slopes-under-dilation) now applies. Its only use of square integrability was to make the last integral tend to zero, which we have just obtained. More explicitly, for fixed \(k\) the corresponding sample average of absolute \(k\)-term means tends to that integral. Replacing \(r_{n+j}\) by \(r_n\) for \(j<k\) costs \(O(k/n)\) if the slopes move. Averaging those short means over prefixes gives \(\langle |a(n)-r_n|\rangle_{m,N}\to0\) in the common case. Averaging them over the intervals between \(n\) and \(2n\) with the telescoping weights \(1/(j+1)\) gives \(\langle |r_{S(n)}-r_n|\rangle_{m,N}\to0\) in the moving case. These two estimates and \(1/S(n)=1/(na(n))\) give
\[
 \int \mathbf1_{\{x_{-1}\ne x_0\}} G(\partial x,r)\,d\nu
                      =\int G(x,r)\,\frac{d\nu}{r}
\]
for continuous tests, where \(\partial x\) reads the successive run lengths at the start. Thus \(D\mu_r=\mu_r\) almost surely. Together with (4) this contradicts [the logarithmic transfer obstruction](log_transfer.md).

## 2. Two sampling procedures

If (1) or its partition version fails, use the prescribed residuals \(u_n=S(n)-r_n n-c(n)\) with bounded average \(\ell(u_n)\) on a sequence of ranges. They are tight by Markov's inequality. So are the residuals at the next site, since shifting harmonic sampling by one changes total variation by \(o(1)\). With positive probability both absolute residuals are bounded and the intercept does not change. Their difference \(x_{n,0}-r_n\) there shows the common slopes are bounded. Taking a weak limit of the joint laws gives (3) by the same shift and the vanishing boundary weight. The expectation of \(\ell(u)\) in the limit is finite by bounded truncation. This contradicts §1.

For (2) choose minimizing intercepts at each \(n\). Minima exist by continuity and growth at infinity. If the claim fails, restrict first to \(n\ge\max(m,\lceil N^{1-\delta/2}\rceil)\). The retained range has a positive fraction of the weight, still has ratio tending to infinity and has \(R/n=o(1)\) uniformly. Sample \(j\) uniformly in \(0,\ldots,R-1\) and mark
\[
                 (x_{n+j},r_n,S(n+j)-S(n)-r_nj-c(n)).
\]
The last coordinate is tight. In the common-slope case the slope is bounded by comparing two consecutive offsets with bounded residuals, as before. The limiting marginal of the first two coordinates equals that obtained using \(x_n,r_n\). In fact shifts through \(R\) sites change the harmonic weights by \(o(1)\) in total variation and change the moving slope by \(o(1)\). Increasing just the offset by one costs at most two endpoints of weight \(1/R\) each. Any weak limit therefore satisfies (3) and has the required logarithmic moment, again impossible.
