# How many bits are needed for the errors of a fitted line?

17 December 2026 · Proposed proof for review

Let \(S(n)\) be the sum of the first \(n\) digits of \(W=221121\ldots\) or \(K=122112\ldots\). On the integers from \(m\) through \(N\) take \(n\) with probabilities proportional to \(1/n\). Denote averaging by \(\langle\cdot\rangle\) and the resulting probability by \(\nu\). Logarithms are natural. Divide entropy by \(\log 2\) for bits.

Partition the range into consecutive intervals \(J\). On each, choose a line \(rn+c\) and form the histogram
\[
   P_J(k)=\Pr\{\lfloor S(n)-rn-c\rfloor=k\mid n\in J\},\qquad
          H(P_J)=\sum_{k:P_J(k)>0}P_J(k)\log(1/P_J(k)).
\]
The intercept can always vary by interval. Subtracting \(n\) from \(S(n)\) gives exactly the same problem for the count of twos. The fractional part of the intercept permits any placement of the unit bins.

**Theorem 1.** Along any sequence with \(N/m\to\infty\),
\[
                     \boxed{\quad\sum_J\nu(J)H(P_J)\to\infty.\quad}       \tag{1}
\]
Either of the following rules is sufficient.

1. Use any common slope, possibly fitted anew on each range. The total probability of the initial points of the intervals must tend to zero. For example, use a separate intercept and histogram on each successive doubling interval.
2. Fit an arbitrary slope and intercept separately on each interval, with the number of intervals \(o(\log(N/m))\).

The partitions can depend on the observed errors. The result applies to any fixed positive bin width, since each such bin meets at most a bounded number of unit bins. It forces divergence even when asked to encode the residual given the interval, allowing completely different integer labels to be common in different intervals.

**Theorem 2.** Let \(0<\gamma<1\) be fixed and \(R\to\infty\), \(R\le N^{1-\gamma}\). At each \(n\) take the histogram of
\[
               \left\lfloor S(n+j)-S(n)-r_nj-c_n\right\rfloor
                     \quad (0\le j<R)
\]
with uniform weights over \(j\). Use \(r_n=S(n)/n\) or a common freely chosen slope. The intercepts are arbitrary. Then the harmonic average of the entropies of these histograms tends to infinity as \(N/m\to\infty\).

A distribution concentrated at two isolated values could have an arbitrarily large mean absolute error while needing at most one bit. Thus (1) adds information to the [logarithmic error theorem](log_lines.md). Conversely, comparison with weights proportional to \((1+|k|)^{-2}\) gives the logarithmic result from (1) and Theorem 2. The new assertions provide no rate and do not exclude convergence of relative errors to zero.

## 1. Keep the histogram relative to the marked error

A uniformly bounded entropy does not imply tightness after a single translation. Here is a way to keep all the probability at the level of the **marked rows**. In either experiment let \(v\) be the real residual at the sampled position, \(P\) its segment or window histogram. Form the random measure
\[
                          M=\sum_{k\in\mathbb Z}P(k)\,\delta_{k-v}.          \tag{2}
\]
The masses now sit at their displacements from the sampled residual. The observed bin lies in \([-1,0]\). We have
\[
                     E[-\log M([-1,0])]\le E H(P).                       \tag{3}
\]
Here \(E H(P)\) first selects the segment or the center using the indicated weights. Under that selection the recorded bin has distribution \(P\).

Work on the compact metrizable space of nonnegative measures on \(\mathbb R\) of mass at most one, with vague convergence, that is, convergence against continuous compactly supported tests. Compactness also follows by putting unused mass at the point at infinity on the one-point compactification. The functional \(-\log M([-1,0])\) is nonnegative and lower semicontinuous because mass on a compact set is upper semicontinuous. Every limit of these measures is supported on some translate of \(\mathbb Z\), by passing to a limit of the fractional shifts. Thus under any weak limit of joint laws with the right side of (3) bounded, the marked measure has positive mass almost surely. Some other peaks may have disappeared to infinity.

Mark also the bilateral row \(x\) at the observation site and the slope \(r\). Write \(\tau_s\) for translation of a measure by \(s\). At adjacent observations on the same segment, or at adjacent offsets of a fixed window, the exact update is
\[
             (x,r,M)\longmapsto (Tx,r,\tau_{r-x_0}M).                     \tag{4}
\]
This update is continuous for bounded slopes, including on the zero measure. Suppose a limiting joint law is invariant under (4). For each nonzero marked measure choose \(b(M)\), its leftmost atom of largest mass. This exists by summability of the masses, is measurable and translates with the measure. For example one can enumerate atoms by unit cells on a translated lattice using the location of one occupied atom and compare their masses. Set
\[
          u=-b(M),\qquad A=\tau_{-b(M)} M,\qquad
                      Q_k=\frac{A\{k\}+A\{k-1\}}2.                       \tag{5}
\]
Then \(A\) is supported on the integers and \(Q\) is a list of nonnegative weights of sum at most one. Under (4), \(u\) changes by \(x_0-r\) and \(Q\) is invariant. The two terms in (5) handle both endpoints of the closed unit interval, so
\[
                   -\log Q_{\lfloor u\rfloor}
                               \le\log2-\log M([-1,0]).
\]
Thus every such limit supplies the finite-cost record forbidden by [the entropy obstruction](entropy_transfer.md), as soon as its conditional row law at almost every slope is fixed by run differentiation.

## 2. The limiting row law

Write \(x_n\) for the sequence marked at \(n\), padded arbitrarily on the far left. Consider the marginal of \((x_n,r_n)\) under harmonic sampling, along a subsequence where it converges. As in [the mean-square argument](moving_lines.md#2-slopes-under-dilation), all limiting rows are bilateral smooth rows. Assume \(r_n\) bounded and one of the following two conditions.

* \(r_n=a(n)=S(n)/n\).
* The slopes vary slowly in the sense that
\[
       \left\langle\sup_{n\le j\le2n}|r_j-r_n|\right\rangle\to0.            \tag{6}
\]
Extend the last slope past \(N\) when needed in (6). A common slope qualifies. So do bounded separate slopes on \(o(\log(N/m))\) intervals, since a boundary at \(b\) affects only \(b/2\le n\le b\), of bounded unnormalized harmonic weight.

Suppose the marginal is also that of an invariant limit in §1. Since \(u\) is finite, (4) and (5) imply that the averages of \(x_i-r\) on \(k\) consecutive sites in the limit tend to zero in probability and in \(L^1\), by boundedness of the increments. Consequently with \(b_i=x_{i,0}-r_i\) and \(g_k(n)=|k^{-1}\sum_{j<k} b_{n+j}|\),
\[
                    \lim_{k\to\infty}\limsup\langle g_k\rangle=0            \tag{7}
\]
along this subsequence. For each fixed \(k\) replacing nearby slopes by \(r_n\) in this comparison costs \(o(1)\) by (6) or the bound \(|a(n+j)-a(n)|\le j/n\).

Under (6) the harmonic mean of \(|a(n)-r_n|\) tends to zero. Indeed replace the average over the prefix by the average of \(k\)-term means with endpoint error \(O(k/n)\). The \(b_i\) part is bounded using (7) and \(\sum_{n\ge i}n^{-2}\le2/i\). Positions below \(m\) cost \(O(1)\) before harmonic normalization. For the slope part keep just \(\epsilon n\le i\le n\), paying \(O(\epsilon)\) for the rest. On this range \(|r_i-r_n|\) is bounded by a sum of at most \(1+\lceil\log_2(1/\epsilon)\rceil\) suprema in (6), evaluated at \(i,2i,4i,\ldots\) up to \(n\). For each fixed multiplier its harmonic average tends to zero by the same \(2/i\) bound and (6), since restricting a nonnegative harmonic sum to multiples costs at most that multiplier. Then let \(\epsilon\) decrease.

We also have \(\langle |r_{S(n)}-r_n|\rangle\to0\) from (6), since \(n\le S(n)\le2n\). For \(r_n=a(n)\) the prefix comparison is automatic, and the dilation comparison follows from (7) as in [the moving-slope calculation](moving_lines.md#2-slopes-under-dilation). Sum \(a(j+1)-a(j)=b_j/(j+1)\) from \(n\) to any position before \(2n\), replacing \(b_j\) by its \(k\)-term forward mean at cost \(O(k/n)\).

The run starts of the actual word occur at \(S(j)\), and there the run lengths reproduce the word at \(j\). Changing the harmonic summation from run starts to \(j\) gives, for the joint limiting row and slope law \(\xi\),
\[
     \int \mathbf1_{\{x_{-1}\ne x_0\}}G(\partial x,r)\,d\xi
                      =\int G(x,r)\,\frac{d\xi}{r}.                        \tag{8}
\]
Here \(\partial x\) reads the runs at a start. Indeed the endpoint changes cost bounded unnormalized harmonic weight. Use \(1/S(j)=1/(ja(j))\), the two comparisons above and continuous tests, as in [the run-start calculation](moving_lines.md#3-the-correct-law-at-the-run-starts). The limiting slopes are in \([1,2]\) by the prefix comparison. Disintegration at \(r\) shows that almost surely the conditional row law is fixed by the normalized derivative. The entire extended law (5) conditioned at \(r\) remains invariant, since the slope is invariant, and its expected cost is finite for almost every \(r\). This contradicts the [stationary theorem](entropy_transfer.md).

## 3. Passing to the limit in each experiment

Suppose the left side of (1) stays bounded along a subsequence. With slope outside \([0,3]\) all bins within the affected segment are distinct, since every step exceeds one in absolute value with a constant sign. Its entropy is at least minus the logarithm of the largest conditional site weight. If the affected segments together have mass \(p>0\), Jensen's inequality gives a contribution at least
\[
                      p\log\frac{p}{\sum_{J}\nu(\min J)} .
\]
Here the denominator may include all the segments. It tends to zero under either rule. Hence \(p\to0\). With a common slope none are affected eventually. For the second rule replace the slope on the affected intervals by zero and give the marked measure unit mass at zero on those intervals. This preserves the upper bound (3) and costs \(o(1)\) in shift invariance.

The adjusted laws are now on a compact space. Moving by one site changes harmonic sampling by \(o(1)\) in total variation. Segment boundaries have vanishing weight, as do the discarded intervals. Thus any subsequential weak limit is invariant under (4). Applying §§1–2 gives the contradiction.

For Theorem 2, if the mean entropies stay bounded restrict to \(n\ge\max(m,\lceil N^{1-\gamma/2}\rceil)\). The remaining harmonic mass is bounded below by a positive constant and the endpoint ratio still tends to infinity. On the restricted range \(R/n=o(1)\) uniformly. The common slope, if used, must be in \([0,3]\) eventually since distinct bins would cost \(\log R\). Mark \(x_{n+j}\) with \(r_n\) and (2), with \(j\) uniform in the window. The row and slope marginal has the same limit as that from marking \(x_n\) with \(r_n\), because all shifts by at most \(R\) sites change harmonic sampling by \(o(1)\) in total variation and change the moving slope by \(o(1)\). Moving the offset forward by one gives (4) except at the last site, of weight \(1/R\). Thus the limiting law has all the properties already excluded. This proves Theorem 2.

The entropy conclusion concerns the **average** over the chosen intervals or windows. It does not force the probability of every single bin to vanish, and it gives no lower bound for the ordinary limiting frequency of either digit.
