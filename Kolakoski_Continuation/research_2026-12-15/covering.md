# Transferring tile estimates to the prescribed word

15 December 2026

This note gives a finite covering inequality and two sufficient observations for all word frequencies. It combines the canonical estimate in [the earlier quantitative ergodicity paper](../background/689.md) with a second observation on the prescribed word. The first observation can come from completely different intervals. For the second, a divergent sum of credits suffices, **with no fixed lower cutoff on a block's credit**. The two asymptotic observations are unproved.

Throughout \(D_h=2\cdot3^h,\ q=3/2\), and total variation (TV) is half the sum of absolute differences. In a block \(B\) of length \(D_h\), write
\[
 c_h(B;R)=D_h^{-1}\sum_z\min(n_z(B),R)
\]
for the fraction credited at cap \(R\), an integer at least one. In a larger interval we use the aligned \(D_h\)-block containing the sampled site. Write \(p_{J,l}\) for the empirical \(l\)-address law in \(J\) and \(U_l\) for the uniform law. All trits are those of the underlying hierarchy.

## One sufficient test

Suppose \(R_h=h^{o(1)}\), allowing for example \(\lceil\exp(\sqrt{\log h})\rceil\). Use the prefix of length \(D_N\) of the two-start classical word, \(n=\lfloor\log_2(N/2)\rfloor\), and sample one site \(x\) uniformly. If for every \(\eta>0\) some \(\delta>0\) satisfies
\[
 \liminf_{N\to\infty}
 \Pr\left\{\frac1n\sum_{j=1}^n c_{2^j}(B_{2^j}(x);R_{2^j})\ge\delta\right\}
 \ge1-\eta, \tag{1}
\]
then **every finite word has its canonical frequency**. The digit frequency is \(1/2\). This is a different tradeoff from the [sublinear-cap digit test](../background/chain.md), which allows larger caps for the digit conclusion. For constant caps the [adaptive sparse block test](sparse_blocks.md) already permits much sparser observations.

The following more flexible two-part version implies the stated test.

* For some fixed \(\delta,A>0\), at each sufficiently large \(H\) find **some** smooth interval of length \(D_H\) in which the average, over \(j=1,\ldots,\lfloor\log_2(H/2)\rfloor\) and sites, of \(c_{2^j}(B;\lceil H^A\rceil)\) is at least \(\delta\). Call this the reference observation.
* In the actual prefix of size \(D_N\), let \(R_h=h^{o(1)}\). Require either divergence in probability of \(\sum_{j\le n} c_{2^j}(B_{2^j};R_{2^j})\), or divergence in probability of
\[
 \sum_{1\le h\le N/2} c_h(B_h;R_h)/h . \tag{2}
\]
  These sums may diverge arbitrarily slowly. No upper bound on the remaining multiplicities is required.

Then all canonical word frequencies follow. In fact given the reference observation, both alternatives for the actual word work with any \(R_h\le C h^\beta\) for a sufficiently small fixed \(\beta>0\) depending on \(\delta,A\). The power supplied by the argument may be very small. To deduce the result from (1), take \(\eta=1/4\) there for the reference observation, with \(H=N\) and any large enough common polynomial cap. Then use all \(\eta\) in (1) for the required divergence.

## The finite inequality

For \(h\ge l\) set
\[
 v_{h,l}=E_\rho\|p_{T_h,l}-U_l\|_{\rm TV},
\]
where \(T_h\) is the entire tile enclosing a canonical mark. This is a finite sum over oriented \(h\)-tiles of their TV distances weighted by their lengths divided by \(D_h\).

Fix an interval \(I\) of length \(D_N\) in any smooth hierarchy, and any finite list \(\mathcal H\subset[3,N/2]\) of heights spaced by factors of at least three, with \(l\le\min\mathcal H\). Fix integer caps \(R_h\). For a uniform site of \(I\) put
\[
 \begin{split}
 S&=\sum_{h\in\mathcal H} c_h(B_h(x);R_h),\\
 e_h&=2^{h+1}/D_h+2R_hD_{\lfloor h/3\rfloor}q^{-h},
 \qquad E=\sum_{h\in\mathcal H}e_h .
 \end{split}
\]
For any initial segment \(J\) of \(I\) with \(|J|\ge D_N/3\), and any \(t>0\),
\[
 \boxed{\displaystyle
 \|p_{J,l}-U_l\|_{\rm TV}
 \le 3\left[\Pr\{S\le t\}+e^{-t+E}
       +\sum_{h\in\mathcal H}
        \left(R_h v_{h,l}+e_h+D_h/D_N\right)\right].} \tag{3}
\]
A vacant list can be handled by the trivial bound one. In particular the right side is independent of which endpoint inside the indicated range was used.

### Construction and accounting

Visit heights from largest to smallest. In a remaining \(D_h\)-block take up to \(R_h\) complete copies of each oriented \(h\)-tile present, taking as many as possible. Since an oriented type gives each of its offsets once and the address is exactly the type and offset, the relative mass taken is between \(c_h-2^{h+1}/D_h\) and \(c_h\). Only the two possibly clipped tiles were discarded. Trim each selected copy to whole aligned \(D_{\lfloor h/3\rfloor}\)-blocks, and remove the resulting union from all later visits. The trimming costs at most \(2R_hD_{\lfloor h/3\rfloor}2^{h+1}/D_h\) in relative mass, using the number of types. Thus at least fraction \(c_h-e_h\) of each visited block is removed. Each subsequent block is wholly remaining or wholly removed. All earlier scores and survival decisions are constant inside it.

Write \(F\) for the final uncovered sites. Then
\[
 E_x\left[\mathbf1_F\exp(S-E)\right]\le1 . \tag{4}
\]
Indeed at each visit the multiplier in a surviving block is \(\exp(c_h-e_h)\) on the residual sites and zero on the removed ones. Its block average is at most one by \((1-u)e^u\le1\) for \(u\le1\), applied with \(u=c_h-e_h\). Iterate this bound, keeping the product of the earlier multipliers constant on the block. Consequently
\[
 |F|/D_N\le\Pr\{S\le t\}+\exp(-t+E).
\]

For each complete copy \(T\), the TV norm of the **unnormalized** centered address measure is \(|T|\|p_{T,l}-U_l\|_{\rm TV}\). Summing this cost over all selected copies in one \(D_h\)-block before trimming costs at most \(D_h R_h v_{h,l}\). Removing individual sites changes the norm by at most their number. Hence all removed sites at this visit, in blocks wholly inside \(J\), cost at most \(D_N(R_hv_{h,l}+e_h)\). The one block cut by the right endpoint of \(J\) costs at most \(D_h\). Add the uncovered sites with unit cost, divide by \(|J|\), and obtain (3). There is no need for the sites in different selected copies to have independently distributed addresses.

## Applying the reference observation

By [the finite variance estimate](variance.md), its first consequence and (8) there with the half-horizon variant, some \(\xi>0\) satisfies for every sufficiently large \(h\),
\[
 v_{h,l}\le4\cdot4^l h^{-\xi/2}
 \quad(0\le l\le\min(h^\xi,h/2)). \tag{5}
\]
Here the successful reference horizon is \(H=h\). One can increase its cap exponent to absorb rounding. In particular take any \(\beta<\xi/2\) with \(\beta>0\). For \(R_h\le C h^\beta\) and fixed \(l\), the sum of \(R_hv_{h,l}+e_h\) over a factor-three list with minimum \(K\) tends uniformly to zero as \(K\to\infty\), since \(3^{1/3}<q\). Also \(\sum D_h/D_N=o(1)\) for heights up to \(N/2\).

For the dyadic alternative one can choose a separated sublist at random as follows. Assign independent continuous uniform priorities to the eligible dyadic heights \(2^j\), \(K\le2^j\le N/2\), and keep strict local maxima relative to the immediate neighbors. One-element lists are kept. These heights have separation at least four. For fixed \(x\), the retained score has conditional mean at least one third of the original sum and variance at most five times that sum. Indeed indicators at distance greater than two in the list are independent, and each score lies in \([0,1]\). Thus the retained score tends to infinity in joint probability over the priorities and the site, by Chebyshev and the assumed divergence.

For (2), partition the range \([K,N/2]\) into dyadic bands, starting with powers of two above \(K\) and ignoring at most the first partial band. In each nonempty band independently draw one height with probabilities proportional to \(1/h\). Independently keep a band's draw only if its priority is largest among that band and all bands at index distance at most two. Retained heights are separated by a factor greater than four. Conditional on \(x\) the expected retained score is at least one fifth of the harmonic sum on these bands because the weight of each band is at most one. The contributions at distance greater than four are independent and lie between zero and one. The variance is at most nine times the mean, by bounding the second moments and the neighboring covariances by the corresponding first moments. The same divergence follows.

Average (3) over these choices. No random list is required in the conclusion. For each fixed \(K,l,t\), the first probability vanishes as \(N\to\infty\). Next send \(K\) and then \(t\) to infinity. This proves uniform TV convergence at every fixed address depth \(l\) and every prefix length in the range.

Finally a raw word of length \(b\) is known from an \(l\)-address unless the mark is within \(b-1\) sites of the right end of its tile. This exception is itself an address event with canonical mass at most \((b-1)q^{-l}\). Hence the TV error for the distribution of raw \(b\)-words is at most the address TV error plus that canonical mass, by coupling equal addresses and using the specified tile wherever the word fits. Actual continuations at the prefix end can be used, or omitted with a further error \(O(b/|J|)\). Sending \(l\) to infinity suffices. The ranges of \(J\) cover all sufficiently large prefix lengths. Restoring the first 1 makes no difference to the limits.

## A single sparser test with powers of the logarithm

Let \(R_h\le C(1+\log h)^A\) for any fixed \(C,A>0\). It suffices for the classical prefix that
\[
 \boxed{\quad
 \frac1{\log n}\sum_{j=1}^n c_{2^j}(B_{2^j}(x);R_{2^j})
           \ \longrightarrow\ \infty\quad\text{in probability} .
 \quad} \tag{6}
\]
Here \(n=\lfloor\log_2(N/2)\rfloor\). The numerator can be \(o(n)\), and all of its individual terms can tend to zero along the tested heights. There is no need for a separate reference observation in (6). For example, a lower bound of order \((\log n)^2\) outside a vanishing fraction of sites would suffice. This is a conditional example.

Indeed, apply (2) of [the variance proof](variance.md) at \(H=N\) with only one allowed height per band, its left endpoint. Thus \(M=O(\log H)\). Use a common cap \(R=n^2\max_{j\le n} R_{2^j}\) in that proof, bounded by a fixed power of \(\log H\). The expected number of successful bands is at least the expected sum of the credits minus \(1/n\), since the site contribution to each credit above the common cap is at most \(1/n^2\). Its ratio to \(\log\log H\) tends to infinity by nonnegativity and (6). The second rate conclusion and (8) there give, for each fixed \(l\) and each \(B>0\),
\[
 v_{h,l}=O_{B,l}((\log h)^{-B})
\]
at **all sufficiently large** heights \(h\), applying the hypothesis with \(N=h\). Take \(B>A+2\). The sum of \(R_hv_{h,l}\) over dyadic heights above \(K\) tends to zero as \(K\to\infty\). The previous thinning and covering proof now applies verbatim with these summable errors. In fact the large expected sum used for the rate can come from other intervals at every horizon, and then ordinary divergence in probability of the unscaled numerator on the actual word suffices.

### Growing words with a polynomial reference rate

The same proof gives a more quantitative interpretation. Suppose a factor-three list starting at \(K=K(N)\to\infty\) and ending by \(N/2\) has \(S\to\infty\) in probability and the reference assumption holds. Take \(l=\lfloor c\log K\rfloor\) with \(c\log 4<\xi/2-\beta\). The error sum from (5) still vanishes. Thus one gets simultaneous TV convergence even for words of length \(\lfloor K^d\rfloor\) whenever \(0<d<c\log q\). The statement applies to a random separated list with joint divergence as well. Under (1), one may take \(\log K=o(\log N)\) with \(K\to\infty\), since the omitted dyadic terms are \(o(n)\).
