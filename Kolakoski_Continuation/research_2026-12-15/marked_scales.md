# Information gained beyond the first tile

17 December 2026 · Proposed proof for review

At a uniform canonical site consider a marked window \(Z_h(n)\) with addresses at depth \(h\). The initial address costs exactly \(\log D_h\) nats, \(D_h=2\cdot3^h\). We study how much remains to be specified at the physical length scale
\[
                    n=1+tq^h,\qquad q=3/2,\qquad t\ge0 .
\]
For a nonintegral length use the mixture of the two adjacent integers giving the indicated mean length. The quantities below are interpolated at **fixed** \(h,t\) by this convention. The length itself is always given. Write \(\mathcal E_h(t)=H(Z_h(n))-\log D_h\), where \(H\) is Shannon entropy averaged over these lengths.

**Conclusions.** The excess \(\mathcal E_h(t)\) decreases weakly with \(h\) at each fixed \(t\). Its limit is strictly positive at every \(t>0\) if the [length martingale is regular](regularity.md), and identically zero otherwise. In the second case essentially all canonical probability eventually consists of windows specified by the first address alone. Yet for every \(t>0\) the number of different windows divided by \(D_h\) then tends to infinity. The latter statement has an exact inverse-moment criterion even in the regular case.

All results below concern the canonical probability and the full smooth language. The [empirical match criterion](match_speed.md) discusses a separate transfer to the classical word.

## 1. The boundary visible from one address

Write \(K\) for the height of the driver segment touched, and \(e\) for its terminal length. By the [marked mass formula](marked_law.md),
\[
        p(Z)=D_h^{-1}2^{1-e}3^{-K},\qquad
        \mathcal E_h(t)=E_\rho[K\log3-(1-e)\log2].
\]
For a fair seed and fair entering colors put \(M_h=L_h/q^h\), with \(L_h\) the literal tile length. Then
\[
            \boxed{\Theta_h(t):=\Pr_\rho(K>0)=E\min(t,M_h).}       \tag{1}
\]
Indeed \(K=0\) means exactly one tile is touched. With the starting address there are \(L_h\) possible offsets, of which \(\min(n-1,L_h)\) require a second tile. All offsets are equally probable across the entire set of oriented keys. This gives (1), with interpolation since all lengths are integers. Precisely on crossing the boundary, both choices of the next driver digit are possible, and its address reveals the choice. Away from crossings no extra information is needed.

The entire curve thus recovers the length distribution from the right derivative \(\Pr(M_h>t)\). In particular \(\Theta_h(1)\) is the overlap of fair and size-biased sampling in the [finite entropy estimate](finite_restart.md). It decreases with \(h\), by concavity and the martingale property. At each positive \(t\), its limit is positive exactly in the regular case.

## 2. An ordered family of distributions

Use the [two mixed length trees](marked_counts.md). Normalize their hinges by \(q^h\),
\[
   f_k=E(t-B_{k,h}/q^h)_+,\qquad
   g_k=E(t-C_{k,h}/q^h)_+.
\]
In particular \(f_0=t\). Both increase weakly as \(h\) increases. Indeed after the \(k\) padded steps the successive literal lengths divided by \(q^h\) are martingales with the orientation of the last row still hidden. At zero literal steps the initial orientation is fair by complement symmetry. A literal step adds no guards. Before the last orientation is exposed the two possible next lengths sum to three times the present length. This applies to an empty word as well. Now use convexity of the hinge. The integer interpolation is exact at every such hinge.

Put \(x_k=g_k-f_{k+1},\ y_k=f_k-g_k\). By the counting theorem,
\[
   \Pr(K>k)=q^{-k} y_k\le t q^{-k},\qquad
   \Pr(K=k+1,e=0)=\frac{2(y_k-x_k)}{3q^k}.                           \tag{2}
\]
For the second identity, multiply \(2^{h+k+1}(Y_k-X_k)\) by \(3^{-h-k-1}\).

Set \(T=(3+e)q^K\). Its possible values in increasing order are \(4,3q,4q,3q^2,4q^2,\ldots\). One has the exact identities
\[
 \boxed{\begin{aligned}
    E_\rho T&=4+t,\\
    E_\rho(T-4q^k)_+&=f_k,\\
    E_\rho(T-3q^{k+1})_+&=(f_k+g_k)/2.
 \end{aligned}}                                                    \tag{3}
\]
For the middle identity, write \(T=4q^K-q^K\mathbf1_{\{e=0\}}\). The first part of its excess gives \(2\sum_{j\ge k}y_j\) by summing the tail in (2). The deduction for empty terminals gives \(\sum_{j\ge k}(y_j-x_j)\), leaving \(\sum_{j\ge k}(x_j+y_j)=f_k\). At \(k=0\) this gives the mean. The second threshold is larger by \(q^k/2\), and the lost expectation is \(y_k/2\), which gives the last line.

Since the hinge expectations interpolate linearly between the displayed thresholds, \(T\) increases in convex order as \(h\) increases. This means that it has the same mean and that the expectation of **every** convex function increases weakly. For each comparison the support is finite, so piecewise linear interpolation of the function and summation of changes of slope prove the claim.

At every fixed \(k\), \(f_k,g_k\) converge because they increase and are bounded by \(t\). The two probabilities in (2) therefore converge, including the complementary singleton probabilities by subtraction. The uniform tail estimate shows that the full law of \((K,e)\) converges in total variation. All fixed moments of \(K\) converge too. On bounded \(t\)-intervals this convergence is uniform since each hinge is 1-Lipschitz in \(t\) and the tail estimate is uniform. Consequently the conclusions about limits apply also if \((n-1)/q^h\to t\) through integer window lengths.

## 3. Monotone information and power sums

Let \(M_{h,s}\) be the sum of the \(s\)-th powers of the marked word masses, interpolated as above. Write \(R_{h,s}=D_h^{s-1}M_{h,s}\). For \(a=2^{-s}, b=3^{-s}, r=2b\), formula (4) of the [exact calculation](marked_counts.md#2-proof-by-counting-placements) becomes
\[
 R_{h,s}=1+2^{s-1}\left((2a-1)t+
             \sum_{k\ge0}r^k(\alpha f_k+\beta g_k)\right),
 \qquad
 \alpha=2ab+2b-4a+1,\quad\beta=2(ab-2b+a).
\]
For \(s>1\) both coefficients are positive. For \(\alpha\), its derivative divided by \(2a\) equals \(2\log2-b\log6-(b/a)\log3\), increasing and positive from 1 onwards. For \(\beta\), the factor \(\beta/(2a)=1+3^{-s}-2(2/3)^s\) has positive derivative there. Both vanish at 1. Thus \(R_{h,s}\) increases with \(h\) for \(s>1\). Since all masses are at most \(D_h^{-1}\), the quantities are bounded above by one. Taking the negative right derivative at 1 gives the asserted decrease of \(\mathcal E_h\).

By (2), \(R_{h,s}=E_\rho[(2^{1-e}3^{-K})^{s-1}]\) converges also for \(\log_3 2<s<1\), by a geometric tail bound. For every \(s>\log_3 2,\ s\ne1\), the limit equals 1 in the singular case. In the regular case it is strictly less than 1 for \(s>1\) and strictly greater for \(s<1\) at any \(t>0\), by (1). The same argument gives positivity or vanishing of the limiting Shannon excess. An explicit upper and lower estimate valid at every depth is
\[
  \Theta_h(t)\log q\le\mathcal E_h(t)
    \le \log3\sum_{k\ge0}\min(\Theta_h(t),tq^{-k}).
\]
In the singular case the first moment of \(T\) in (3) persists even though \(T\) converges to 4 in probability. At the critical order \(s=\log_3 2\), the pointwise ratio of \((2^{1-e}3^{-K})^{s-1}\) to \(T\) is \(1/4\) or \(2^{s-1}/3\). This yields uniform bounds at that order. We do not deduce convergence there in the singular case.

## 4. When the normalized count stays finite

Let \(A\) be the almost sure limit of \((B_{j,0}+4)/q^j\), the normalization of [the information profiles](information_profiles.md). Write \(\gamma=\log_q3\). For fixed \(t>0\) and real \(s<\log_3 2\),
\[
    \boxed{\quad \sup_h R_{h,s}(t)<\infty
          \quad\Longleftrightarrow\quad E A^{\,1+\gamma(s-1)}<\infty .\quad} \tag{4}
\]
In the finite case there is a positive limit, and otherwise \(R_{h,s}(t)\to\infty\). This includes the count at \(s=0\), where \(R_{h,0}=P_h(n)/D_h\), increasing with \(h\).

For the proof let \(\mathcal B_k\) be the limit in law of \(B_{k,h}/q^h\) as \(h\to\infty\), which exists by the literal martingale argument. The following stochastic bounds suffice for \(k\ge3\):
\[
                    q^{k-3} A\ \preceq\ \mathcal B_k\
                                       \preceq\ q^k A .            \tag{5}
\]
The upper bound follows by restoring all missing guards. For the lower one the third padded generation has at least nine sites. Keep an interior cut with at least three sites on either side. Expand the empty word about this cut with **full padding** throughout the remaining \(k-3+h\) steps. The margins of three expand to at least four before paying the one-site cost on each side. At each step the color at the selected interval is a predictable flip of a fresh fair color, so the smaller expansion has the padded-tree law. Divide by \(q^h\) and pass to the limit.

For \(r=2\cdot3^{-s}>1\) the coefficients \(A_s,B_s\) in the second line of the moment formula are both positive. Consequently \(R_{h,s}-1\) is comparable to
\[
       \sum_{k\ge0}r^k(x_k+y_k)
                =t+(1-1/r)\sum_{k\ge1}r^k f_k .
\]
The right side increases with \(h\). By monotone convergence and (5) its limit is finite exactly when
\(\sum_{k\ge1}r^k E(t-q^k A)_+<\infty\). For an outcome \(A>0\) bound the sum above by cutting at \(q^k A<t\), and below by keeping \(q^k A<t/2\). The two geometric sums give precisely the negative moment of exponent \(-\log_q r=1+\gamma(s-1)\). If \(A=0\) both series diverge. When the bound is finite, summability of the limiting \(r^k f_k\) justifies passage to the limit in the coefficient formula itself. If it is infinite the lower comparison gives divergence. The monotonicity of the count follows directly from (3) of the counting theorem.

The same proof works for varying positive length ratios tending to \(t\) by bounding them between two fixed positive constants and using the continuous finite hinges. In the regular case one can include the critical order in the convergence statement. Here \(r=1\), and the tail from \(k\ge m\) of the sum of \(x_k+y_k\) is exactly \(f_m\). By (5) its upper bound \(E(t-q^{m-3}A)_+\) tends to zero. This controls the tail without any negative-moment assumption.
