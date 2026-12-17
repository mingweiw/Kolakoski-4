# A test using one atom without common component means

17 December 2026 · Proposed proof for review

Let \(\mu\) be horizontally stationary on bilateral smooth rows and fixed by reading run lengths at a typical start. Write \(r=\int x_0\,d\mu\). **There is no assumption of a common digit mean among its ergodic components.** Let \(\pi\) be the law of the infinite key at a typical top site with the finite distributions obtained by [conditioning on successive cuts](greedy_keys.md#2-one-joint-law-on-infinite-keys). For an atom \(k\) of \(\pi\), let \(L_n(k)\) be its length after \(n\) expansions.

**Theorem.** Exactly one of the following holds.

1. \(L_n(k)/r^n\to0\).
2. The [first-return and avoidance tests](key_cycles.md#the-test) hold at \(R=r\), and the resulting cycle \(e_0,\ldots,e_{d-1}\) occurs with the following **exact weights** in the horizontal ergodic decomposition of \(\mu\),
\[
                      \boxed{\quad w_i=\pi\{k\}\,\beta_i .\quad}    \tag{1}
\]
In this case \(L_n(k)/r^n\) has positive limits on every residue modulo \(d\). Its limiting contribution to physical length in residue \(i\) is \(\pi\{k\}d\beta_i/M\).

Thus one positive limsup detects an entire atomic cycle. No convergence of normalized lengths on other keys is needed. In particular if \(\mu\) has no periodic atoms in its horizontal ergodic decomposition, every individual key atom has vanishing normalized length. This does not forbid many individually small tiles.

## 1. Summing paths with no return

On all infinite keys, interpret \(A\) as the kernel counting immediate children with multiplicity. Thus \((Af)(l)\) is the sum of \(f\) over the one or two children of \(l\). It sends continuous functions to continuous functions in the product topology. Counting sites in runs gives
\[
                               \pi A=r\pi .                        \tag{2}
\]
This identity holds at finite depth by conditioning on the extra run start in the marked construction. Integrate the sum over every child of that parent. Since the intensity of starts is \(1/r\), this gives (2) on every cylinder, hence on all Borel sets. The same argument works for the entire row of keys. In particular an expansion followed by summing over all descendant marks preserves its law after division by \(r^n\).

Write \(\alpha=\pi\{k\}>0\), \(A_0(l,E)=A(l,E\setminus\{k\})\), and \(u_n=\delta_k A_0^n\). The vectors \(u_n\) count paths avoiding \(k\) in steps 1 through \(n\), of mass \(b_n\). Since \(\pi=\alpha\delta_k+r^{-1}\pi A_0\), iteration gives
\[
                  \pi\ \ge\ \alpha\sum_{n\ge0}r^{-n}u_n .          \tag{3}
\]
This argument needs only a positive eigenprobability in (2). Thus the avoidance series converges. Apply the functional \(\eta\mapsto r^{-1}(\eta A)\{k\}\) to (3) to get \(\sum_{n\ge1}f_n r^{-n}\le1\), using the first-return counts.

## 2. What can prevent a positive limit?

Put \(p_n=f_n r^{-n}\), \(v_n=a_n r^{-n}\), where \(a_n\) counts all paths back to \(k\). The first-return recurrence gives \(0\le v_n\le1\). If \(\sum p_n<1\) then \(\sum v_n=(1-\sum p_n)^{-1}<\infty\). If \(\sum p_n=1\) but the mean return time is infinite, still \(v_n\to0\). To see this reduce by the gcd of the support of \(p\) as in [the renewal proof](key_renewal.md#2-elementary-renewal-limit). Along a subsequence attaining the upper limit, all fixed sufficiently large backward offsets within this lattice tend to the same upper limit. Use a fixed backward shift and keep any finite number of terms in the tail identity (5) there. Their limiting sum is at most one. The sum of the tails diverges, forcing that upper limit to be zero.

In either case convolution with the summable sequence \(r^{-n}b_n\) tends to zero. This convolution equals \(L_n(k)/r^n\) by the last-return formula. The remaining possibility is exactly the test (2) of [the criterion](key_cycles.md#the-test). In that case the [construction](key_realization.md) gives a cycle with the asserted positive length limits.

## 3. Recovering the exact weights

Under the tests, (3) reads \(\pi\ge\alpha\sum_i\nu_i\) in the notation of [the count vectors](key_renewal.md). For every finite digit cylinder \(U\), count copies entirely within a single \(n\)-tile, using (2) on rows. Dropping copies crossing boundaries gives
\[
   \mu[U]\ge r^{-n}\int N(U,\theta^n(l))\,d\pi(l)
       \ge \alpha\sum_i \beta_i B_{i,n}(U) .
\]
Here the counts read just the digit labels in the substituted words. The last quantities are (2) of [the realization proof](key_realization.md), summed over all corresponding marked words. They tend to the digit-cylinder probabilities \(e_i[U]\) by the unit limiting mass at each word length. Taking limits proves measure domination \(\mu\ge\alpha\sum_i\beta_i e_i\). Indeed the cylinder inequalities apply to disjoint unions at a fixed length and give positivity on every continuous nonnegative test by approximation.

Let \(\mathcal D\) denote unnormalized differentiation on horizontal measures. Then
\[
       \mathcal D\mu=\mu/r,\qquad
       \mathcal D e_{i+1}=e_i/r_i,\qquad
       r_i=r\beta_{i+1}/\beta_i .
\]
The subtracted submeasure is therefore an eigenmeasure at the same \(r\). The marked law is linear on these measures, extending it to positive multiples by the same multiple. In fact the restriction to an \(n\)-cut is multiplied by the common \(r^n\) to give the marked probability at height \(n\). For the submeasure \(\alpha\sum_i\beta_i e_i\) this gives single-key measure \(\alpha\sum_i\nu_i\). Starting at phase \(i+n\) the conditioning costs \(1/R_{i,n}\), and \(\beta_{i+n}/R_{i,n}=\beta_i/r^n\). Hence the residual measure has zero mass at key \(k\).

If the residual horizontal measure had any positive component weight \(w'_i\) on this cycle, positivity of \(\mathcal D\) and uniqueness of the ergodic decomposition would give
\[
                     w'_i/r\ge w'_{i+1}/r_i
\]
around the entire cycle. For example subtract the component \(w'_{i+1}e_{i+1}\) first and differentiate. Every weight would then be positive. The product relation forces equality at every step and the residual weights would be a positive multiple of the \(\beta_i\). This would supply positive residual mass at \(k\), a contradiction. This proves (1).

This result also recovers the atom implication of the [component theorem](greedy_components.md) under summability. There all means agree and the limiting physical weights concentrate on a countable list of atoms, so only uniform mixtures on the resulting cycles remain.
