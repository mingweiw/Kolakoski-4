# Where the mass of normalized tile lengths goes

17 December 2026 · Proposed proof for review

Let \(\mu\) be stationary for horizontal translation on bilateral smooth rows and fixed by [reading the run lengths from a typical run start](eigenlaws.md). Assume that the mean digit of almost every horizontal ergodic component is the same number \(r\). This includes the case of an ergodic law fixed by run differentiation, if one is given. Let \(\pi\) be the [law of an infinite key](greedy_keys.md#2-one-joint-law-on-infinite-keys) seen from a typical top letter. Its expansion at height \(n\) has length \(L_n\), and \(M_n=L_n/r^n\).

**Theorem 1.** The normalized lengths \(M_n\) converge in probability under \(\pi\), to a nonnegative function \(H\) of the key. For every \(0<p<1\) we have
\[
            E|M_n-H|^p\to0,\qquad E H\le 1=E M_n .                \tag{1}
\]
No summability of errors is assumed. There is a part of the ensemble on which convergence is in \(L^1\), carrying all of \(H\), and a remaining part on which \(M_n\to0\) in probability. The parts are unchanged by horizontal translation and by expansion. On the second part the expected mass is still preserved at every finite height.

**Theorem 2.** If the only events invariant under both translations and expansion have probability zero or one, there are just two alternatives.

* \(M_n\to0\) in probability. For every fixed \(C\), \(E[M_n\mathbf1_{M_n>C}]\to1\).
* \(M_n\to H\) in \(L^1\), with \(E H=1\). The limiting weight satisfies the exact recursion
\[
                r H(k)=\sum_{l\text{ child of }k} H(l)              \tag{2}
\]
for almost every key, with multiplicity. It is the unique nonnegative integrable solution with mean one.

Thus a lower bound on the fraction with \(L_n\ge a r^n\) for some \(a>0\), on just a subsequence, suffices for the second alternative in Theorem 2. The joint invariance hypothesis holds, for example, on a uniform cycle of horizontal ergodic components permuted by differentiation with a common digit mean. Neither theorem presumes \(r=3/2\), and neither uses a martingale assumption on the keys. The independent fair key case has its own stronger [almost sure conclusions](regularity.md).

## 1. Keep an entire row of infinite keys

At each finite horizon \(n\), take a row of law \(\mu\) conditioned on an \(n\)-cut and read upward \(n\) rows at that cut. Such a cut is the start of a run, at which the run-length row in turn has an \((n-1)\)-cut. The probability of an \(n\)-cut is \(r^{-n}\) by induction. Keep every top letter, marked with the \(n\) colors at its successive images. These probabilities are consistent by forgetting the last integration. Under this experiment the entire top row of marked letters is stationary, by inducing on the \(n\)-cuts. Taking the inverse limit gives a stationary law \(\zeta\) on rows \(z=(k_t)_{t\in\mathbb Z}\) of infinite keys. Its one-site distribution is \(\pi\).

Let \(T\) shift this marked row, \(a(z)\) be its origin digit, and \(\Theta\) expand it by one level, marking the beginning of the image of the origin. For a key \(k=a i \psi\), the [children](finite_keys.md#1-the-finite-state-question-is-exact) are \(i\psi\) and, only when \(a=2\), also \(i(\psi\cdot g_i)\), using phase transport through digit \(i\). In particular
\[
                 \Theta(Tz)=T^{a(z)}\Theta z .
\]
The image law \(\Theta_*\zeta\) equals \(\zeta\) conditioned on a run start. Indeed to inspect \(d\) colors on the expanded row use the construction with horizon \(d+1\). The extra condition at its top after expansion is exactly a run start in the construction with horizon \(d\).

There is a measurable inverse on run starts of full conditional measure. Read each run length \(a\), then take as its tail of colors the **whole key at the first site of this run**, starting with \(i\). This reconstructs the parent key. For arbitrary \(z\), let \(Pz\) be this inverse after moving the mark to the first site of its run. Then \(P\Theta z=z\) and \(\Theta Pz\) differs from \(z\) by a horizontal shift. Also \(P_*\zeta\) has density \(a/r\) relative to \(\zeta\), by counting all sites of each run.

Write \(\mathcal I\) for the horizontal invariant field on the marked rows, \(Ef\) for integration under \(\zeta\) and \(\bar f=E[f\mid\mathcal I]\). The common-mean assumption gives \(\bar a=r\). Indeed the horizontal averages have this almost sure limit already on the digit factor. On \(\mathcal I\) the map \(Rb=b\circ\Theta\) has inverse \(b\mapsto b\circ P\). Both act on invariant functions, since consecutive sites have the same parent mark or successive ones. Invariance under \(\Theta\) here and below means equality after composition up to null sets. The conditional laws just described ensure composition is well defined.

## 2. Averaging over the descendants

For integrable functions define
\[
               Qf(z)=\frac1r\sum_{d=0}^{a(z)-1}f(T^d\Theta z).
\]
Counting all sites of each run gives \(E Qf=E f\). Thus \(Q\) is a positive contraction in \(L^1\). We have
\[
 \begin{aligned}
 Q^n f(z)&=r^{-n}\sum_{d=0}^{L_n(k_0)-1} f(T^d\Theta^n z),\\
 Q^n1&=M_n,\qquad Q^n b=M_n R^n b\quad(b\text{ invariant horizontally}).
 \end{aligned}                                                     \tag{3}
\]
In particular \(R\) preserves integration on \(\mathcal I\), since \(E Qb=E b\) and \(\bar a=r\). For bounded invariant \(b\), \(Q((b\circ P)f)=b Qf\). Integration and duality now give
\[
                         \overline{Q f}=R\bar f .                  \tag{4}
\]

The key limit is
\[
                 \|Q^n f-M_n R^n\bar f\|_1\longrightarrow0
                      \qquad(f\in L^1).                            \tag{5}
\]
For \(f=g-g\circ T\) with bounded \(g\), (3) telescopes and gives a bound \(2r^{-n}\|g\|_\infty\). These differences are dense among integrable functions with zero horizontal conditional mean. Indeed for bounded \(f\) subtract the first \(m\)-term shift average, giving a finite sum of differences. The averages tend to \(\bar f\) in \(L^1\) by the ergodic theorem. Then truncate arbitrary integrable functions and use contraction. This proves (5) by applying the difference estimate to \(f-\bar f\).

In particular, applying (5) to \(f=a/r-1\) gives
\[
                         \|M_{n+1}-M_n\|_1\to0 .                   \tag{6}
\]
This also follows from the ordinary ergodic theorem applied to the tiles at physical sites. Successive differences tending to zero alone would not prove convergence.

## 3. Every persistent portion gives a fixed weight

Suppose \(\limsup_n E\min(M_n,1)>0\). Along a subsequence with this expectation bounded below by a positive constant, take simultaneous weak \(L^2\) limits
\[
                      M_n\wedge b\rightharpoonup h_b
                         \qquad(b=1,2,4,8,\ldots).
\]
Boundedness for each cutoff and a diagonal subsequence suffice. The limits are nonnegative and increasing with \(b\), with \(E h_1>0\) and \(E h_b\le1\). The operator \(Q\) is bounded in \(L^2\) since \(|Qf|^2\le(2/r)Q(|f|^2)\). By positivity,
\[
           Q(M_n\wedge b)\le M_{n+1}\wedge (2b).
\]
For fixed \(b\), (6) implies that replacing \(M_{n+1}\) by \(M_n\) after truncation on the right costs \(o(1)\) in \(L^2\), since the difference is bounded and tends to zero in \(L^1\). Pass to weak limits to get \(Q h_b\le h_{2b}\). Their increasing limit \(h\) satisfies \(0<E h\le1\) and \(Qh\le h\), hence \(Qh=h\) by preservation of the integral.

Let \(\mathcal J\subseteq\mathcal I\) consist of the \(R\)-invariant events. For any such nonnegative fixed function \(h\) its horizontal mean \(\bar h\) is \(\mathcal J\)-measurable by (4). Put \(A_h=\{\bar h>0\}\). Normalizing by \(\bar h\) on \(A_h\) and using zero elsewhere gives a nonnegative fixed function \(h'\) with \(\overline{h'}=\mathbf1_{A_h}\). This normalization commutes with \(Q\) by (3), first with bounded multipliers and then by monotone convergence. Formula (5) gives
\[
                   \|\mathbf1_{A_h} M_n-h'\|_1\to0 .               \tag{7}
\]
This proves Theorem 2 when \(\mathcal J\) is trivial. Uniqueness follows from (7). For a uniform cycle of ergodic horizontal components as in the theorem, each finite marked hierarchy conditioned on the bottom component is ergodic for the top shift, by inducing the bottom shift on its cuts. The bottom component is determined by the top one on the cycle, and the intensities of cuts are common to all components. Thus conditioning on the top component gives an inverse limit of ergodic systems, still ergodic. Equivalently conditional expectations of an invariant function on all the finite horizons are constant there. The expansion cyclically permutes these components, so \(\mathcal J\) is trivial.

## 4. The general split

The family of supports \(A_h\) in §3 is closed under countable unions up to null sets. Sum the normalized functions with strictly positive summable coefficients. Choose one such union \(A\) attaining the supremal probability over the family, allowing the zero function and the empty support. On \(A\) use (7) and denote the resulting limit by \(H\), taking it zero elsewhere. On \(A^c\), \(M_n\to0\) in probability. Otherwise the same truncation proof with \(\mathbf1_{A^c} M_n\) would give a nonzero fixed weight supported in \(A^c\), contradicting the choice of \(A\). All estimates used there are unchanged because \(Q\) commutes with multiplication by this indicator.

Thus \(M_n\to H\) in probability. Since all \(M_n\) are functions of the single infinite key at the origin, so is their limit, by taking an almost surely convergent subsequence. In particular \(QH=H\) reads as (2). We have
\[
 \bar H=\mathbf1_A,\qquad E H=\zeta(A),\qquad
 \lim_n E[\mathbf1_{A^c} M_n\mathbf1_{M_n>C}]=\zeta(A^c)
                              \quad(C>0).
\]
Here \(E[\mathbf1_{A^c} M_n]=\zeta(A^c)\) by (3) and the omitted bounded part tends to zero in mean. The event \(A\) uses the entire marked row, whereas \(H\) needs only the origin key. Even on \(A\) the theorem allows \(H=0\) at some keys. For \(p<1\) the uniform bound \(E[M_n^p\mathbf1_{M_n>C}]\le C^{p-1}\) gives (1).

Consequently full \(L^1\) convergence is equivalent to uniform integrability on **any one** infinite subsequence, and to \(E H=1\). A positive fraction of lengths of order \(r^n\) on a subsequence gives a nonempty part \(A\). Without joint ergodicity it need not give the whole ensemble by this argument. The [countable component theorem](greedy_components.md) under summable errors is in the full-convergence case by the direct argument there.
