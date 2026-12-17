# Shift-invariant measures attaining the fast growth spectrum

17 December 2026 · Proposed proof for review

Let \(X\) be the full smooth language or the language of \(W\). For a ray \(y\) in the corresponding one-sided space, let \(H(y[0:N])\) count the trimmed derivatives to length at most one. Write
\[
 E_X(x)=\left\{y:\ \lim_{N\to\infty}\frac{H(y[0:N])}{\log N}
                                      =\frac1x\right\}.
\]
Equivalently the local information of the canonical law \(\rho\) divided by \(\log N\) tends to \((\log3)/x\). Use the metric of inverse common-prefix length. For \(t\ge1\) put
\[
    a(t)=\lim_n\frac{\log Z_n(t)}n,\qquad
    g(x)=\inf_{t\ge1}\{a(t)-t x\},\qquad R=\lim_{t\to\infty}a(t)/t
\]
with the key sums of the [finite information identity](law_information.md).

**Theorem.** For any of the following speeds there is an exact-dimensional **horizontally shift-invariant** probability \(\mu\) on ordinary digit rows, giving full probability to \(E_X(x)\), with
\[
         \boxed{\quad
         \lim_N\frac{-\log\mu[y[0:N]]}{\log N}
               =1+\frac{g(x)}{x}
               =\dim_H E_X(x)=\dim_P E_X(x)
                     \quad(\mu\text{-almost surely}).\quad}          \tag{1}
\]
The speeds are the right derivative at 1, either one-sided derivative at any \(t>1\), and the maximum \(R\). At an interior corner the assertion refers to its two endpoint slopes. We also obtain (1) for any slope realized by an ergodic maximizing distribution at a finite order \(t>1\).

The [position-path argument](orbit_spectrum.md) established the dimensions for the listed endpoint slopes. The additional feature here is invariance under a shift by **one raw digit**. Horizontal ergodicity is not asserted. The law is the barycenter of an invariant distribution of row laws on the bilateral shift, projected to the one-sided space. In the classical case every finite window therefore occurs in \(W\). The construction does not say how often it occurs there.

## 1. Selection of a maximizing distribution

By the [row-law variational formula](law_pressure.md),
\[
       a(t)=\max_\pi\{ h_\pm(\pi)+t\chi(\pi)\},\quad
       \chi(\pi)=\int\log\lambda(e)\,d\pi(e).
\]
The maximum runs over \(D\)-invariant probabilities on the compact space of horizontal stationary laws. The function \(\chi\) is continuous and \(h_\pm\) is upper semicontinuous. Write \(h=h_\pm(\pi)\).

We need ergodicity of \(\pi\) under \(D\), which is different from horizontal ergodicity of its sampled laws. The functional \(h_\pm\) averages exactly over the \(D\)-ergodic decomposition. Indeed the ergodic component of a law \(e\) under \(D\) can be recovered almost surely from \(De\) by future empirical averages, and \(De=D(Je)\). The unordered pair thus determines the component almost surely. Conditioning on it already conditions on this component, so the expected entropy of the choice within the pair is the average of the corresponding component entropies. A self-complementary law always contributes \(\log2\). This argument also applies when a complement falls outside the chosen hull, since the derivative of a pair is computed in the ambient space.

At an interior \(t\), the largest and smallest values of \(\chi\) among maximizers give \(a'_+(t)\) and \(a'_-(t)\). The first assertion holds at 1 as well. For example a maximizer gives a supporting line. In the reverse direction, take maximizers at \(t+\epsilon\) and a limit as \(\epsilon\downarrow0\). Upper semicontinuity and continuity of the value give a maximizer at \(t\), and its slope is at least the limiting right secant slope. Decomposing a maximizer of extremal slope preserves both optimality and that slope almost surely.

At \(R\) maximize \(h\) subject to \(\chi=R\). This constraint is feasible since \(0\le h\le\log 2\) and \(R=\max\chi\). The maximum equals \(g(R)\). Indeed \(a(t)-tR\) decreases to \(g(R)\), and along any sequence of finite maximizers with \(t\to\infty\), their speeds tend to \(R\). Any limit has \(h\ge g(R)\) by upper semicontinuity. The reverse inequality follows by testing it at each order. Here too there is an ergodic maximizer.

In each case select such a \(\pi\) with \(\chi=x,\ h=g(x)\), and form \(\mu=\int e\,d\pi(e)\).

## 2. A bound on a single row at all large heights

Let \(U_n\) be its address at the origin, \(I_n=-\log\mu(U_n)\) and \(\ell_n=\log L_n\) the log size of the containing tile. By [the site inequalities](law_information.md#3-almost-sure-lower-bounds), almost surely
\[
             \liminf I_n/n\ge h+x,\qquad \liminf \ell_n/n\ge x.       \tag{2}
\]
For every fixed \(t\ge1\) the probability on addresses proportional to \(L_n^{t-1}\) gives
\[
                \limsup_n\frac{I_n+(t-1)\ell_n}{n}\le a(t).          \tag{3}
\]
In fact the chance that the actual cylinder probability is smaller than \(e^{-n\epsilon}\) times that comparison probability is at most \(e^{-n\epsilon}\). Borel–Cantelli and a countable dense set suffice for (3) simultaneously at all finite orders by continuity and \(0\le\ell_n/n\le\log 2\).

It follows that \(\limsup I_n/n\le x+g(x)\). When the selected order satisfies \(1<t<\infty\), (2) and (3) force \(\ell_n/n\to x\) as well. For the slope at 1 take orders \(1+s\) to get
\[
                \limsup \ell_n/n\le\frac{a(1+s)-a(1)}s
\]
for all \(s>0\). At \(R\) use (3) as \(t\to\infty\). Thus in every case
\[
               I_n/n\to h+x,\qquad \ell_n/n\to x
                         \quad\mu\text{-almost surely}.             \tag{4}
\]
For \(1<t<\infty\) there is also a quantitative entropy statement. Each of the first two relative entropies on the right of the [site identity](law_information.md) is at most \(\log Z_n(t)-na(t)=o(n)\). The third, before multiplication by \(t-1\), is at most this same error divided by \(t-1\).

## 3. Ordinary right-hand words

The position inside a tile given its key is uniform by horizontal stationarity. Consequently the number of sites remaining in it, including the origin, also has log divided by \(n\) tending to \(x\) almost surely. The probability that it is below \(L_ne^{-n\epsilon}\) is at most \(e^{-n\epsilon}\). Containment in one tile proves the upper bound \(1/x\) on the limiting height ratio.

For the other direction, a word of height at most \(n\) touches at most seven \(n\)-tiles by the [endpoint bound](word_entropy.md#the-window-estimate). For \(A<N/7\) the chance it has height at most \(n\) **and** the first tile has length at most \(A\) is at most \(42A/N\). Indeed, at an \(n\)-cut each of the next six tiles has the same mean length by the induced shift. Some such tile must have length at least \(N/7\). The change to site sampling on the indicated event costs at most \(A\) divided by that mean length. Use \(N=\lceil e^{n(x+2\epsilon)}\rceil,\ A=e^{n(x+\epsilon)}\). The probabilities are summable, and by (4) the bound on the first tile eventually holds. Monotonicity between these thresholds and then \(\epsilon\downarrow0\) give the claimed height limit.

Finally use \(N=2^j\) and \(n=\lceil(1+\delta)\log N/x\rceil\). Containment holds eventually almost surely. For each word \(w\) of length \(N\), at most \(2\cdot3^{n-H(w)}\) addresses give \(w\) by containment. This follows by summing their disjoint canonical masses \(1/(2\cdot3^n)\). Except on an event of probability at most \(e^{-\delta n}\) among contained words,
\[
      \mu(U_n)\le\mu[w]\le 2\cdot3^{n-H(w)}e^{\delta n}\mu(U_n).
\]
Sum the masses of the offending addresses for each word. The exceptional probabilities are summable along these \(j\). Apply (4), send \(\delta\) down to zero and use monotonicity between the powers of two. This proves the pointwise limit (1). Its expectation has the same limit by the polynomial word count. The mass distribution principle now gives the Hausdorff lower bound.

For clarity, the packing upper bound works also for a slope attained inside a corner. Use the [moment estimate](orbit_spectrum.md#1-statements) at \(s=a(t)/\log3\), so that \(\sum_{|w|=N,\ w\in X}\rho[w]^s=N^{1-t+o(1)}\). On the set where \(H(y[0:N])\le(1/x+\epsilon)\log N\) for all \(N\) from some fixed point on, each such summand is at least \(2^{-s}N^{-a(t)(1/x+\epsilon)}\). Thus its upper box dimension is at most \(1-t+a(t)(1/x+\epsilon)\). Take a countable union over starting points, send \(\epsilon\) to zero and infimize over \(t\ge1\). In the full space the same moment bound follows from [the full-language calculation](renyi.md).

## 4. A variational consequence for the classical hull

For any \(t\ge1\),
\[
 a(t)=\max_{\xi\ \mathrm{horizontally\ stationary}}
     \liminf_n \frac{H_\xi(U_n)+(t-1)E_\xi\log L_n}{n}.              \tag{5}
\]
The same holds with limsup. The upper bound follows by the finite entropy inequality for the comparison probabilities in (3), for any stationary law on the chosen hull. For the reverse bound choose a maximizer as in §1 and apply (4), using the exponential bound on the number of addresses to pass to expectations. This gives a maximum at a single stationary law even though the finite optimizing distributions need not be consistent between heights.

In particular if the pressure has two different one-sided slopes at an interior order, the two selected horizontal probabilities are mutually singular. Almost every ordinary ray under each one has its own different limiting ratio of height to log prefix length. No assertion that a corner exists is needed.
