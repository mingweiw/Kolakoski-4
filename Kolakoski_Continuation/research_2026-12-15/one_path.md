# Recovering horizontal ergodic components from one integration path

16 December 2026

Start with a single digit and integrate repeatedly, using a fresh fair starting color each time. At time \(j\) write \(v_j\) for the resulting word and assign it weight
\[
          M_j=|v_j|/q^j,\qquad H_N=\sum_{j=0}^{N-1}M_j,\qquad q=3/2.
\]
Let \(\nu_j\) be the stationary row law obtained by repeating \(v_j\) periodically and choosing a uniform shift of it. Use \(\rho\) for the canonical stationary law on smooth rows and \(\sigma\) for **its distribution on ergodic components**, so \(\int e\,d\sigma(e)=\rho\). The components here are for translation along a row.

**Theorem.** The event \(H_\infty=\infty\) has probability zero or one, the same for both initial digits. If it has positive probability, then almost surely
\[
       \boxed{\displaystyle
         \frac1{H_N}\sum_{j<N} M_j\,\delta_{\nu_j}
                       \ \longrightarrow\ \sigma .}               \tag{1}
\]
This is weak convergence of measures on the compact space of stationary row laws. For example, if \(F_j(u)\) is the fraction of starts giving a fixed block \(u\) on the cyclic word at time \(j\), then
\[
  \frac{\sum_{j<N}M_j F_j(u)^2}{H_N}
                \longrightarrow \int e[u]^2\,d\sigma(e).
\]
One can likewise take products for different words in the **same generation** or any continuous function of a finite list of frequencies.

The distinction between the measure and its barycenter matters. In (1) the empirical observations are the *whole laws* of individual finite words. If \(\rho\) is ergodic then the right side is a point mass. In general, the left side recovers the mixing distribution. In particular its variance for a cylinder is exactly the limiting between-component variance.

Under the same hypothesis, almost every horizontal component has digit mean \(q\). This last consequence alone also follows from [the short-overlap estimate](overlap.md). If \(M_j\) has a positive limit, the weights in (1) can be dropped. The more general hypothesis allows a priori for weights tending to zero. No divergence assumption for the one path of all 2's is used, and no genericity assertion about that path follows.

## Sufficient numerical conditions

Write \(X_j\) for \(M_j\) from seed 2, and \(C_{j,s}=E X_j^{-s}\). Either of the following series conditions suffices for (1):
\[
   \sum_{j\ge1} C_{j,s}^{-1/s}=\infty\quad(s>0),\qquad
   \sum_{j\ge1}\left(\frac{l_j^\gamma}{P(l_j)}\right)^{1/d}=\infty ,
   \quad
   d=\frac{\log 2}{\log q},\quad \gamma=1+d,\quad l_j=\lceil q^j\rceil . \tag{2}
\]
Here \(P(n)\) counts all length-\(n\) smooth words. For example a bound \(P(n)=O(n^\gamma(\log n)^d(\log\log n)^d)\) would suffice. These series tests remain open.

For the first test take \(b_j=(2C_{j,s})^{-1/s}\). Markov gives \(\Pr(X_j\ge b_j)\ge1/2\). The averages of these indicators with deterministic weights \(b_j\) have expectations at least \(1/2\). Their limsup thus has expectation at least \(1/2\) by boundedness. On the event that the limsup is positive, \(\sum X_j=\infty\). The second series implies the first with \(s=d\), by [the finite moment comparison](finite_restart.md) and the positive lower bound on \(P(n)n^{-\gamma}\) in [the dilation calculation](dilation.md).

## A positive operator on seed and colors

Use the fair product space of \(z=(a,c,\phi)\), consisting of the seed \(a\), first color \(c\) and all subsequent colors \(\phi\). Write \(\mathbb P\) for its law. Reading digit \(c\) acts on the subsequent colors by the [phase permutation](phase_gap.md) \(g_c\), compatible at all finite depths and preserving fair measure. Define
\[
 (Tf)(a,c,\phi)=\frac1q\big(f(c,\phi)+{\bf1}_{a=2}f(c,g_c\phi)\big).
                                                                    \tag{3}
\]
This sends an observable to the sum over the children of one step, normalized by \(q\). It is positive and preserves integrals, hence contracts \(L^1(\mathbb P)\). Its adjoint \(K\) on bounded functions is
\[
       (Ku)(c,\phi)=\tfrac13\big(u(1,c,\phi)+u(2,c,\phi)
                                          +u(2,c,g_c^{-1}\phi)\big).
\]
These identities follow from the fair weights and change of variables on each of the three terms. In particular \(T^j1=M_j\). In interpreting \(T^j f\), the remaining color string at each descendant has been advanced by the descendants preceding it. This is why (3) uses the permutation.

The event \(D=\{H_\infty=\infty\}\) satisfies the exact recursion \(H_\infty=1+T H_\infty\). If \((c,\phi)\in D\) then \((a,c,\phi)\in D\). The shifted event and \(D\) have equal probability, so these events coincide almost surely. Ergodicity of the independent shift gives the zero-one assertion, which survives conditioning on either seed.

## Ratio averages

We give the ratio argument to cover the case \(H_N=o(N)\). Assume henceforth that \(H_\infty=\infty\) almost surely. For every \(f\in L^1(\mathbb P)\),
\[
                \frac{\sum_{j<N}T^j f}{H_N}
                         \longrightarrow E_{\mathbb P} f
                                      \quad\text{almost surely}.     \tag{4}
\]

First, a bounded real function \(u\) with \(Ku=u\) is constant. By Jensen \(v=K(u^2)-u^2\ge0\) and
\[
         \int H_N v\,d\mathbb P
                 =\int(K^N(u^2)-u^2)\,d\mathbb P\le\|u\|_\infty^2.
\]
Hence \(v=0\). In particular \(u\) is unchanged by prepending either digit without the twist. This is invariance under the independent shift, proving the claim. By \(L^1\) duality the span of \(g-Tg\) with bounded \(g\) is dense in the subspace of integral zero. Indeed a bounded annihilator is exactly a solution of \(Ku=u\).

For each such difference the numerator telescopes to \(g-T^N g\). It has absolute value at most \(\|g\|_\infty(1+M_N)\). The nonnegative martingale \(M_N\) converges to a finite limit almost surely, so the ratio tends to zero. Constants give their own value.

Here are details of extension by density. Write \(S_j b=\sum_{i<j}T^i b\), take \(b=|a|-t\) with \(t>0\), and set \(B=\max(0,S_1 b,\ldots,S_n b)\). On \(E=\{B>0\}\), positivity gives \(B\le b+TB\), by using the maximizing index. Since \(B\) vanishes off \(E\), integration and preservation of integrals give \(\int_E b\ge0\). Letting \(n\to\infty\),
\[
          \mathbb P\{\sup_j S_j |a|/H_j>t\}\le \|a\|_1/t
                       \qquad(j\ge1).
\]
Approximate \(f\) by its mean plus the differences just considered. The last inequality applied to the error proves (4).

## Tile averages and the positive loss

For a real function \(b\), bounded by one and depending on the digit and first \(d\) ancestor trits of a mark, let \(U_j(b)\) be its mean over all offsets in the oriented \(j\)-tile, for \(j\ge d\). These trits tell whether the site is a singleton, first child of a double or second child, at successive levels. Let \(\Phi\) be any nonnegative continuous convex function on \([-1,1]\) and put
\[
             f_j=M_j\Phi(U_j(b)),\qquad r_j=T f_{j-1}-f_j
                                                          \quad(j>d).
\]
Splitting the \(j\)-tile at its first integration gives either one or two \((j-1)\)-tiles. The new mean is their average with length weights. Thus \(r_j\ge0\). Since \(T\) preserves integrals, \(\sum_{j>d}\|r_j\|_1\le\|f_d\|_1\). The exact identity
\[
          \sum_{j=d}^{N-1} f_j
              = S_{N-d} f_d-\sum_{i=d+1}^{N-1} S_{N-i} r_i          \tag{5}
\]
follows by iteration.

For fixed \(k\), \(H_{N-k}/H_N\to1\) by boundedness of the convergent \(M_j\) along the path. Use (4) in (5) for any fixed number of terms. The remaining terms divided by \(H_N\) are at most \(S_N(\sum_{i>k}r_i)/H_N\), whose limit is the \(L^1\) tail by (4). Sending \(k\to\infty\) proves
\[
    \lim_N\frac1{H_N}\sum_{j=d}^{N-1} M_j\Phi(U_j(b))
                   = \lim_j E_{\mathbb P}[M_j\Phi(U_j(b))] .       \tag{6}
\]
The countable sum of losses in (5) is why ordinary linear averaging alone would miss the distributional assertion.

Under canonical sampling the oriented type with a specified offset is uniform among the \(2\cdot3^j\) addresses. Thus the expectation on the right of (6) is the expectation of the same convex function of the containing tile average at a canonical mark. The averages converge to \(e[b]\) in component \(e\) by the [increasing tile relations](../background/985.md), or by the two one-sided ergodic averages on intervals containing the mark. Indeed the tile lengths tend to infinity almost surely, by the bound \(m/q^j\) on the chance of length at most \(m\). Hence the right side is \(\int\Phi(e[b])\,d\sigma(e)\).

For finitely many address tests take rational linear combinations scaled to stay bounded by one. A polynomial on \([-1,1]\) is a difference of two continuous convex functions, by adding a large enough multiple of \(1+x^2\) to both sides. One may also add a common constant to ensure nonnegativity. Powers of linear combinations recover all mixed moments, so (6) gives joint weak convergence on every such compact cube. All the needed tests can be taken simultaneously on one event of probability one.

For a length-\(l\) word use its start indicator read within the depth-\(d\) tile, taking zero if the word runs over the edge. The error at any \(j\ge d\), including cyclic starts, is bounded by the \(U_j\) average of the address indicator for the last \(l-1\) offsets of each \(d\)-tile. Its weighted average tends by (6) to a number at most \((l-1)q^{-d}\). The integral of the error under \(\sigma\) has this same bound. Send \(d\to\infty\). Convergence of all joint frequency moments now proves (1), since the cylinder evaluations separate stationary laws and generate a dense algebra of continuous functions. Extension to each fixed seed is again by conditioning.

## A consequence for the digit

Write \(U_j\) for the mean sign \(2x_0-3\) in \(v_j\). With its final orientation hidden the next length multiplier is \(1\pm|U_j|/3\) with equal probability. The square-root inequality
\[
        \tfrac12(\sqrt{1+t}+\sqrt{1-t})\le1-t^2/8
                           \qquad (|t|\le1)
\]
follows by squaring and using concavity twice. Consequently \(\sum_j E[\sqrt{M_j}\,U_j^2]\le72\). Since \(M_j\) is bounded almost surely along each converging path, \(\sum_j M_j U_j^2<\infty\) almost surely. Under divergence of \(H_N\), (6) with the square gives
\[
                        \int(2e[2]-1)^2\,d\sigma(e)=0.
\]
This explains how the same one-path experiment can recover the full component distribution and constrain its digit projection. It gives no unconditional equality of the other projections.

[The size-weighted sampling theorem](tilted_path.md) gives an unconditional one-path result and an approximation rate for growing word lengths. [The fair-window estimates](fair_windows.md) use the clock \(H_N\) to give a rate for the barycenter of (1). [The finite checks](verify_paths.py) cover the three lifts in (3), their normalization and the positive-loss calculation with the squared digit average.
