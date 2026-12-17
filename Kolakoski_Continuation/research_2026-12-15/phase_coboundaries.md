# Subtracting boundary terms before estimating digit variance

16 December 2026 · Proposed proof for review

Let \(q=3/2,\ D_h=2\cdot3^h\), and let \(\Delta(w)\) be the number of twos minus the number of ones. On all \(2^{h+1}\) oriented \(h\)-tiles use the directed graph with \(2^h\) vertices
\[
             e=(a,v):\qquad v\longrightarrow v g_a .
\]
Here \(a\) is the seed digit and \(v\) the entering colors in order from top to bottom. The exit colors are \(v g_a\). Use \(L_e,\Delta_e\) for the output length and discrepancy. For a real function on phase vertices put \(\nabla f(e)=f(v)-f(vg_a)\). This is the boundary term, also called a coboundary. Define
\[
     A_h=\frac1{D_h}\sum_e\frac{\Delta_e^2}{L_e},\qquad
     C_h=\frac1{D_h}\min_f\sum_e\frac{(\Delta_e-\nabla f(e))^2}{L_e}.       \tag{1}
\]
The letter \(C_h\) here denotes a scalar. The graph walk in [the gap proof](phase_transfer.md) is a different operator. Put \(C_0=A_0=1\).

The term subtracted in (1) cancels across **any** succession of tiles with consistent phases. The next result shows what can be read from the smaller scalar.

**Theorem 1.** The corrected variances \(C_h\) decrease, and
\[
 \begin{aligned}
  0&\le C_h\le A_h,\\
  \sqrt{A_{h+\lceil h/2\rceil}}&
       \le \sqrt{C_h}+O\big((15/16)^{h/2}\sqrt{A_h}\big).              \tag{2}
 \end{aligned}
\]
In particular the limits agree, and are zero precisely for canonical almost sure digit half-density. The two series \(\sum C_h,\sum A_h\) converge or diverge together. Convergence is equivalent to [regularity of the length martingale](regularity.md). Polynomial decay at any given rate and existence of some exponential decay likewise transfer in either direction.

**Theorem 2.** In the prescribed \(W=221121\ldots\), let \(n_h(x)\) count all copies of the \(h\)-address of site \(x\) among the \(D_N\) sites starting at zero, including that site. Put
\[
       G_{N,h}=\frac{D_h}{D_N}\,\mathbb E_{x<D_N}n_h(x)
                         \qquad(1\le h\le N).
\]
For every such \(N,h\),
\[
 \boxed{\quad
       \max_{0\le l\le D_N}\frac{|\Delta(W[0:l])|}{D_N}
        \ \le\ \sqrt{C_h G_{N,h}}+
                 O\big(3^{h-N}(0.84)^h\big).\quad}                    \tag{3}
\]
It therefore suffices that \(C_hG_{N,h}\to0\) for one choice of \(h=h(N)\) in each large prefix. In particular one may use the [global census](censuses.md) at \(h=N\). No rate for the corrected variances or multiplicities as \(N\to\infty\) has been established here.

## 1. Why this is a decreasing upper bound

For functions \(u\) of \(h\)-edges define
\[
              \|u\|_{h,*}^2=D_h^{-1}\sum_e u(e)^2/L_e .
\]
Write \(J u\) for the function on \((h+1)\)-edges formed by summing \(u\) over their one or two children. Then \(J\Delta=\Delta\) at the next height and
\[
                 J\nabla f=\nabla(f\circ\sigma),
\]
where \(\sigma\) drops the first phase symbol. Indeed child vertices meet, and the first and final phases of their path are the tails of the original endpoints. By Cauchy–Schwarz with the lengths, \(\|Ju\|_{h+1,*}\le\|u\|_{h,*}\). Each \(h\)-edge is counted exactly three times among all children. It occurs as first child for either seed and as second child once, since the update through a fixed digit permutes the phase lists. This proves monotonicity and \(C_h\le A_h\).

For the canonical physical law, \(A_h\) is the mean square of the digit-sign average on the containing \(h\)-tile. Its length tends to infinity almost surely by the estimate \(P\{L\le K\}\le K q^{-h}\) for each \(K\), counting offsets. By the two-sided ergodic theorem, averages over growing intervals containing the origin converge to the component mean, with no requirement on the relative lengths of the two sides. Thus \(A_\infty\) is the mean square of the component imbalance. The convergence of \(C_h\) to that same number also follows directly by lifting any fixed optimizer to higher levels. Its contribution telescopes to a bounded difference of endpoint values. The contribution to the squared norm tends to zero since \(\sum_e 1/L_e\le2^{h+1}\).

The same argument computes the limiting mean square for any fixed function of a digit and finitely many trits. Begin at that depth, using the sum of the function over all offsets as the edge label in place of \(\Delta_e\). In particular canonical horizontal ergodicity is equivalent to zero limit for every centered indicator in this countable family, since the marked addresses generate the row almost surely.

## 2. A quantitative cost for the endpoints

Use
\[
           a=q-1/480=719/480,\qquad b=q+1/480=721/480,\qquad R=7/5 .
\]
The [height-12 interval estimate](smooth_bound.md) implies \(L_e\ll b^h\) uniformly. For a seed 2 it also gives \(L_e\gg a^h\). To see the latter, first grow beyond any fixed threshold uniformly. A 2 produces two equal letters, then a word containing both digits. From length three the absence of triples ensures growth by at least \(\lfloor L/3\rfloor\) at length \(L\). Once the word is sufficiently long, iterate \(L'\ge aL-O(1)\) from a length larger than twice the geometric sum of the rescaled errors. These estimates apply to the finite tiles since they occur with positive mass under canonical marking. For a seed 1, waiting until the first 2 costs a geometric delay under independent fair colors. In particular for the length \(L_k\) after \(k\) integrations with fair seed and colors,
\[
                      E(1/L_k)\ll a^{-k},\qquad P(L_k=1)=2^{-k}.
\]

Let \(f_h\) be the mean-zero optimizer in (1). Use uniform probability in the norms on vertices and edges unless marked by the star. The squared norm on vertices satisfies
\[
              \|f_h\|_2^2\ll R^h\|\nabla f_h\|_2^2
                        \ll R^h q^h b^h A_h.                       \tag{4}
\]
Indeed the ordinary squared gradient norm on edges is twice the energy of the symmetric graph walk. Use (8) in [the recursive inequality](phase_transfer.md) with \(k=h\). The second bound follows by orthogonal projection in the starred norm and the maximum length. At \(h\ge1\) the optimizer is odd under flipping the last bit, since this preserves the lengths, negates the discrepancies and commutes with the updates. Mean-zero uniqueness follows from connectedness.

Consider \(k\) further levels above the \(h\)-tiles, using a fair \((h+k)\)-edge. Its top \(k\) expansions produce a word \(w\) of length \(L_k\), followed by independent fair remaining phase \(\psi\) of height \(h\). The lifted gradient is \(f_h(\psi)-f_h(\psi g_w)\). Conditional on \(w\), its unweighted second moment is at most \(4\|f_h\|_2^2\). If \(L_k\ge2\) and \(w\) contains a 2, at least one quarter of its letters are 2 by absence of triples. Hence the whole output has length \(\gg L_k a^h\).

There is one more short exception besides \(L_k=1\), namely \(w=11\). The probability of \(L_k\le2\) is \(O(2^{-k})\). Indeed at length two, the only way to stay at length two is to integrate \(11\), producing two unequal letters, so at most two successive lengths can equal two. For these exceptions use Cauchy–Schwarz separately over the one or two \(h\)-tiles as in §1. At each child the remaining phase is uniform for the fixed seed there, so the expectation of \((\nabla f_h)^2/L\) is at most \(2q^h A_h\). Consequently
\[
 \|J^k\nabla f_h\|_{h+k,*}^2
       \ll \big((R b/a)^h(q a)^{-k}+3^{-k}\big) A_h .               \tag{5}
\]
Take \(k=\lceil h/2\rceil\) and use \(R b/a<(15/16)\sqrt{qa}\). Applying the triangle inequality to the lifted residual and the gradient proves (2). The series and decay claims follow by monotonicity and the bounded gaps between the tested indices.

## 3. A single prefix calculation

Keep the complete \(h\)-tiles in \(W[0:l]\). Their counts \(c_e\) satisfy
\[
               \sum_e L_e c_e^2 \le \sum_{x<D_N} n_h(x)
\]
since each offset of a type is a separate address. Cauchy–Schwarz against the residual in (1) gives the first term in (3). The gradient sums to a difference of endpoint values. By (4) its absolute value is at most
\[
                 2\|f_h\|_\infty\ll
                   (2 R q b)^{h/2}\sqrt{A_h}.
\]
One unfinished tile costs \(O(b^h)\). Both errors give the asserted bound since \(\sqrt{2Rqb}/3<0.84\) and \(b/3<0.84\). The maximum over \(l\) permits choosing the least \(N\) with \(l\le D_N\) to get an ordinary limit. The initial 1 of \(K\) does not affect the conclusion.

One can retain more information by replacing \(G_{N,h}\) in (3) with
\[
   \frac{D_h}{2D_N^2}\max_{l\le D_N}\sum_{\{e,\bar e\}}
              L_e\big(c_e(l)-c_{\bar e}(l)\big)^2 ,
\]
where the sum is over unordered complementary pairs and the counts use complete tiles up to \(l\). This is the squared norm of the odd projection of the count vector with the indicated normalization. The residual is odd, so the same proof works.

## 4. Computing the minimum with an error bound

The [projection table](data/phase_projection.csv) includes a second problem in which each denominator \(L_e\) in (1) is replaced by 1 and \(D_h\) by \(2^{h+1}q^{2h}\). The resulting uncorrected and corrected norms squared are \(T_h(2),E_h(2)\) in [the pressure calculation](cochain_pressure.md). Values below are rounded to a multiple of \(10^{-14}\).

| \(h\) | \(A_h\) | \(C_h\) | \(T_h(2)\) | \(E_h(2)\) |
|---:|---:|---:|---:|---:|
| 5 | 0.04359024605938 | 0.00124803913791 | 0.03414113702180 | 0.00123080773767 |
| 10 | 0.00130794082358 | 0.00005583826951 | 0.00098236071006 | 0.00005684555725 |
| 15 | 0.00005656823510 | 0.00000503555789 | 0.00004695033830 | 0.00000524597092 |
| 20 | 0.00000426798606 | 0.00000061345242 | 0.00000401633504 | 0.00000064082695 |
| 22 | 0.00000173182860 | 0.00000027049054 | 0.00000167452922 | 0.00000028271027 |

The fractional saving becomes smaller over the last part of this range. There is no extrapolation of the ratios.

Keep one representative with last color 1 for each pair of vertices. Let \(n=2^{h-1}\). The signed incidence matrix \(B\) on the \(2n\) outgoing edges at these vertices takes a potential to its value at the source minus its signed value at the target representative. The target sign is negative if the actual target ends in 2. Thus \(B\) implements gradients of odd functions. Let \(W\) now denote the diagonal matrix of \(1/L_e\), or the identity in the second problem, and \(m\) the largest reciprocal of its entries. We have
\[
 B^\top W B\ge (4/(d m)) I,\qquad d=130((7/5)^h-1),
\]
because \(B^\top B\) is four times the odd walk Laplacian and the [recursive bound](phase_transfer.md) gives gap at least \(1/d\).

The [program](phase_projection.cpp) uses conjugate gradients with diagonal preconditioning solely to propose an integer vector \(a\) in units \(1/u\) with \(u=2^{40}\). Set \(r=u\Delta-Ba\) and compute
\[
     V=\sum_e\lfloor W_{ee} r_e^2\rfloor,\qquad
     t=B^\top \operatorname{trunc}(Wr),\qquad
     H=\sum_v (|t_v|+s)^2 .
\]
Here truncation is toward zero, and \(s=4\) in the weighted problem because there are four incidences at each vertex. In the unweighted problem \(s=0\). In particular \(H\ge\|B^\top Wr\|^2\) in counting measure. By completing the square the minimum over real \(x\) of
\((u\Delta-Bx)^\top W(u\Delta-Bx)\) lies in
\[
          [V-dmH/4,\ V+2n]
\]
with \(V\) itself an upper bound in the unweighted case. Divide by \(u^2\,3^h\) or \(u^2\,2^h q^{2h}\), respectively. All sums of squares use unsigned 128-bit integers. Each of at most \(2^{22}\) terms is checked below \(2^{104}\) before accumulation.

Run the program with argument 22 and pipe its output to `python3 -B verify_cochains.py --raw - --extended`. The [checker](verify_cochains.py) uses rational arithmetic on the bounds and requires both endpoints to round to the same stored value. It also solves both problems independently by rational elimination with literal run decoding through height 7. Without the pipe the checker tests the saved table against the small problems, uncorrected variances, second moments and monotonicity. Regenerating the large residuals needs the program.
