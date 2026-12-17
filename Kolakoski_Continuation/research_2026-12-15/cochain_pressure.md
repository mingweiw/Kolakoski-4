# Length pressure after arbitrary changes at the cuts

16 December 2026 · Proposed proof for review

Take the phase graphs and edge differences \(\nabla\) of [the variance calculation](phase_coboundaries.md). An edge function is a real weight assigned to each seed and entering list, also called a cochain. All expectations and norms below use **uniform edges** unless specified. Write
\[
   q=3/2,\qquad m_h=L_h/q^h,\qquad d_h=\Delta_h/q^h,\qquad
   S_h(p)=E m_h^p,\qquad
   B_h(p)=\min_f\|m_h-\nabla f\|_p .
\]
At infinity put \(S_h(\infty)^{1/\infty}=\|m_h\|_\infty\) as a convention. The minimizing vertex functions can change with the exponent and the height. We are free to make **signed** errors after the subtraction.

**Theorem 1.** For \(1\le p\le\infty\), \(B_h(p)\) increases weakly from 1 and
\[
           \boxed{\quad \lim_h \frac1h\log B_h(p)
                          =\lim_h\frac1h\log\|m_h\|_p .\quad}        \tag{1}
\]
In particular the [length pressure](length_pressure.md) at finite \(p\ge1\) is unchanged after optimizing over every such subtraction. The same holds for the largest growth rate at \(p=\infty\).

For \(1\le p\le2\), put
\[
             T_h(p)=E\,d_h^2 m_h^{p-2},\qquad
             E_h(p)=\min_f E\,(d_h-\nabla f)^2 m_h^{p-2}.
\]
Thus \(T_h(1),E_h(1)\) are the physical variances \(A_h,C_h\) in the previous note. At \(p=2\) these are ordinary squared norms. All heights start at zero with a one-vertex graph, two loops and \(d_0=\pm1\).

**Theorem 2.** For \(1<p\le2\) one has
\[
             \sup_h S_h(p)<\infty\quad\Longleftrightarrow\quad
                              \sum_{h\ge0} E_h(p)<\infty .           \tag{2}
\]
If \(\Phi(p)=\lim h^{-1}\log S_h(p)>0\), then
\[
            \lim_h h^{-1}\log E_h(p)
             =\lim_h h^{-1}\log T_h(p)=\Phi(p).                    \tag{3}
\]
At \(p=1\), replace \(S_h(p)\) on the left of (2) by \(E m_h\log m_h\). This is the [regularity test](regularity.md). At \(p=2\) one has the additional identities
\[
        S_h(2)=1+\tfrac19\sum_{j<h} T_j(2),\qquad
        B_h(2)^2=1+\tfrac19\sum_{j<h} E_j(2).                      \tag{4}
\]
In particular even a bounded subsequence of corrected second moments implies a bounded sequence of actual second moments.

For an application on the canonical side, **one subsequence with subexponential \(E_h(p)\) for any fixed \(1<p\le2\) suffices for canonical almost sure half-density**. Indeed (3) forces \(\Phi(p)=0\) and convexity gives the right derivative \(J=0\) at 1. For the prescribed word it suffices in addition to have tight full-address multiplicities in the sense of the [half-depth theorem](../entropy/Half_Depth.md). Indeed the mean absolute sign average on a uniform marked tile tends to zero by the canonical conclusion. Each full address with multiplicity at most a fixed cap contributes at most that cap times its canonical weight. The remaining physical mass can be made arbitrarily small by tightness. At most one unfinished tile costs \(2^h/D_h\) uniformly over shorter prefixes. No decay or boundedness at infinite height is inferred from the finite data.

## 1. The normalized operation and its boundary

Let \(M=J_0/q\), where \(J_0\) adds weights over the children of an edge as in [the first calculation](phase_coboundaries.md#1-why-this-is-a-decreasing-upper-bound). The source height determines the map. In particular
\[
 m_{h+k}=M^k m_h,\quad d_{h+k}=M^k d_h,\quad
                   M^k\nabla f=q^{-k}\nabla(f\circ\sigma^k).
\]
For a fair edge of height \(h+k\), first reveal the seed and first \(k-1\) colors so the word at depth \(k\) is known up to complementation. For \(k\ge1\) the remaining orientation is fair. At every individual position of the word the \(h\)-edge is then uniform, since the fresh \(h\) colors have been permuted by the preceding letters. Consequently for \(1\le p\le\infty\)
\[
                  \|M^k u\|_p\le \|m_k\|_p\,\|u\|_p .               \tag{5}
\]
Use Jensen on the average over the \(L_k\) summands after pulling out the common multiplier \(m_k\), or the maximum at infinity. The case \(k=0\) is immediate. Thus the norm is attained on the constant 1, and the limit on the right of (1) exists by submultiplicativity.

For monotonicity of \(B_h\) it matters which bit is omitted. The weight \(m_{h+1}\) ignores the final color of its own list. Thus both \(m_{h+1}\) and \(m_h\) can be read on edges of height \(h\). On this common space, \(m_{h+1}=m_h+d_h/3\). Averaging over the last coordinate of that common space gives \(m_h\), since \(d_h\) changes sign (average over the seed at \(h=0\)). A gradient always projects to the gradient of the averaged potential. This is because the update is compatible with truncation and is a permutation on each two-element fiber. The same observation shows that the infimum for \(m_{h+1}\) is unchanged on dropping its unused final bit. These conditional expectations contract every listed norm. At height zero the mean is 1.

To prove (1) use a mean-zero optimizer at height \(j\). Its gradient has norm at most \(2\|m_j\|_p\), and the oscillation of the potential is at most \(2^{j+1}\|\nabla f\|_1\), by taking a simple path in the connected graph. Thus
\[
            \|m_{j+k}\|_p\le\|m_k\|_p B_j(p)+
                              2^{j+2}q^{-k}\|m_j\|_p .             \tag{6}
\]
Take \(k=4j\). The last term tends to zero since \(\|m_j\|_p\le(2/q)^j\). The left side is at least 1. Divide by \(\|m_k\|_p\) and take logarithms divided by \(j\). The difference of the two scaled log norms tends to the right side of (1), proving the lower bound. The upper bound follows by setting \(f=0\).

## 2. A weighted inequality

For \(p\in[1,2]\) the function \((x,t)\mapsto x^2 t^{p-2}\) is jointly convex on \(t>0\). For instance the determinant of its Hessian is \(2(2-p)(p-1)x^2t^{2p-6}\) and its \(xx\) entry is positive. Apply the same conditional averaging as in (5), now to a pair \(u,m_j\). Homogeneity gives
\[
         E\,(M^k u)^2 m_{j+k}^{p-2}
                   \le S_k(p)\, E\,u^2 m_j^{p-2}.                   \tag{7}
\]
In particular this gives \(T_{j+k}\le S_k T_j\) and \(E_{j+k}\le S_k E_j\), with the common argument \(p\) suppressed.

We need to keep the optimizer at height \(j\) while computing an **uncorrected** quantity at height \(j+k\). There is an absolute \(C\) such that
\[
              \boxed{\quad
             \sqrt{T_{j+k}}\le\sqrt{S_k E_j}
                              +C\,4^j q^{-k/2},\quad j,k\ge0 .\quad} \tag{8}
\]
Indeed \(|d_j|\le m_j\) and \(T_j\le S_j\le (2/q)^{2j}\). By the triangle inequality for the optimizing gradient in its weighted norm, followed by Cauchy–Schwarz,
\[
         \|\nabla f\|_1\le 2\sqrt{T_j}\,(E m_j^{2-p})^{1/2}
                              \le 2(2/q)^j ,
\]
using concavity for the last factor. Its oscillation is then \(O((4/q)^j)\). In the target norm \(m_{j+k}^{p-2}\le q^{j+k}\), because lengths are at least one. The gradient term after lifting costs \(O((4/\sqrt q)^j q^{-k/2})\), proving (8) by (7). These coarse constants make this argument independent of the recursive spectral bound.

## 3. Summability and growth

For \(1<p\le2\) there are constants \(a_p,b_p>0\) with
\[
          a_p T_j\le S_{j+1}-S_j\le b_p T_j .                     \tag{9}
\]
Use \(m_{j+1}=m_j+d_j/3\), pair the signs of \(d_j\), and bound the second derivative of \((1+x)^p\) above and below on \([-1/3,1/3]\). At \(p=1\) use the same calculation for \(m\log m\).

Bounded moments imply summability of the corrected terms by (9). Conversely in (8) take \(j=\lfloor n/10\rfloor\), \(k=n-j\). Since \(4^2<q^9\), this gives
\[
                 T_n\le 2S_n E_{\lfloor n/10\rfloor}+O(\eta^n)
                       \qquad\text{for some }\eta<1 .
\]
For \(p>1\) the successive log increments of \(S_n\) are at most \(b_p T_n/S_n\). This proves the converse since each \(E_j\) is used just ten times. For \(p=1\), \(S_n=1\) in this inequality, giving summability of the entropy increments directly.

Suppose \(\Phi(p)>0\). By (7) and (9),
\[
              S_{2j}\le S_j+b_p j S_j T_j .
\]
Since \(S_{2j}/S_j=\exp(j\Phi(p)+o(j))\) and \(T_j\le S_j\), the asserted limit for \(T_j\) follows. Now take \(k=9j\) in (8). The error tends to zero, while \(T_{10j}\) grows exponentially. Thus \(E_j\ge (1-o(1)) T_{10j}/S_{9j}\), proving (3).

For (4), the martingale differences \(d_j/3\) are orthogonal at the distinct coordinates where they first appear. At height \(h\), the space of gradients splits orthogonally into its corresponding levels too. This follows by projecting a gradient onto each shorter list, as in §1. A shorter gradient extends back by ignoring the extra coordinates, so projection onto the full gradient space acts separately on every difference. The constant is orthogonal to all gradients by bijectivity of the two updates. Squaring the norms therefore gives exactly (4).

## 4. A bound from any one corrected increment

There is a nonasymptotic strengthening of (3). For \(1<p\le2\), set
\[
 b_p=\tfrac12\big((4/3)^p+(2/3)^p\big)-1,\qquad z=e^{\Phi(p)}.
\]
For every \(j\ge0\),
\[
           \boxed{\qquad (z-1)z^j\le b_p E_j(p) .\qquad}             \tag{10}
\]
To see this, first note that this choice of \(b_p\) works in (9). All even coefficients of degree at least two in the binomial expansion of \((1+x)^p\) are nonnegative for this range of \(p\). Divide the symmetrized difference by the square of \(d_j/m_j\) and maximize at absolute value 1.

Now fix \(j\) and \(\epsilon>0\). Square (8), bounding the cross term by \(\epsilon\) times the first square plus \(1/\epsilon\) times the second. Summing (9) gives, with a finite constant independent of \(l\),
\[
 S_{j+l}\le H(j,\epsilon)+(1+\epsilon)b_p E_j\sum_{k<l} S_k .
\]
For any \(y>1\) with \((y-1)y^j>(1+\epsilon)b_p E_j\), induction gives \(S_n\le C y^n\). Indeed take \(C\) large enough for \(n\le j\) and with
\(C(y^j-(1+\epsilon)b_p E_j/(y-1))\ge H(j,\epsilon)\), and sum the geometric series at every later step. Thus \(z\le y\), which proves (10) by letting the slack go to zero. In particular if \(z>1\), the normalized corrected increments \(E_j(p)/z^j\) stay bounded away from zero. No subsequence with even a vanishing polynomial prefactor is possible.

Dividing by \(p-1\) and using the [pressure derivative](length_pressure.md) gives
\[
 J\le \tfrac12\big((4/3)\log(4/3)+(2/3)\log(2/3)\big) C_j .
\]
One can test \(E_j(p)\) with the optimizer for \(p=1\) to justify the limit on the right. In this last case the same inequality follows immediately from the limiting component means and convexity of the corresponding power series in the squared imbalance. The [finite projections](phase_coboundaries.md#4-computing-the-minimum-with-an-error-bound) give \(J<1.54\cdot10^{-8}\) and \(\Phi(2)<3.15\cdot10^{-8}\) at \(j=22\). For the latter use \(b_2=1/9\) and \(\log z\le z-1\). The [stack bounds](mesh.md) on the canonical speed are stronger. The purpose of (10) is that it works at every height with an optimized increment and a known constant.
