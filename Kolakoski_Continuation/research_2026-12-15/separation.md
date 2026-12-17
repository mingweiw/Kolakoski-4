# Extending the range of exact counts

15 December 2026

Use the notation of [the affine counting formula](affine.md). In particular \(q=3/2,\ d_0=\log 2/\log q\), \(t_*=2d_0/(1+d_0)\), \(P(x)\) is the linearly interpolated full smooth complexity, and \(A_j=(B_j+4)/(6q^j)\) is the normalized shifted length of a random strong word in generation \(j\).

Read a row of [the ranges table](data/separation.csv) as \(L,U,J\), dividing the columns **min** and **max** by \(10^4\) and using the **j** column for \(J\). For every integer \(0\le k<J\),
\[
 \boxed{\quad U\le\frac{x+3}{6q^k}\le qL
         \quad\Longrightarrow\quad P(x)=2^{k+2}(x+3)-6\cdot3^{k+1}.\quad}
\]
The sharp continuous maximum in the affine note applies up to \(x=6Lq^J-3\), with equality at \(x+3=6q^i/t_*\) for \(i=0,\ldots,J\).

Using only the height-28 interval estimate, \(L=0.7925,\ U=1.1887\) gives \(J=1740\). The normalized window is narrow, from \(1.1887\) to \(1.18875\). The [example file](data/separation_examples.csv) gives *all digits* of an input and its answer in the last window of each row. The column **stack_h** is zero if no stack information was used.

## The sum over successive rows with padding

Write \(T_j=B_j+4\) and \(\Delta_j=2T_{j+1}-3T_j\). For any completed [stack calculation](growth.md) of height \(h\), write \(\beta,K\) for its improved charge and error. Let \(E_i\) be an upper bound on the magnitude of the discrepancy of one literal \(i\)-tile. Use \(E_0=1\), then the measured [maxima](data/tile_bounds.csv) through 30, and \(E_{i+1}=2E_i\) beyond those. For all \(n\),
\[
      \left|\sum_{i=0}^h\Delta_{n+i}\right|
             \le\beta T_n+K+2\sum_{j=0}^{h-1}(h-j)E_j .           \tag{1}
\]
Indeed the literal expansion of the starting strong word supplies a central portion at each step. Its sum of discrepancies satisfies the original estimate with \(\beta B_n+K\). Each subsequent step adds two new letters and each contributes exactly its own literal descendants thereafter. A letter of age \(j\) arises twice per eligible birth step. Summing over all steps gives the last term of (1).

For an interval estimate \(Q|\Delta|\le B+C\), valid on all smooth intervals, use
\[
 aT_j-b_0\le T_{j+1}\le bT_j+b_0,\qquad
 a=q-\frac1{2Q},\quad b=q+\frac1{2Q},\quad b_0=\frac{C-4}{2Q}.
\]
The input \(Q=8192\) suffices here. Since the left side of (1) telescopes to
\[
 \left|2T_{n+h+1}-\sum_{i=1}^h T_{n+i}-3T_n\right|,
\]
[the comparison of linear forms](growth.md) applies with \(T\) in place of the literal lengths. Specifically take \(j_0=30,\ H=30+h\). Find \(m_H,M'_H\) by the integer interval recurrence beginning with the measured support at generation 30. The constants \(A_\pm,B_\pm,D_\pm,z_\pm\) are those in (4)–(5) of the comparison proof, using the above \(a,b,b_0\). In its final estimate (5) replace \(K\) by the entire additive term on the right of (1). Divide by \(6q^{H+i}\). This gives a lower and an upper initial ratio to multiply repeatedly by \(z_-/q\) and \(z_+/q\) respectively.

[separation.py](separation.py) rounds those bounds outwards on a grid of spacing \(10^{-24}\) at each step. Independently propagate the scalar interval bounds, and intersect them with these two bounds whenever available. Starting from the support through generation 30, the code checks \(L\le A_j\le U\) at every generation through \(J\). Both windows satisfy \(U<q/t_*<qL\). This proves the affine counts by the cut identity.

## The sharp continuous maximum

Here the extra task is to exclude a maximum within one of the ranges occupied by the strong lengths. For each \(j\ge30\) let \(u_j\) be the upper bound on \(A_j\) just obtained. The absolute change at the next step is bounded by
\[
 d_j=\min_{Q,C}\frac{u_j+(C-4)/(6q^j)}{3Q}.
\]
The check rounds the decaying error upwards, then \(d_j\) upwards, then each \(d_j^2\) upwards in units \(10^{-18}\). The **variance** column gives a bound on \(\sum_{j=30}^{J-1}d_j^2\) in those units. Only rows with that sum at most \(w=0.000025\) are used. Adding the measured earlier variance gives \(E(A_j-1)^2\le0.00234\) throughout.

For \(Z=A_j-A_{30}\), \(30\le j\le J\), and each positive integer \(p\),
\[
                    E Z^{2p}\le (2p-1)!!\,w^p .                 \tag{2}
\]
Conditionally the next difference is a fair sign times a known magnitude at most \(d_j\). Expand the next even moment by the binomial theorem. All odd powers of the new difference cancel. Bound the even moments of that difference by those of an independent centered Gaussian of variance \(d_j^2\), which are at least the corresponding powers of \(d_j\). Induction on time simultaneously for all even moments proves (2) by addition of Gaussian variances.

In formula (6) in the affine note use the numerator \(3y-2+E|y-A_j|\). The variance bound gives the earlier square-root majorant. At each \(y\) at positive distance \(d\) from \([0.87,1.107]\), there is also the bound
\[
  E|y-A_j|\le |y-1|+
         2\min_{1\le p\le10}
         \frac{(2p-1)^{2p-1}(2p-1)!!\, w^p}
              {(2p)^{2p}d^{2p-1}} .                              \tag{3}
\]
In fact the excess is twice a one-sided hinge expectation. The hinge is at most \((|Z|-d)_+\), and maximizing \((z-d)/z^{2p}\) over \(z\ge d\) supplies the factor. For \(j<30\) the excess is zero outside that interval.

On \(0.8\le y\le1.18\), the same 190 chord tests as in the earlier proof, with these improved bounds, give a minimum margin greater than \(0.0000877\). In the outer pieces \(L\le y\le0.8\) and \(1.18\le y\le U\), (3) bounds the excess by \(10^{-15}\) uniformly. Without this excess the normalized expression, after multiplication by \(6^{d_0}\), equals \(t^{d_0}(2-t)\) for \(t=1/y\) on the left and \(t=q/y\) on the right. Its largest values there occur at \(y=L\) and \(y=U\), respectively, by the sign of the derivative. In each case the log of that value is positive and at least \(10^{-11}\) below the log of \(t_*^{d_0}(2-t_*)\), by rational comparison. The absolute margin thus exceeds \(10^{-11}\). The extra term is at most \(10^{-15}/L^3\), which preserves strict inequality. This proves the stated sharp maximum. The extent of these windows is certified only up to the listed cutoffs.

With the 33-level stack and the height-28 scalar input the calculation extends \(L=0.8,\ U=1.18\) through \(J=5905\) and \(L=0.7925,\ U=1.1887\) through \(J=6611\). In the last of the latter windows the [example](data/separation_examples.csv) takes an input of 1,165 digits to an exact count of 3,155 digits.
