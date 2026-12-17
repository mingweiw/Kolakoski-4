# An explicit polynomial upper bound on every length

15 December 2026

For the full smooth language, the height-28 interval calculation and the first 31 generations of the strong-word tree give
\[
 \boxed{\qquad
    P(n)\le0.051635\,(n+3)^{2.709511300808535}\qquad(n\ge1).
 \qquad}                                                         \tag{1}
\]
The bound holds also for real \(n\ge1\) with linear interpolation. There is no constant hidden in an asymptotic term. For comparison the [lower estimate](dilation.md) is
\[
    P(n)\ge0.04855773274036270\,(n+3)^\gamma
                 \quad(n\ge10^6),\qquad
            \gamma=\log 3/\log(3/2)=2.70951129135\ldots .
\]
The upper exponent exceeds the lower one. A constant-factor bound at that lower exponent would be stronger and remains open in this work.

## Proof using the cut lengths

Write \(q=3/2,\ d_0=\gamma-1,\ X=n+3\). Use \(T=B+4\) for the shifted strong length on the tree of orientation pairs as in [the affine formula](affine.md). For a vertex \(v\), the two children have shifted lengths \(qT(1\pm z)\) with \(z=|\Delta|/(3T)\). At any \(u>0\), [the exact cut identity](affine.md) gives
\[
 \begin{aligned}
  P(n)/X^{1+u}
    &=\sum_{v\in\mathcal C(X)} T_v^{-u}
                 (T_v/X)^u(2-T_v/X)\\
    &\le H_u\sum_{v\in\mathcal C(X)} T_v^{-u},\qquad
      H_u=\left(\frac{2u}{1+u}\right)^u\frac{2}{1+u}.
 \end{aligned}                                                   \tag{2}
\]
The maximum follows by differentiation. Replacing a vertex by its two children multiplies its contribution to the **last sum** by
\[
       2 q^{-u} M_u(z),\qquad
 M_u(z)=\tfrac12((1-z)^{-u}+(1+z)^{-u}).
\]

Let \(Q|\Delta|\le B+C\) be a complete smooth-interval estimate. Take \(r=1/(3Q)\) and the rational exponent \(u\) specified by (1) less one. Then \(d_0<u<2\) and
\[
       u\log q-\log2\ge B_u(r),\qquad
 B_u(y)=\tfrac12u(u+1)y^2+\frac{y^4(5-3y^2)}{(1-y^2)^2}.
\]
This is the check already used in [the complexity proof](complexity.md). For \(0\le y<1\), \(\log M_u(y)\le B_u(y)\) by bounding the even coefficients starting at degree four by their values at \(u=2\).

From generation 30 on, let \(z_j\) be an upper bound on \(z\) for every vertex at that generation,
\[
       z_j=\frac{\ell_j+C-4}{3Q\ell_j}
\]
using the [integer lower recurrence](affine.md) for its minimum shifted length. If multiple interval bounds are available take the minimum here and the largest \(Q\) in \(r\). We have \(z_j\ge r\). Consequently every replacement at generation \(j\ge30\) costs a multiplicative factor at most \(\exp(B_u(z_j)-B_u(r))\). Put
\[
              E=\sum_{j\ge30}(B_u(z_j)-B_u(r)).
\]
For the estimate on this sum the chosen upper bounds from generation 80 onward may use just the last interval estimate and \(\ell_{80}(4/3)^{j-80}\) for the minimum. Indeed \(T'\ge(4/3)T\) by grouping digits in triples. Since \(B_u'(y)\le1\) on \(0\le y\le1/10\) for \(u\le2\), the tail from 80 costs at most \(4(C-4)/(3Q\ell_{80})\). For the derivative bound replace each coefficient by its value at \(u=2\) and differentiate the resulting rational expression. In particular \(M_2'(1/10)<1\).

It follows by backward induction on any finite cut below a generation-30 vertex that the sum of \(T^{-u}\) over its stopped descendants is at most \(e^E\) times its \(T^{-u}\). At vertices where the cut stops earlier, \(T^{-u}\le T^{-d_0}\). Continuing at exponent \(d_0\) up to generation 30 never decreases the sum because \(2q^{-d_0}=1\) and \(M_{d_0}(z)\ge1\). The descendants of distinct earlier cut vertices are disjoint. Thus (2) is at most
\[
         H_u\,e^E\, S,\qquad S=\sum_{v\text{ at }30}T_v^{-d_0}.
                                                                    \tag{3}
\]

## The finite upper bounds on (3)

For the input \(Q=8192,\ C=25\,151\,710\) we obtain
\[
 H_u\le1.09854661,\qquad E\le 0.000004934291663697,\qquad
 S\le0.047002756120147411 .
\]
Using \(e^E\le1/(1-E)\) gives the coefficient \(0.051634973178463\) rounded up in (3), proving (1).

For \(S\), write \(Y=1-T_{30}/(6q^{30})\) at a uniform member of that generation. Then \(S=6^{-d_0}E[(1-Y)^{-d_0}]\), where \(E[\cdot]\) here denotes expectation. The [histogram](data/strong_hist.csv.gz) gives all moments of \(Y\) through degree 12 exactly using a common denominator at each degree. Also \(|Y|\le13/100\). Use the binomial series, with lower or upper rational order bounds for each coefficient according to the sign of that moment. The absolute contribution after order \(m=12\) is bounded by
\[
       \sum_{i>m}(i+1)b^i=b^{m+1}\frac{m+2-(m+1)b}{(1-b)^2},
                   \qquad b=13/100 .
\]
The coefficient comparison again uses \(d_0<2\). [universal.py](universal.py) checks these bounds and all logarithmic comparisons by rational arithmetic. Its [results](data/universal.csv) include the outward rounding. The ceiling error in the unbounded sum is applied only at generations 30 through 79 and once on the bound for the entire remaining tail.
