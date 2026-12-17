# Growth bounds from consecutive rows

15 December 2026

The [fixed charge search](fixed_cost.md) controls the **sum** of the discrepancies at several successive integrations. Its application to disjoint intervals of the classical word gives one frequency estimate. Here we use it on **overlapping strings of successive integrations** to bound the long-term length growth of every seed-2 tile, even on a prescribed sequence of entering colors. This includes the growth of all iterated prefix sums of the fixed word. The two growth endpoints need not be symmetric about \(3/2\).

## An integer improvement

Let \(h,Q,T,M,\ell\) be the decoding height, score scale, toll, greatest charge and longest surviving driver from a completed whole-stack search. Set
\[
 \beta=\max_{1\le j\le\ell+1}\frac{\lfloor jT/Q\rfloor}{j},
 \qquad K=M/Q+\ell(T/Q-\beta).
\]
For a smooth driver segment \(v\) with arbitrary entering colors, let \(Z(v)\) be the sum of its signed discrepancies at heights \(0,\ldots,h\). Then
\[
                         |Z(v)|\le\beta |v|+K.                    \tag{1}
\]
Indeed for either fixed sign, whenever a shortest nonpositive-charge prefix is deleted, its length \(j\) is at most \(\ell+1\), since the previous prefix survived. Its signed sum is an integer at most \(\lfloor jT/Q\rfloor\). The final undeleted portion has length at most \(\ell\), giving (1). The same improvement applies to the final-row search with its own parameters.

## Two roots

Let \(L_i\) be the length after \(i\) integrations of a digit 2 with any colors. Each discrepancy is \(2L_{i+1}-3L_i\). We may apply (1) from **every** row \(n\). The row is realized at the start of a smooth hierarchy by taking the first 2 of the fixed word and integrating the whole word with the indicated colors. Thus
\[
 \left|2L_{n+h+1}-\sum_{i=1}^h L_{n+i}-3L_n\right|
                   \le\beta L_n+K .                               \tag{2}
\]
Write \(q=3/2\) and \(p(z)=(2z-3)\sum_{i=0}^h z^i\). On a neighborhood of \(q\), \(p\) increases. Indeed the derivative divided by the geometric sum is at least \(2-|2z-3|h/z\). Use rational values \(z_-,z_+\) just outside the two roots of
\[
                 p(z_-)=-\beta,\qquad p(z_+)=\beta.
\]
More precisely require \(1<z_-<q<z_+\) and \(p(z_-)\le-\beta,\ p(z_+)\ge\beta\). The [integer and rational check](growth.py) verifies this with the adjacent grid points on the other sides of the roots as well.

**Conclusion for the checked parameters.** With the positive constants \(l,u\) in [the table](data/growth.csv), for every choice of colors,
\[
                  \boxed{\quad l z_-^j\le L_j\le u z_+^j
                                    \quad(j\ge0).\quad}            \tag{3}
\]
For example, using only the height-12 input searches and dictionary,
\[
 0.364491\,(1.498760014623761)^j\le L_j
         \le2.171154\,(1.501219683795701)^j .
\]
In this instance \(\beta=20/21<381/400\). The sign of the coefficient \(3-\beta\) in the lower recurrence would become problematic at higher charges if one simply tried induction on lengths. We give an explicit comparison that also handles negative coefficients.

The [height-33 stack](fixed_cost.md) has \(\beta=18239/301\) and \(K<5484\). Combining it with the height-28 interval input and using \(H=61\) gives the stronger uniform result
\[
 \boxed{\,0.492049\,(1.499984389662743)^j\ \le L_j
             \le 2.058023\,(1.500015600271525)^j .\,}
\]
The same exponential rates apply to arbitrary long chains of actual prefix ratios, as detailed below. They also give the bounds on the [extreme eigenmeans](eigenlaws.md).

## Comparing the linear forms to lengths

For each of \(z=z_-,z_+\) form
\[
 c_0=2,\quad c_k=z c_{k-1}-1\ (1\le k\le h),\qquad
 V_n(z)=\sum_{k=0}^{h} c_k L_{n+h-k}.
\]
The coefficients are in reverse order, so \(c_0\) multiplies the last length. We have \(z c_h-3=p(z)\). Subtracting \(zV_n\) from \(V_{n+1}\) gives exactly the expression inside absolute values in (2) minus \(p(z)L_n\). Hence
\[
     V_{n+1}(z_-)\ge z_- V_n(z_-)-K,\qquad
     V_{n+1}(z_+)\le z_+ V_n(z_+)+K .                             \tag{4}
\]

For explicit constants use a previously checked [length-based search](smooth_bound.md) at height \(j_0\le h\), with scale \(Q_0\) and peak \(M_0\). At \(j\ge j_0\) our word is a concatenation of **complete** \(j_0\)-tiles. Thus
\[
 aL_j-b_0\le L_{j+1}\le bL_j+b_0,\qquad
 a=q-\frac1{2Q_0},\quad b=q+\frac1{2Q_0},\quad b_0=\frac{M_0}{2Q_0}.
\]
Consequently, for \(n\ge j_0,\ 0\le k\le h\), \(L_{n+h-k}\) lies between \(b^{-k}L_{n+h}-b_0/(a-1)\) and \(a^{-k}L_{n+h}+b_0/(a-1)\). With \(c_k^+=\max(c_k,0)\), \(c_k^-=\max(-c_k,0)\), put
\[
 \begin{split}
 A_z&=\sum_{k=0}^h(c_k^+ b^{-k}-c_k^- a^{-k}),\\
 B_z&=\sum_{k=0}^h(c_k^+ a^{-k}-c_k^- b^{-k}),\\
 D_z&=\frac{b_0}{a-1}\sum_{k=0}^h|c_k|.
 \end{split}
\]
The comparisons imply
\[
           A_z L_{n+h}-D_z\le V_n(z)\le B_z L_{n+h}+D_z .
\]
The verifier tests \(0<A_z\le B_z\) at each endpoint. This check allows some \(c_k<0\).

Set \(H=j_0+h\). Bound \(L_j\) for \(0\le j\le H\) between \(m_j\) and \(M_j'\) using the [enumerated extrema](data/phase_certificate.csv) and then the previous two-sided recurrence with integer rounding. Iterating (4) gives for every \(i\ge0\)
\[
 \begin{split}
 L_{H+i}&\ge
  z_-^i\frac{A_-m_H-2D_- -K/(z_--1)}{B_-},\\
 L_{H+i}&\le
  z_+^i\frac{B_+M_H'+2D_+ +K/(z_+-1)}{A_+}.
 \end{split}                                                       \tag{5}
\]
Here a subscript sign means evaluating at the corresponding \(z\). The first numerator is checked to be positive. Combine (5) with the earlier lengths by taking the minimum of the lower prefactors after dividing by \(z_-^j\) and the maximum of the upper ones after dividing by \(z_+^j\). Round outward. This proves (3).

## Consequences

* For the [seed-2 moment limit](complexity.md), every secant slope of \(\Psi\) lies between \(\log z_-\) and \(\log z_+\). Compare the two powers of the **same** length in (3), then take the logarithmic limits. This also bounds the jump of the derivative at the singleton transition and the range of the small-length deviation law there.
* A seed 1 has length no larger than the seed 2 with the same colors, by the prefix property. The lower estimate can fail for an indefinitely delayed singleton. For a word of length \(n\) containing at least \(cn\) twos, its length after \(j\) integrations lies between \(cn l z_-^j\) and \(n u z_+^j\), by adding the individual lengths with their actual phases.
* In particular let \(S(n)=\sum_{i<n}W_i\) with \(W=221121\ldots\). Every nonempty prefix has at least \(n/3\) twos by grouping triples after the leading \(n\bmod3\) twos. Thus \(l z_-^j/3\le S^j(n)/n\le u z_+^j\) uniformly in \(n\ge1\). If the ordinary digit mean exists it is between \(z_-\) and \(z_+\), by taking geometric means of the successive prefix ratios. Even without that assumption all long chains of these ratios have geometric growth in this interval up to vanishing errors. The [disjoint-interval calculation](stack_bound.md) addresses individual prefix ratios separately.
