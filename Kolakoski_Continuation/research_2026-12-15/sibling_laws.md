# A cost of losing both children in the same sign test

17 December 2026 · Proposed proof for review

Let \(\mu\) be a probability on bilateral smooth rows invariant under horizontal shift and fixed under [run differentiation at a typical start](eigenlaws.md). Write \(r\) for the mean digit, \(q=3/2\). Assume
\[
         \delta=|r-q|>0,\qquad \sigma=\operatorname{sign}(r-q).
\]
Write \(A_j=E_\mu|m(T_j)-r|\) for the expected absolute deviation of the average on the **entire** height-\(j\) tile enclosing a typical physical site. No ergodicity, independence or summability is assumed.

**Theorem.** Fix \(0\le\theta<\delta\) and integers \(h\ge t\ge16\). Start from \(22\) with a cut in the middle, and use arbitrary entering colors as in the [sibling test](sibling_signs.md). If no expansion keeps the two separate means on side \(\sigma\) at distance **strictly greater than \(\theta\)** from \(q\) at all heights \(t,\ldots,h\), then
\[
       \boxed{\displaystyle
       \sum_{i=\max(1,\lfloor t/32\rfloor)}^h A_i
                   \ \ge\ \frac{\delta-\theta}{26}.}                \tag{1}
\]

In particular take \(\theta=0\) and write \(F_\sigma(t)\) for the first impossible height in the search. The [finite table](data/sibling_signs.csv) allows \(t=24,\ h=46\) on either side. The main use of (1) would be at **unbounded** \(t\).

* If \(\sum A_j<\infty\), then \(F_\sigma(t)=\infty\) for all sufficiently large \(t\). The same conclusion holds with any fixed margin \(\theta<\delta\).
* If \(A_j=o(1/j)\), then \(F_\sigma(t)/t\to\infty\). More quantitatively, \(F_\sigma(t)\le Ct\) infinitely often for some fixed \(C\ge1\) forces \(\limsup jA_j\ge\delta/(26\log(32C))\).
* If \(A_j=o(1/(j\log j))\), then \(F_\sigma(t)/t^p\to\infty\) for every fixed \(p>0\).

Indeed sum the indicated bounds in (1), using \(\sum_{i=u}^h i^{-1}=\log(h/u)+O(1/u)\) and its integral analogue for \(1/(i\log i)\). For the last statement one can take \(h\) any fixed power larger than \(p\). The [ordinary block test](greedy_keys.md#1-an-ordinary-block-test) transfers corresponding assumptions on \(e(2^j)\) to the \(A_j\), with a constant change of scale.

A [sharper calculation](sibling_cost.md) uses four weights to replace 26 by 5 in (1). It also gives a bound starting at half the first tested height, and, under \(jA_j\to0\), one starting at the first tested height itself.

## 1. Counting descendants

Use the joint top-key law \(\pi\) of [the key construction](greedy_keys.md#2-one-joint-law-on-infinite-keys). Only its finite distributions will be needed. A key \(k=(a,i_1,i_2,\ldots)\) starts with the top digit \(a\) and lists successive starting colors. Let \(L_j(k)\) be the length of the resulting word \(v_j(k)\) and \(M_j=L_j/r^j\), so \(E_\pi M_j=1\). Denote by \(\mathcal C(k)\) its list of \(a\) children with future colors. In particular, for a key beginning \(22\), these are two adjacent 2s. Their joint expansion has the entering colors \(i_2,i_3,\ldots\) and the correct internal phase change. The [child formula](finite_keys.md#1-the-finite-state-question-is-exact) gives them directly.

For every nonnegative measurable \(f\),
\[
     E_\pi\sum_{c\in\mathcal C(k)} f(c)=r E_\pi f,\qquad
     \sum_{c\in\mathcal C(k)}M_j(c)=rM_{j+1}(k).                    \tag{2}
\]
For \(f\) depending on the first \(j\) colors, count the \(j\)-tiles inside each \((j+1)\)-tile at parent cuts in a bottom row. Every \(j\)-tile is counted once. The intensities of the two cut sets are \(r^{-j}\) and \(r^{-j-1}\), respectively. This proves the first identity on cylinders and hence in general. The second is additivity of length. Repetitions in a list always count with multiplicity.

We have
\[
    E_\pi M_i(m(v_i)-r)=0,\qquad
    E_\pi M_i|m(v_i)-r|=A_i,\qquad
    M_{i+1}-M_i=M_i(m(v_i)-r)/r .                                  \tag{3}
\]
In particular either sign of the first integrand contributes \(A_i/2\) in absolute value.

For the numerical margin below use the finite [height-12 stack bound](stack_bound.md), giving \(1199/800\le r\le1201/800\). Apply that bound to \(m\) consecutive top digits. By (2) and (3) and top shift invariance, the expected lengths of the corresponding words are \(mr^i\) and their expected signed digit excesses are \((2r-3)mr^i\). Thus
\[
       |2r-3|m\sum_{i=0}^{12}r^i
                      \le \big(m\sum_{i=0}^{12}r^i+15557\big)/400 .
\]
Let \(m\) increase. This argument needs no bound on partial sums of the original infinite row.

## 2. If one of two children must fail

Set \(u=\max(1,\lfloor t/32\rfloor)\), \(S=\sum_{i=u}^h A_i\), and \(d=\delta-\theta\). Define
\[
 B_j=\int_{\{k\text{ begins }22\}}\min(M_j(c_1),M_j(c_2))\,d\pi(k).
\]
By hypothesis, one of these children, say \(c\), fails at some \(i\in[t,h]\). At that height \(\sigma(r-m(v_i(c)))\ge d\). For \(u\le j\le t\),
\[
 \min(M_j(c_1),M_j(c_2))
 \le M_j(c)
 \le \frac{M_i(c)}d\big(\sigma(r-m(v_i(c)))\big)_+
       +\sum_{\ell=j}^{i-1}(M_\ell(c)-M_{\ell+1}(c))_+ .
\]
Bound the first term by the sum over all possible failure heights. Bound both terms by sums over both children and then all parents. Equations (2) and (3) give
\[
                B_j/r\ \le\ \frac{S}{2d}+\frac{S}{2r}
                                 \qquad(u\le j\le t).              \tag{4}
\]
The single \(S\) in each term matters. A separate allowance for the length change at every potential failure would lose a factor of the width of the search.

## 3. The entropy of two generations

Let \(D_j=E_\pi M_j\log M_j\), with natural logarithms. Then
\[
                       0\le D_j\le j\log(2/r)                      \tag{5}
\]
by convexity and \(L_j\le2^j\). For \(j\ge1\) select a top key with density \(M_{j+1}\) relative to \(\pi\). Select one of its grandchildren \(g\) with probability
\[
            p_g=\frac{M_{j-1}(g)}{r^2 M_{j+1}(k)} .
\]
There are at most four. The expected entropy of this conditional list, using (2) twice, is exactly
\[
      E_\pi\!\left[M_{j+1}\sum_g p_g\log(1/p_g)\right]
                        = 2\log r +D_{j+1}-D_{j-1}.                 \tag{6}
\]

Unless the key begins \(22\) it has at most two grandchildren. In the \(22\) case put the two grandchildren of the lighter child into an exceptional group, breaking ties arbitrarily. Both groups have size at most two and the exceptional probability is at most \(1/2\). Its expectation under the indicated sampling of parents is \(B_j/r\), by the second identity of (2). With \(H_b(x)=-x\log x-(1-x)\log(1-x)\), extended continuously at 0 and 1, the conditional entropy in (6) is bounded in expectation by
\[
                              \log2+H_b(B_j/r).                    \tag{7}
\]
First specify the group, then the member of the group. Use concavity to average the first cost.

## 4. Telescoping and numerical constants

If \(S<d/26\), then (4) gives \(B_j/r<(1+1/1199)/52<1/51\) for \(u\le j\le t\). Sum (6) and (7) over these \(j\). The end terms \(D_t+D_{t+1}\) are nonnegative, so
\[
   \log(r^2/2)
       \le H_b(1/51)+\frac{D_{u-1}+D_u}{t-u+1}
       \le H_b(1/51)+\frac{2}{31}\log(2/r).
\]
Indeed \((2u-1)/(t-u+1)\le2/31\) for \(t\ge16\). The opposite strict inequality holds already at \(r=1199/800\). After exponentiation the [integer comparison](verify_siblings.py) is
\[
   1199^{64\cdot51}50^{50\cdot31}
                    > 800^{64\cdot51}2^{33\cdot51}51^{51\cdot31}.
\]
The left side of the logarithmic test increases with \(r\) and its right side decreases. This contradiction proves (1).

The source of the obstruction is \(r^2>2\). Retaining length on at most two grandchildren at each step would spend entropy faster than the initial length distribution can supply it. The inequality quantifies the required overlap. It does not assert that the two-word search always terminates.
