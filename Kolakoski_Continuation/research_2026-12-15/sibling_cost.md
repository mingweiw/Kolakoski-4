# A stronger two-word test using the first color

17 December 2026 · Proposed proof with an integer certificate

Keep the assumptions and notation of [the two-generation argument](sibling_laws.md). Write \(d=\delta-\theta>0\). If no expansion of \(22\) keeps both parts strictly on the required side with margin \(\theta\) at heights \(t,\ldots,h\), then
\[
 \boxed{\begin{aligned}
    \sum_{j=\max(1,\lfloor t/32\rfloor)}^h A_j&\ge d/5
                                          &&(t\ge16),\\
    \sum_{j=\lfloor t/2\rfloor}^h A_j&\ge d/4
                                          &&(t\ge20000).
 \end{aligned}}                                                       \tag{1}
\]
The first estimate needs four weights. The second uses 8,192 weights with a short rule for generating them. If \(jA_j\to0\), then for every sufficiently large \(t\) the same failure implies
\[
                       \sum_{j=t}^h A_j\ge 13d/50.                   \tag{2}
\]
The starting point in (2) can be taken independent of \(h\) and of the margin.

## 1. A weighted count of children

Choose a function \(f\) on keys, bounded above and bounded away from zero. For a parent key \(k\) put
\[
 Q_z f(k)=
 \begin{cases}
 \max(f(c_1),f(c_2))+z\min(f(c_1),f(c_2)),&k\text{ begins }22,\\
 \sum_c f(c),&\text{otherwise},
 \end{cases}
\]
where \(0<z<1\) and \(c\) runs over the child list. Suppose \(Q_z f\le\lambda f\).

Weight parent keys by \(M_{j+1}\) relative to \(\pi\) and select a child with conditional probabilities \(p_c=M_j(c)/(rM_{j+1}(k))\). Let \(p_*\) be the smaller probability if the key begins \(22\), and zero otherwise. Write \(H(p)\) for Shannon entropy in natural units. Then
\[
       H(p)+\sum_c p_c\log f(c)
                        \le\log(\lambda f(k))+p_*\log(1/z).         \tag{3}
\]
Indeed in the exceptional case multiply the weight at a less probable child by \(z\). The new sum of weights is at most \(Q_z f(k)\), regardless of which weight is discounted. Apply Jensen's inequality to the logarithm of the new weights divided by their probabilities. The discount is paid with probability \(p_*\).

Define
\[
              \Phi_j=\int M_j\log(M_j/f)\,d\pi .
\]
Using [the child identities](sibling_laws.md#1-counting-descendants), the expectation of \(p_*\) is \(B_j/r\), where \(B_j\) integrates the minimum of the two normalized child lengths over keys beginning \(22\). The child has law \(M_j\pi\), and the expected entropy is \(\log r+D_{j+1}-D_j\), with \(D_j=\int M_j\log M_j\,d\pi\). Thus
\[
   \log(r/\lambda)\le \Phi_j-\Phi_{j+1}+(B_j/r)\log(1/z).             \tag{4}
\]
For any \(1\le u\le t\), let \(S=\sum_{i=u}^h A_i\) and \(n=t-u+1\). The first-failure argument in [§2 of the previous proof](sibling_laws.md#2-if-one-of-two-children-must-fail) applies unchanged with this \(u\). In particular
\[
 \begin{split}
   \log(r/\lambda)
      &\le\frac{\Phi_u-\Phi_{t+1}}{n}
                  +\frac{S}{2d}(1+d/r)\log(1/z),\\
   \Phi_u-\Phi_{t+1}
      &\le \log\left(\sup_k\frac{M_u(k)}{f(k)}\int f\,d\pi\right).    \tag{5}
 \end{split}
\]
For the second line use \(\Phi_{t+1}\ge-\log\int f\,d\pi\), by nonnegativity of relative entropy. Throughout \(r\ge r_0=1199/800\) and \(1+d/r\le1200/1199\) by the height-12 bound.

## 2. Four weights suffice for the first inequality

Take \(\lambda=53/40,\ z=13/40\). Retain only the seed and the first color. In the last two rows below the order of the children can change.

| Parent | Child records | \(f\) of parent | Upper bound for \(Q_z f\) |
|---|---|---:|---:|
| 11 | 11 or 12 | 1 | \(\lambda\) |
| 12 | 21 or 22 | \(\lambda\) | \(\lambda^2\) |
| 21 | 11 and 12 | \(\lambda^2\) | \(1+\lambda\) |
| 22 | 21 and 22 | \(\lambda^2\) | \((1+z)\lambda^2\) |

The last two lines use alternation of colors on consecutive digits. Since \(1+\lambda\le\lambda^3\) and \(1+z=\lambda\), (3) is available. For a seed 1 the first lift has length 1 and for a seed 2 it has length 2. Hence \(M_u/f\le(2/r)^u/\lambda^2\) for \(u\ge1\), using \(\lambda^2<2\). The top digit has mean \(r\), so
\[
              \frac{\int f\,d\pi}{\lambda^2}
             \le 1-(2-r)(1-1/\lambda)\le 22/25 .
\]
Put \(u=\max(1,\lfloor t/32\rfloor)\). If \(16\le t<32\), the potential term divided by \(n\) in (5) is at most \(\log((22/25)2/r_0)/16\). If \(t\ge32\), then \(u/n\le1/31\), giving the bound \(\log(2/r_0)/31\). Calling the larger bound \(C\), we have
\[
             \log(r_0/\lambda)-C>
                         (120/1199)\log(40/13).
\]
The first line of (1) follows.

## 3. A finite refinement

Use \(z=13/20\). Let \(f_0=1\) on the \(2^{13}\) records consisting of the seed and twelve colors. For a record \(k\), take
\[
   f_{m+1}(k)=20\max_{b=1,2} Q_z f_m(kb).
\]
The appended bit is all that is needed to read the two child records. At \(m=80\) the integer calculation gives
\[
    f_{81}\le 20\frac{14154}{10000} f_{80},\qquad
                   \frac{\max f_{80}}{\min f_{80}}<92.              \tag{6}
\]
Thus (5) holds for \(f=f_{80}\), \(\lambda=14154/10000\). The [verifier](verify_sibling_cost.py) obtains the second child by literal integration of the first and the parity of every resulting length. This checks (6) for every record and both continuations, without a floating-point eigenvalue computation.

For the potential at height \(u\), put \(V_i=L_i+\cdots+L_{i+12}\). Apply the [same height-12 driver inequality](stack_bound.md) to \(v_i\) and the next twelve integrations. It gives
\[
               V_{i+1}\le(1201/800)V_i+15557/800.
\]
Indeed the stack excess is \(2V_{i+1}-3V_i\). The driver passes the required tests as it lies in the corresponding bilateral smooth row, \(\pi\)-almost surely. We have \(V_0\le8191\) by doubling, so \(L_i\le V_i\le8232(1201/800)^i\). The supremum in (5) may always be taken on the support of the law.

Take \(u=\lfloor t/2\rfloor\) and \(t\ge20000\), so \(n\ge10000\), \(u\le n\). Since \(8232\cdot92<2^{20}\),
\[
       \frac{\Phi_u-\Phi_{t+1}}n\le
                     \log(1201/1199)+\frac{20\log 2}{10000}.
\]
Subtracting this cost from \(\log(r_0/\lambda)\) leaves more than \((150/1199)\log(20/13)\), proving the second line of (1).

## 4. A bound beginning at the first tested height

Assume now \(jA_j\to0\). Both \(M_j,M_{j+1}\) lie between \(r^{-j-1}\) and \((2/r)^{j+1}\). On this interval the derivative of \(x\log(x/f(k))\) is uniformly \(O_f(j+1)\). By the mean value theorem and \(\int|M_{j+1}-M_j|\,d\pi=A_j/r\), the potential difference in (4) tends to zero. Consequently, without a sign-search assumption,
\[
                \liminf_{j\to\infty} B_j/r
                 \ge\frac{\log(r_0/\lambda)}{\log(20/13)}
                 >0.132 .
\]
Take \(j=u=t\) in the first-failure estimate \(B_t/r\le S(1+d/r)/(2d)\). As \(2\cdot0.132\cdot1199/1200>13/50\), this proves (2).

The [numerical check](verify_sibling_cost.py) uses exact rational bounds on every logarithm, obtained from the positive series for \(2\operatorname{arctanh}((x-1)/(x+1))\) and a geometric bound on the remainder. For the height-12 stack input see [the reproduction guide](REPRODUCE.md#sibling-sign-test).
