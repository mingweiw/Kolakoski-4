# The complexity exponent from two adjacent digits

17 December 2026 · Proposed proof for review

Let \(P(n)\) count all smooth words of length \(n\). The [complexity theorem](complexity.md) gives
\[
 P(n)=n^{1+d+o(1)},\qquad q=3/2,\quad d\ge d_0=\log 2/\log q.
\]
Here is a local test for equality. It uses a sample from the very tree that gives the second differences of \(P(n)\). At equality it recovers **all** canonical word probabilities simultaneously, even on growing windows.

## 1. The experiment

A strong word admits every choice of enclosing letters. Start with the empty word. Each step integrates the digits as alternating runs with either initial color, adding one site of the opposite color at each outer end. For empty input the two outputs are \(12,21\). This gives each strong word once, including the root. Write
\[
 a_w=|w|+4,\quad \Delta_w=\#_2(w)-\#_1(w),\quad
 x_w=\frac{\Delta_w}{3a_w},\qquad
 \lambda_w=q(1+x_w).
\]
Each of the two children \(y\) has **exactly** \(a_y=\lambda_w a_w\). Exchanging the digits preserves each level and changes the sign of \(x\).

For real \(s>d\) put
\[
 Z(s)=\sum_w a_w^{-s},\qquad p_s(w)=a_w^{-s}/Z(s),\qquad e_s=p_s(\varnothing).
\]
The sum is over the entire tree. Its abscissa of convergence is \(d\), and \(Z(s)\to\infty\) as \(s\downarrow d\), by the disjoint cuts in the [growth proof](complexity.md). Adding four to lengths changes neither assertion.

First sample \(w\) from \(p_s\). Then choose a uniform starting site and read \(k\) digits cyclically. At the empty word use a uniform translate of \(1212\ldots\). Call the resulting law \(\nu_{s,k}\), and write \(\rho_k\) for the [canonical law](circular.md). This is an average of empirical laws. It does not sample the distinguished classical sequence.

**Theorem.** The following conditions are equivalent.

1. The exponent is minimal, \(d=d_0\).
2. Along some \(s\downarrow d\), the mean of \(x_w^2\) tends to zero.
3. Along some \(s\downarrow d\), the probability that the next digit changes tends to \(2/3\).
4. As \(s\downarrow d\), \(\|\nu_{s,k}-\rho_k\|_{\rm TV}\to0\) for **every** choice \(k=k(s)\ge1\) with \((s-d)\log k\to0\).

Under any of the conditions, the limits in 2 and 3 hold without passing to a subsequence. The mean in 2 is inside the word experiment, before picking a site. The single digit is already exactly fair for every \(s\).

## 2. What the probability of a change measures

Use \(E_s\) for expectation under \(p_s\). Let
\[
 H_t(x)=\tfrac12\big((1+x)^{-t}+(1-x)^{-t}\big),\qquad
 R(w)=\frac{\text{number of linear runs of }w+2}{a_w}.
\]
A nonempty child has \(|w|+2\) runs, counting the two flanks. Thus \(R(y)=1/\lambda_w\) and \(R(\varnothing)=1/2\). Summing over all children and using exchange symmetry gives
\[
 \begin{split}
 1-e_s&=2E_s\lambda_w^{-s}=2q^{-s}E_s H_s(x_w),\\
 E_s R&=e_s/2+2q^{-s-1}E_s H_{s+1}(x_w).                         \tag{1}
 \end{split}
\]
A linear run count differs from the number of cyclic changes by at most one. Accordingly \(E_sR\) differs from the change probability \(c_s\) by \(O(E_s(1/a_w))=o(1)\). Indeed \(E_s(1/a_w)=Z(s+1)/Z(s)\).

The first identity gives
\[
        E_s(H_s-1)\longrightarrow q^d/2-1 .
\]
On \(|x|\le1/3\), for \(s\) in a fixed compact neighborhood of \(d\) in \((0,\infty)\), \(H_s(x)-1\) is bounded above and below by positive constants times \(x^2\). This proves the equivalence of 1 and 2. At equality both \(E_s x_w^2\) and \(e_s\) are \(O(s-d_0)\).

The even binomial coefficients are positive and
\[
       H_{s+1}-H_s=x H'_s/s\ \ge\ (2/s)(H_s-1).
\]
The difference is also \(O(x^2)\) uniformly on the same range. Subtract the first identity in (1) from \(q\) times the second. The root contributes \((q/2-1)e_s\). In particular
\[
   \boxed{\quad q\liminf_{s\downarrow d} c_s-1
                       \ \ge\ L:=\frac2d(1-2q^{-d}) .\quad}         \tag{2}
\]
At equality \(q c_s=1+O(s-d_0)\). This proves the equivalence with 3. The canonical change probability is \(2/3\), so 4 implies 3. The [next proof](dirichlet_windows.md) gives 1 implies 4 with explicit constants.

## 3. A narrow converse bound

The [fixed-cost interval estimate](fixed_cost.md) gives
\[
                |x_w|\le r+O(1/a_w),\qquad r=1/84000 .
\]
We use this numerical input only in this section and in the numerical examples of the next note. The [exponent bounds](complexity.md) give \(1.7<d<1.71\). For \(1.7\le s\le2\) the quadratic coefficient of \(H_s\) exceeds 2 and its coefficient of \(x^{2j}\) is bounded by \(2j+1\), its value at \(s=2\). Thus, writing \(y=x^2\),
\[
 0\le \frac{xH'_s(x)}{2(H_s(x)-1)}-1
      \le \frac{\sum_{j\ge2}(j-1)(2j+1)y^j}{2y}
      =\frac{y(5-y)}{2(1-y)^3}.
\]
Use the continuous value at zero. For \(y\le r^2\) the upper bound is less than \(4\cdot10^{-10}\). Bounded lengths have vanishing mass as \(s\downarrow d\), so the same argument as for (2), first using \(r+\epsilon\) on the tail and then taking \(\epsilon\downarrow0\), gives
\[
        L\le q\liminf c_s-1\le q\limsup c_s-1
                              \le (1+4\cdot10^{-10})L .             \tag{3}
\]
When \(d>d_0\) this does not establish existence of the limit. It bounds a relative error, even though the signal to be measured would itself be tiny.

All computations used for the constants are [checked in rational arithmetic](verify_dirichlet.py). The program also verifies the parent identities by literal words on a finite tree, retaining the leaf term. Dropping that term in finite samples would bias the test.
