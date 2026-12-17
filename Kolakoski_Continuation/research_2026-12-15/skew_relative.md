# Dividing each squared error by its own count

17 December 2026 · Proposed proof for review

One can use the weaker statistic
\[
              \sum_{a,v:\ c_{a,v}>0}
                  \frac{(3A_{a,v}-c_{a,v})^2}{c_{a,v}}             \tag{1}
\]
in place of the unweighted [square sum](skew_balance.md). Here \(c_{a,v}\) counts starts at digit \(a\) with the listed parities \(v\) of the first \(h\) iterates of \(S\), starting with the identity. The count \(A_{a,v}\) keeps only starts followed by the same digit. Both counts use \(0\le i<t\) in \(W=221121\ldots\), with \(S(t)=\sum_{i<t}W_i\).

**A sufficient bound** is \(O(2^h)\) in (1), uniformly through \(2^h\le t\). This would imply all canonical word frequencies, a square-root bound on the digit discrepancy, and convergence of consecutive word distributions through every power below \(\log(3/2)/\log3\). The number \(2^h\) counts lists before specifying the digit. The test allows a larger absolute error in a more crowded cell.

The hypothesis is open. We prove a family of exact equivalences for rates, including an interpretation in terms of prediction with log loss. The proof controls the error from a prefix that ends at a different phase from its beginning.

## 1. The three tests

Use \(1\le p\le2\), \(0<\alpha\le1\) and \(M=2^h\). Write \(c\) for the counts at height \(h\) in a prefix of length \(t\). Define
\[
 \begin{aligned}
 F_h(t)&=\sum_{a,v}\left(c_{a,v}^{p/2}-(t/(2M))^{p/2}\right)^2,\\
 I_h(t)&=\sum_v\frac{(c_{2,v}-c_{1,v})^2}{(c_{2,v}+c_{1,v})^{2-p}},\\
 K_h(t)&=\sum_{a,v}\frac{(3A_{a,v}-c_{a,v})^2}{c_{a,v}^{2-p}},\\
 B_h(t)&=t^{p-\alpha}M^{1+\alpha-p}.
 \end{aligned}                                                     \tag{2}
\]
Use zero for contributions with zero denominator.

**Theorem.** For the indicated \(p,\alpha\), the following bounds are equivalent, each required uniformly for \(1\le M\le t\).
\[
       F_h(t)=O(B_h(t)),\qquad I_h(t)=O(B_h(t)),\qquad
       K_h(t)=O(B_h(t)).                                         \tag{3}
\]
For \(\alpha=1\) the two endpoints \(p=2,1\) have target sizes \(t,M\) respectively. The first is the square-sum test and the second is the test in (1). For equal \(\alpha\), a larger \(p\) implies all the smaller \(p\) tests. Indeed for \(0<r\le s\) and \(x\ge0\), \(|x^r-1|\le|x^s-1|\). After division by the appropriate power of the expected count, the first test becomes
\[
       E_{\rm fair}(f^{p/2}-1)^2=O((M/t)^\alpha),\qquad
       f=2M c/t,                                                   \tag{4}
\]
where the mean is over the \(2M\) cells.

For \(p=1\) one may also replace \(I_h\) by the total log loss saved by fitting the conditional probability of digit 2 separately in each phase, relative to always guessing probability \(1/2\). For \(K_h\) fit equality of the next letter in each digit and phase cell relative to probability \(1/3\). Indeed with \(r\) the empirical fraction in a cell and \(b\) the reference probability, the gain per visit is
\[
 r\log(r/b)+(1-r)\log((1-r)/(1-b)).
\]
It is comparable to \((r-b)^2\) throughout \([0,1]\) for either fixed \(b\), by continuity and Taylor expansion. The predictions are fitted and evaluated on the same data.

## 2. A distance between two count vectors

Use
\[
 \phi_p(u)=
 \begin{cases}
 (u^p-u)/(p-1)& p>1,\\
 u\log u       & p=1 ,
 \end{cases}
 \qquad
 d_p(x,y)^2=\sum_i\left[\phi_p(x_i)+\phi_p(y_i)
                         -2\phi_p((x_i+y_i)/2)\right].
\]
The value of \(\phi_p\) at zero is zero. We use three facts.

1. \(d_p\) is a metric.
2. Its square is jointly convex in \(x,y\).
3. With constants depending only on \(p\),
\[
   d_p(x,y)^2\asymp
       \sum_i(x_i^{p/2}-y_i^{p/2})^2
    \asymp \sum_i\frac{(x_i-y_i)^2}{(x_i+y_i)^{2-p}} .            \tag{5}
\]

For the metric property the case \(p=2\) is Euclidean up to a constant. For \(1\le p<2\) the scalar summand at \(u,v\) equals
\[
       \frac{p}{\Gamma(2-p)}
          \int_0^\infty
          (e^{-su/2}-e^{-sv/2})^2\,s^{-1-p}\,ds .
\]
Indeed \(\phi_p''(u)=p u^{p-2}\) has the corresponding Laplace integral. One can first use truncated integrals for \(\phi_p\) after subtracting its tangent at 1. The tangent terms disappear in the difference. Pass to the limit and extend to zero by continuity. This realizes a Euclidean function-space distance, subtracting the value for the zero vector to embed individual vectors. Joint convexity follows by differentiating twice on positive entries. The required inequality for the Hessian is exactly concavity of \(1/\phi_p''(u)=u^{2-p}/p\), by weighted Cauchy–Schwarz. Finally (5) follows by homogeneity, setting \(u+v=1\) and taking the limit of the ratios at \(u=v\).

## 3. Conservation at the two ends

Use a driver height \(m\ge1\), \(h=m-1\), \(M=2^m\), \(T=S(t)\). Write \(x,y\) for the vectors at height \(m\) for digits 2 and 1. Let \(U\) advance the phase suffix by one copy of the first color, keeping the first color fixed. With \(z=x+y\), the output counts at \(h,T\) are
\[
 c=x+y+Ux,\qquad A=x .
\]
As in [the finite flow identity](skew_balance.md#1-what-one-expansion-does), \(z'=Ux+y\) is a permutation of \(z-\mathbf e_u+\mathbf e_w\), where \(u,w\) are the driver phases at 0 and \(t\). Define
\[
 r=d_p(x,y),\qquad r'=d_p(Ux,y),\qquad
 b=d_p\big(x,(Ux+y)/2\big).
\]
Thus \(r^2\asymp I_m(t)\), \(b^2\asymp K_h(T)\). Set \(E=|r'^2-r^2|\). The two summands using \(\phi_p(x)\) or \(\phi_p(y)\) cancel, giving
\[
          E=2\left|\sum_i \phi_p(z_i/2)-\sum_i\phi_p(z'_i/2)\right|. \tag{6}
\]
By joint convexity and the triangle inequality,
\[
              |r-b|\le r'/\sqrt2\le (r+\sqrt E)/\sqrt2 .
\]
Consequently \(r^2+b^2\le C(\min(r^2,b^2)+E)\) for an absolute constant \(C\).

For each \(\epsilon>0\), uniformly when \(M\le t\), we claim
\[
                       E\le\epsilon F_m(t)+C_{\epsilon,p} B_m(t). \tag{7}
\]
Only the two changed counts matter. For \(p>1\) their unit increments in (6) cost \(O_p(1+\max_i z_i^{p-1})\). From the definition of \(F=F_m(t)\),
\[
 \max_i z_i\le C_p(t/M+F^{1/p}),\qquad
 B_m(t)=(t/M)^{p-1}t^{1-\alpha} M^\alpha\ge (t/M)^{p-1}\ge1 .
\]
Absorb the lower power \(F^{1-1/p}\) to obtain (7).

For \(p=1\) a bound by \(\log t\) could lose the desired rate at small heights. If \(u=w\) then \(E=0\). Otherwise put \(a=z_u\ge1,\ c_*=z_w\ge0\). In the difference of the two increments of \(y\log y\) in (6), each increment from \(j-1\) to \(j\) lies between \(\log j\) and \(1+\log j\). Thus \(E\le1+|\log(a/(c_*+1))|\). By taking norms in each two-entry cell,
\[
            |\sqrt{z_i}-\sqrt{t/M}|\le\sqrt F .
\]
If \(t/M>4F\) the counts are in \([t/(4M),9t/(4M)]\). Otherwise they are at most \(9F\). This proves \(E=O(1+\log(1+F))\), sufficient for (7).

## 4. Iterating without a loss of rate

Assume the second or third test in (3). At zero either gives
\[
                   \Delta(t)=O(t^{1-\alpha/2}),                  \tag{8}
\]
where \(\Delta(t)\) is the excess of twos. For \(K_0\), multiply by \(t^{2-p}\) to bound the unweighted sum of two squares. Then use the fact that the two counts of changes \(12,21\) differ by at most one, as in [the square-sum proof](skew_balance.md#2-the-estimate-uniform-in-height). Thus \(T/t=3/2+O(t^{-\alpha/2})\), and \(F_0(t)=O(t^{p-\alpha})\).

The two targets \(B_m(t),B_h(T)\) differ by bounded factors. It follows from §3 that
\[
              r^2+b^2\le \epsilon F_m(t)+C_{\epsilon,p,\alpha} B_m(t),       \tag{9}
\]
with constants also depending on the assumed bound. The distance from \(x\) to \(c/3\) is at most \(b\), by joint convexity since \(c/3=(x+2(Ux+y)/2)/3\). The distance from \(y\) to \(c/3\) is at most \(r+b\). Apply (5) and the ordinary Euclidean triangle inequality to the two stacked vectors of powers. This gives
\[
 \sqrt{F_m(t)}
 \le \sqrt2\,3^{-p/2}\sqrt{F_h(T)}
       +C_p(r+b)
       +\sqrt{2M}\left|(T/(3M))^{p/2}-(t/(2M))^{p/2}\right|.        \tag{10}
\]
The last term is \(O(\sqrt{B_m(t)})\) by (8).

Divide by \(\sqrt{B_m(t)}\). The exact coefficient on \(\sqrt{F_h(T)/B_h(T)}\) is
\[
               (2T/(3t))^{p/2}(t/(2T))^{\alpha/2}
                  \longrightarrow 3^{-\alpha/2}<1.
\]
Take \(t\) large enough to bound this by a fixed number below one. Then take \(\epsilon\) small enough in (9) to absorb the term in \(\sqrt{F_m(t)}\) while preserving a coefficient below one. Iteration ends at height zero and stays in the range \(2^h\le T\). Bounded \(t\) in the required range accounts for only finitely many further cases. This proves the first bound in (3).

Conversely \(F\) immediately controls \(I\) by (5) and comparison with a common center. At an exact output cut it controls \(K\) by (5), the triangle inequality and joint convexity, since \(x,y,Ux\) are all compared with the same center. For a requested output prefix choose the preceding full cut. It is at most one digit earlier. Adding one count changes \(d_p(A,(c-A)/2)\) by a bounded amount, by (5) and \(p/2\le1\). When the driver height exceeds \(\log_2 t\) in this step, it exceeds it by at most a constant for \(t\ge1\). At \(m_0=\lfloor\log_2 t\rfloor\) the bound on \(F\) gives \(\sum c_{a,v}^p=O(t)\). Refining preserves this upper bound by convexity, so \(F=O(t)\) at every greater height. The other targets here are comparable to \(t\). The first digit is immediate. This proves the converse.

## 5. Word lengths

Let \(\chi=\log q+J\), \(q=3/2\), as in the [threshold formula](sharp_windows.md). Under any of (3) the exponent for convergence of word distributions satisfies
\[
                  \boxed{\displaystyle
                        \beta\ge\frac{\alpha\chi}{\alpha\log3+J}.}             \tag{11}
\]
To see this, use \(h=\lfloor d\log n\rfloor\) with \(0<d<\alpha/(\alpha\log3+J)\), \(t\) nearest \(n/q^h\). Then \(2^h\le t\) for large \(n\). As in [the transfer from square sums](skew_balance.md#3-consequences-for-consecutive-words), (8) implies \(S^h(t)\sim n\). At a physical site the reference probability of a key is tilted from the fair probability by the normalized length \(L_h/q^h\). The reference mass with this weight exceeding \(\exp((J+\epsilon)h)\) tends to zero by [the canonical length law](fair_speed.md).

By (4) the remaining contribution to the reference mean of \((f^{p/2}-1)^2\) is at most
\[
              O\big(e^{(J+\epsilon)h}(3^h/n)^\alpha\big)=o(1)
\]
for sufficiently small \(\epsilon>0\). On \(f\le1\), \(1-f\le (2/p)(1-f^{p/2})\). This controls the missing mass, and rescaling to total mass one costs \(o(1)\). Hence the address distributions converge in total variation. The coupled tile contains the window to the right of the mark with probability tending to one through lengths \(n^\gamma\) for any fixed \(\gamma<d\chi\). This proves (11). For \(J=0\) every positive \(\alpha\) gives the largest possible exponent. For \(\alpha=1\), (11) is always at least \(\log q/\log3\).

The [finite companion](verify_relative.py) checks the change of sampling, the endpoint term and the two comparisons on actual prefixes. The [log-loss measurements](split_information.md) use physical stopping words. Their weighting by offsets distinguishes them from the cut tests in (3).
