# Exact dilation and possible oscillations in smooth complexity

15 December 2026

Let \(P(n)\) count all smooth words of length \(n\) as in [the complexity proof](complexity.md). Extend it by linear interpolation between successive integers. Put
\[
 q=3/2,\quad d_0=\frac{\log2}{\log q},\quad
 \gamma=1+d_0=\frac{\log3}{\log q},\qquad R(x)=\frac{P(x)}{(x+3)^\gamma}.
\]
The exponent \(\gamma\) is the **lower endpoint** for the growth exponent. Equality with the true exponent has not been assumed.

## A scale inequality with an exact error

For every real \(x\ge1\), write \(x'=3(x+1)/2\). Then
\[
 \boxed{\quad
 P(x')-3P(x)=\frac12\sum_{w}
       \big(|\Delta(w)|-3|x-1-|w||\big)_+\ge0 .\quad}             \tag{1}
\]
The inner absolute value here is the distance from \(x\) to the number \(1+|w|\). The sum runs over all **nonempty strong bispecial** words, and \(\Delta=\#_2-\#_1\). It is finite since \(|\Delta(w)|\le |w|\).

To verify the formula, the counting identity of the complexity proof gives
\[
                 P(x)=2x+\sum_{w}(x-|w|-1)_+
\]
for \(x\ge1\), since each term is linear between integers. At \(x'\) group the first two words \(12,21\) with \(2x'\). This contributes \(2x'+2(x'-3)=6x\). Each subsequent pair of children of \(w\) has common length \((3|w|+\Delta(w))/2+2\). Put \(s=q(x-1-|w|)\). Their contribution is \(2(s-\Delta(w)/2)_+\). Average this expression with the one for the complement of \(w\), whose length is identical and discrepancy opposite. After subtracting \(2s_+\) per parent, one obtains (1).

Since \(x'+3=q(x+3)\), we have \(R(x')\ge R(x)\). Along the real scale \(x+3\) each increase by a factor \(3/2\) can only raise this normalized value. For odd integers \(n\), this says \(P(3(n+1)/2)\ge3P(n)\). For even \(n\) use the mean of the two neighboring counts on the left.

## Sharp lower constants from finite counts

For **any** integer cutoff \(a\ge1\),
\[
 \boxed{\quad
 \min_{n\in\mathbb N,\ n\ge a} R(n)
   =\min_{a\le x\le3(a+1)/2}R(x)
   =\min_{\substack{n\in\mathbb N\\a\le n\le\lfloor3(a+1)/2\rfloor}}R(n).
 \quad}                                                          \tag{2}
\]
First reduce any real \(x\ge a\) to the displayed interval by inverse dilation. On a subinterval where \(P\) is affine of slope \(s>0\), the derivative of \(R\) has the sign of \((x+3)s-\gamma P(x)\), a strictly decreasing affine function. An interior minimum is impossible there. The right endpoint of the full interval has value at least that of the left endpoint, even if it is a half-integer. Thus an integer minimizing point exists, proving (2).

For example \(P(n)\ge6^{-d_0}(n+3)^\gamma\) for every \(n\ge1\), with equality at \(1,3,6\). Indeed use \(a=1\) and the first three counts, or the profile formula below. At \(a=100000\) the exact optimum is
\[
          \frac{5\,038\,561\,287\,242}{148904^\gamma}
                   >0.04855772623412241 ,
\]
attained at \(n=148901\). For every integer \(n\ge1\,000\,000\) the sharp bound is
\[
  \boxed{\quad R(n)\ge\frac{1\,224\,371\,290\,321\,130}{1\,130\,740^\gamma}
                    >0.04855773274036270.\quad}
\]
The first inequality is attained at \(n=1\,130\,737\). Both minimizing points are within the length range proved by the triple rule alone. Even for the million-length cutoff, truncating the contributions in the part beyond \(1\,335\,827\) gives the same minimizing point. In fact the stored histogram stops contributing new summands at length \(1\,272\,567\), and the height-28 bound independently excludes all additional summands through \(1\,501\,210\).

[verify_dilation.py](verify_dilation.py) checks (1) at small integers by literal generation and checks the sign of its left side across the available counts. It computes [sharp constants](data/dilation.csv) for powers of ten. To minimize \(R\), it tests the endpoints and every interior integer with a nonpositive left and nonnegative right derivative, allowing outward rounding of \(\gamma\). If a comparison interval goes past the certified length range, omitting the later generations gives a pointwise lower bound, still piecewise affine before normalization. In that case the right endpoint is included explicitly and the selected integer is required to lie in the exact range. A lower bound attained there proves sharpness for the true count. Each comparison uses rational bounds for the logarithms. A decimal estimate only selects the two proposed endpoints for the last check.

## A dichotomy at the lower exponent

Let \(B_j\) be the length on the fair padded branch starting at \(12\) or \(21\), as in [the tree construction](complexity.md). Write
\[
                 A_j=\frac{B_j+4}{6q^j} .
\]
The \(A_j\) form a nonnegative mean-one martingale with the information just **before** the color producing the current word is revealed. Indeed the two current words are complements, so the next padded length plus 4 is \(q(B_j+4)\pm|\Delta_j|/2\). At depth zero the discrepancy is zero. Let \(A\) be the almost sure limit.

**Theorem.** Exactly one of these descriptions holds.

1. If \(E A^{-d_0}=\infty\), including if \(A=0\) with positive probability, then \(R(x)\to\infty\).
2. If \(E A^{-d_0}<\infty\), there is a positive continuous one-periodic function \(F\) such that
\[
 R(x)=F\left(\log_q\frac{x+3}{6}\right)+o(1),\qquad
 F(t)=\frac{2}{6^{d_0}} E\left[A^{-d_0}f(t-\log_q A)\right],       \tag{3}
\]
where \(f\) is periodic of period 1 and on \(0\le v\le1\),
\[
                      f(v)=2^{1-v}-\tfrac32 3^{-v}.
\]
In this case the true exponent is \(\gamma\) and the canonical law has almost sure ordinary half-density. The second assertion about the canonical law does not transfer automatically to the distinguished fixed word.

Thus even a **bounded subsequence** of \(R(n)\) forces the complete profile (3). The growing alternative does not require that the true exponent be strictly greater than \(\gamma\). The distinction between the two alternatives is unresolved for the actual tree.

### Proof of the profile

Set \(A_j=1\) also for \(j<0\), and write \((x+3)/6=q^{m+t}\), \(m\) integral and \(0\le t<1\). Then the exact identity is
\[
     R(x)=\frac2{6^{d_0}}\sum_{k\in\mathbb Z}
            2^{k-t} E(1-q^{k-t}A_{m+k})_+.                      \tag{4}
\]
The terms with \(m+k\ge0\) are the contribution of the binary trees with \(2^{j+1}\) words at generation \(j\). To see the other terms before dividing by \((x+3)^\gamma\), sum \(2^{j+1}(x+3-6q^j)\) over negative \(j\). They are nonnegative for \(x\ge1\), and the sum is \(2x\).

For each term, the expectation increases with \(m\) by conditional Jensen for the convex hinge. It tends to \(E(1-q^{k-t}A)_+\) by bounded convergence. The limit of the sum follows by monotone convergence. At \(A=a>0\),
\[
       \sum_{k\in\mathbb Z}2^{k-t}(1-q^{k-t}a)_+
                  = a^{-d_0} f(t-\log_q a).
\]
For \(a=1\) and \(0\le t\le1\) this is the difference of two geometric sums over \(k\le0\). Shifting \(t\) proves the formula for general \(a\). At \(a=0\) the sum diverges. The function \(f\) has minimum \(1/2\), as can be checked by differentiation. This proves the stated pointwise limits.

As functions of \(t\) on the whole compact interval \([0,1]\), the left sides for successive \(m\ge0\) are continuous and nondecreasing in \(m\) by (1). In the finite case their limit is continuous by (3) and dominated convergence, so convergence is uniform by Dini's theorem. For the infinite case apply the same reasoning after truncating at any fixed constant. This proves the assertions as \(x\) increases without restriction on its log phase.

In particular (4) with every \(A_{m+k}\) replaced by its expectation 1 is a universal lower bound by Jensen. When the phase is integral it gives \(R(x)\ge 6^{-d_0}\). This proves the elementary lower bound at the start of the note for every phase.

### When would the oscillation disappear?

In the finite case let \(\xi\) be the measure on the circle obtained from \(\log_q A\bmod1\) with weight \(A^{-d_0}\). The profile is constant precisely when \(\xi\) is proportional to Lebesgue measure, because the Fourier coefficients of \(f\) are
\[
              \frac1{\log2+2\pi i k}-\frac1{\log3+2\pi i k},
                         \qquad k\in\mathbb Z ,
\]
all nonzero. Use uniqueness of the Fourier coefficients of finite measures. Every phase is approached by integers \(n\) tending to infinity, by rounding \(6q^{m+t}-3\). So in (3) the set of limit points of the integer ratios is the entire image of \(F\). No assertion of nonconstancy is based on the finite table.

## A zero-or-one property of the length limit

Here is a direct link to the density question. For the **ordinary** integrations without padding, let \(M_h(b)=L_h(b)/q^h\) for a fixed seed \(b\) and independent fair colors. From height 1 on, this is a martingale in the colors through \(h-1\). Let its almost sure limit be \(M(b)\) and set \(e_b=E M(b)\). Decomposing the first integration and taking limits gives
\[
          e_b=\frac{b}{2q}(e_1+e_2)=c\frac bq,\qquad
                       c=(e_1+e_2)/2\le1.
\]
Every letter has fair remaining colors after passing the preceding letters by the permutation property. The same argument at any fixed depth \(j\) gives
\[
      E[M(b)\mid\text{first }j\text{ colors}]
                        =c M_{j+1}(b).
\]
Indeed the digit sum of the \(j\)-th word is \(L_{j+1}(b)\). The decomposition is a finite sum and its individual limits exist simultaneously almost surely. Let \(j\to\infty\). Conditional expectation convergence gives \(M(b)=c M(b)\). Thus either \(c=0\) or \(c=1\), and in the latter case the convergences are in \(L^1\) as well.

If \(c=1\), put \(p=\Pr\{M(2)>0\}>0\). For each seed the expanded word eventually contains a 2 almost surely. For seed 1 the initial singleton delay is geometric, and after a further three steps every seed-2 descendant contains a 2. When a 2 is present, the conditional probability of \(M(b)>0\) is at least \(p\), by keeping just its contribution. Conditional probability convergence proves \(M(b)>0\) almost surely. The embedding comparisons in section 3 of [the counting proof](complexity.md) now give the same zero-or-one dichotomy for positivity of \(A\). In the positive case \(E A=1\) too. To check this, at a fixed padded stage \(j\) keep just the literal expansions of its letters. For all future times these are contained in the padded words. Taking limits gives
\[
               E A\ \ge\ \frac{E B_j}{6q^j}=1-\frac{4}{6q^j},
\]
using \(e_b=b/q\) and symmetry of the padded pair. Let \(j\to\infty\) and use Fatou for the reverse inequality.

Finally, if the canonical component bias parameter \(J\) is positive, then \(L_h^\circ/q^h\to\infty\) in probability under length-weighted sampling by the [canonical growth theorem](../background/985.md). With the fair seed and colors the same variables converge almost surely to a finite limit. For every fixed \(K\) the expectation under fair sampling of \(M_h\mathbf1_{\{M_h\le K\}}\) is precisely the length-weighted probability of \(M_h\le K\), which tends to zero. Fatou on the event where the limit is less than \(K\) shows that limit is zero almost surely. Thus \(A=0\) almost surely. This proves the density assertion in the finite case, even under the weaker hypothesis \(\Pr\{A>0\}>0\). The archive obtains [a stronger summability obstruction](../background/942.md) when \(J>0\).
