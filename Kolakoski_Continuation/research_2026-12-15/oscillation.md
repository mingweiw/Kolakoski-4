# Oscillation of the normalized smooth-word count over millions of scales

15–16 December 2026

Write \(P(n)\) for the number of **all** binary smooth words of length \(n\), \(q=3/2\), \(d=\log 2/\log q\), \(\gamma=1+d\), and
\[
          R(x)=\frac{P(x)}{(x+3)^\gamma},\qquad
          p_m=\operatorname{round}\big((57/8)q^m-3\big).
\]
Extend \(P\) to real arguments by linear interpolation. Use the following conclusions separately.

* **Finite, unconditional.** At every \(m\ge30\), \(R(p_m)>0.051352\). For every \(30\le m\le5\,700\,000\) there is an integer \(p_m<n<p_{m+1}\) with \(R(n)<0.0512\). This proves repeated oscillations of a fixed size out past word length \(10^{1\,000\,000}\) by a bound, without generating those words.
* **Infinite, unconditional.** One has \(\limsup R(n)>0.0513523\). If \(R(n)\) converges to a finite limit, the negative moment in (1) below must be greater than \(1.0315\). Its value at generation 30 is less than \(1.0056\). No general upper bound on its limit is assumed.
* **Infinite, conditional.** Suppose that the [odd phase gaps](phase_gap.md) satisfy \(\delta_j\ge1/20\) for all \(j\ge200\). Then the periodic counting profile exists, is nonconstant, and
\[
           \liminf_{n\to\infty} R(n)<0.05008,\qquad
           \limsup_{n\to\infty} R(n)>0.0513523 .
\]
The spectral hypothesis is open. These infinite bounds also hold with \(n^\gamma\) in the denominator. The finite bounds use \(n+3\) as displayed.

## Integrate once around a period

In the [dilation proof](dilation.md) let \(B_j\) be the length on the fair padded branch from \(12,21\), and put
\[
        X_j=(B_j+4)/(6q^j),\quad X=\lim X_j,\quad
        M_j=E X_j^{-d},\quad M=E X^{-d}.                             \tag{1}
\]
Here \(X_j\) has mean one, with pairs of complementary words still unresolved at the current generation. Set \(X_j=1\) for \(j<0\).

For \(x=6q^{m+t}-3\) use the exact expression
\[
       R(x)=\frac{2}{6^d}\sum_{k\in\mathbb Z}
                 2^{k-t}E(1-q^{k-t}X_{m+k})_+ .
\]
The formula works for any real \(t\) with \(x\ge1\), by reindexing. Replacing every variable inside the expectations by the same \(X_J\) gives a periodic function \(F_J(t)\). The replacement by 1 is a lower bound by Jensen. With \(z=q^t\in[1,q]\), the lower bound is
\[
                    F_0(t)=\frac{2(2-q/z)}{(6z)^d}.
\]
It exceeds \(0.051352\) on \(1.187\le z\le1.188\). Only the two endpoints need checking since the derivative changes sign at most once, from positive to negative. This interval covers the rounding at \(p_m\). Taking \(z=1.1887\) and rounding at increasing heights gives the stronger limsup bound by continuity.

For an **upper** bound on one scale interval suppose that every generation after \(J\) gives zero contributions throughout that interval. For all other terms the convex hinge increases in expectation on replacing \(X_{m+k}\) by \(X_J\), by the martingale property. The omitted terms on the new side are nonnegative. Hence \(R(6q^{m+t}-3)\le F_J(t)\) there. One also has
\[
 \begin{aligned}
 F_J(t)&=E\big[X_J^{-d}F_0(t-\log_q X_J)\big],\\
 \int_b^{b+1}F_J(t)\,dt&=c M_J,\qquad
 c=\frac{2}{6^d}\left(\frac1{\log2}-\frac1{\log3}\right)
           <0.0497801 .                                           \tag{2}
 \end{aligned}
\]
Choose \(b=\log_q(19/16)\) so the two ends are the unrounded peaks. If \(c M_J<a<0.051352\), the minimum of \(R\) on this interval is strictly below \(a\) and is attained at an interior integer. Indeed, where \(P\) is linear with positive slope the sign of \(R'\) is that of a decreasing affine function, precluding a strict interior dip. The integer is also strictly between the rounded peaks since those both exceed \(a\).

In the infinite case the [dilation theorem](dilation.md) gives divergence to infinity when \(M=\infty\). Otherwise the limit along phases is the continuous periodic function obtained using \(X\) in (2). Its average is \(cM\). Integer arguments approach every phase, so a finite limit would have to be at least the lower bound from \(z=1.1887\), giving \(M>1.0315\).

## Finite bounds on the moment

Let \(V_j=\Delta_j/(B_j+4)\), where \(\Delta_j\) is the signed excess of 2's in the padded word at step \(j\). The two equally likely next multipliers of \(X_j\) are \(1\pm |V_j|/3\).

At height 30 the [histogram](data/strong_hist.csv.gz) gives \(B_{30}+4\ge1\,001\,874\) and \(X_{30}\ge0.87\). Use Taylor's formula at 1 on \(X_{30}^{-d}\), keeping the second and third centered moments and bounding the fourth term by
\[
           \frac{d(d+1)(d+2)(d+3)}{24\cdot0.87^6}
                            E(X_{30}-1)^4 .
\]
The constant term is 1 and the linear term integrates to zero. This gives \(M_{30}<1.0056\).

All padded words embed in smooth rows by the positive cylinder formula. The [height-28 interval estimate](smooth_bound.md) gives
\[
 \begin{aligned}
 |V_j|&\le1/8192+3071/(B_j+4),\\
 B_{j+1}+4&\ge(q-1/16384)(B_j+4)-3071/2 .
 \end{aligned}
\]
Subtract the positive fixed point of the affine lower map and iterate from 30. It follows that
\[
  X_j\ge0.86(1-1/24576)^j \quad (j\ge30),\qquad
  |V_j|\le
  \begin{cases}0.0033&j\ge30,\\1/8191&j\ge64.\end{cases}          \tag{3}
\]
For either bound, the averaged second derivative estimate at 1 gives
\[
       M_{j+1}-M_j\le0.26\, E X_j^{-d} V_j^2 .                    \tag{4}
\]
Indeed \(d(d+1)(1-0.0033/3)^{-d-2}/18<0.26\).

Set \(J=5\,701\,000\). At \(m\le5\,700\,000\), (3) gives \(B_j+4>6q^{m+2}\) for \(j>J\). Thus the truncation required for (2) applies. Equations (3) and (4) give
\[
       c M_J\le c\cdot1.0056
           \exp\left(0.26(34\cdot0.0033^2+J/8191^2)\right)
                       <0.0512 .
\]
This proves the asserted dips. The peak estimates do not require any truncation.

## A conditional tail estimate

Assume the gap condition stated at the beginning. Write \(A_i\) for the physical mean square of the digit sign averaged over **literal** \(i\)-tiles. Then [the explicit spectral estimate](spectral_decay.md) gives \(A_i\le8000^{-2} e^{-2\lambda i}\) for \(i\ge100\), where \(\lambda=1/15000\). For \(0\le i<100\) use 1.

In the padded word the two original letters and the two new flanks inserted at each subsequent time have disjoint literal descendant intervals. Each such letter is marginally fair at birth, including the right flank since the length of its parent word is known before the color is selected. At each subsequent expansion its descendants receive a fresh fair entering color, up to the flip determined by preceding letters. Thus the expected contribution \(\Delta^2/L\) from the descendants of a single such letter born at step \(s\) is \(q^{j-s}A_{j-s}\). Apply Cauchy–Schwarz to the sum of discrepancies, using their descendant lengths. This gives
\[
     E X_j V_j^2 \le \tfrac13\sum_{s=0}^j q^{-s}A_{j-s}
                \le7900^{-2}e^{-2\lambda j}\qquad(j\ge200).
\]
The part with \(j-s<100\) is at most \(q^{99-j}\). The other part is bounded by the geometric sum with ratio \(e^{2\lambda}/q\).

Put \(a=2\lambda-2.71/24572>0\). Combining (3), (4) and the preceding estimate, and using \(-\log(1-1/24576)<1/24572\), we obtain by Fatou
\[
 M\le 1.0056\exp\left(0.26(34\cdot0.0033^2+136/8191^2)\right)
            +\frac{0.26}{0.86^3\cdot7900^2}(1+1/a)<1.006 .
\]
The constant \(1+1/a\) bounds the sum of \(e^{-aj}\) by the integral test. Thus \(cM<0.05008\), proving the conditional conclusion.

[verify_oscillation.py](verify_oscillation.py) uses integer histogram moments, rational logarithm enclosures and an exponential series with an upper remainder. It checks the finite comparisons and the numerical implication of the spectral assumption separately.
