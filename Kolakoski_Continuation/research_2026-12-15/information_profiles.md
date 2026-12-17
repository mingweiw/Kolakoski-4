# Centered word information and all its moment profiles

15 December 2026

We give a distributional version of the [counting dichotomy](dilation.md). The proof starts from a finite identity. A change of sampling converts the distribution of word information to a random variable having exactly the same expected excesses as the padded length tree on a geometric set of thresholds. This gives a criterion for **every real order**, including negative orders. It also leads to oscillations that can be proved without showing that the ordinary counting profile oscillates.

Use \(q=3/2,\ \gamma=\log 3/\log q,\ s_*=1-1/\gamma=\log 2/\log 3\). Let \(\rho_n,\nu_n,P(n),H,e\) be as in [the distance theorem](word_gap.md). The length \(n\) is a positive integer. Write
\[
 X=n+3,\quad m=\lfloor\log_q X\rfloor,\quad t=\log_q X-m,\quad
 Z_s(n)=\sum_w \rho_n(w)^s,\quad
 T_s(n)=X^{\gamma(s-1)} Z_s(n).
\]
Thus \(T_0(n)=P(n)/X^\gamma\). We study normalization at a **fixed reference exponent**. For the actual exponents on a logarithmic scale see [the pressure formula](renyi.md).

## 1. A geometric set of exact comparisons

Use \(B_i\) for padded length from the empty word and \(C_i\) for padded length from a fair singleton. Set
\[
       A_i=(B_i+4)/q^i,\qquad B'_i=(C_i+4)/q^i,\qquad
       A=\lim_i A_i,\quad B'=\lim_i B'_i .
\]
These nonnegative martingales have initial means 4 and 5. In particular **\(A\) is four times** the mean-one limit of the pair tree in the counting dichotomy. Call the case \(A>0\) almost surely regular. By [the zero-or-one argument](dilation.md) and [the regularity theorem](regularity.md), either both martingales converge in mean to positive random variables, or both tend to zero almost surely. For the singleton tree this also follows by the prefix couplings \(B_i\le C_i\le B_{i+1}\), using domination for uniform integrability.

At a canonical word put
\[
 V=\frac{(3+e)q^H}{X},\qquad d\widehat\rho_n=V\,d\rho_n,\qquad D=4/V .
\]
By the [direct hinge identity](word_gap.md), \(E_\rho V=1\), so the new law is a probability and \(\widehat E D=4\). For \(a_i=X/q^i\), every \(i\ge0\),
\[
 \boxed{\begin{split}
    \widehat E(D-a_i)_+ &= E(A_i-a_i)_+,\\
    \widehat E(a_i-D)_+ &= E(a_i-A_i)_+ .
 \end{split}}                                                       \tag{1}
\]
Indeed \(a_i V=(3+e)q^{H-i}\). Expectations in (1) only use the separate distributions at each height. There is no assertion of a pathwise identification.

Set \(c_e=(3+e)^\gamma/2^e\), \(p=1+\gamma(s-1)\). Since \(X^\gamma\rho_n(w)=c_e(D/4)^\gamma\),
\[
           T_s(n)=\widehat E\left[c_e^{\,s-1}(D/4)^p\right].        \tag{2}
\]
For example we have the unconditional bounds
\[
             \frac{2^{1/\gamma}}4\ \le\
                  \frac{Z_{s_*}(n)}{n+3}\ \le\ \frac13
                          \qquad (n\ge1).                          \tag{3}
\]
These follow by keeping just the terminal letter count in (2). Equality holds at the lower end for a singleton. This improves the large-\(n\) upper coefficient in (3) of the enumeration proof.

## 2. Trichotomy at the reference normalization

**Theorem 1.** In the regular case the result for \(T_s(n)\) is as follows.

| Power \(p=1+\gamma(s-1)\) | Criterion for a positive continuous one-periodic profile | When this criterion fails |
|---|---|---|
| \(p<0\) | \(E A^p<\infty\) | \(T_s(n)\to\infty\) |
| \(0\le p\le1\) | always | |
| \(p>1\) | \(E A^p<\infty\) | \(T_s(n)\to\infty\) |

Here a profile means \(T_s(n)=f_s(\log_q X)+o(1)\) along **all** lengths. The table includes the borderline of any finite moment domain. At \(s=0\) the condition is the critical inverse moment \(E A^{1-\gamma}<\infty\).

If \(A=0\) almost surely, \(T_s(n)\to\infty\) for \(p<0\) or \(p>1\), and \(T_s(n)\to0\) for \(0<p<1\). At \(p=1\) it equals one and at \(p=0\) we retain (3).

### Upper bounds and integrability

Suppose first that the tree is regular, so \(A_i\) is the conditional expectation of \(A\). For any \(x>0\), use the nearest threshold \(a_i\le x\) or \(a_i\ge x\) as appropriate in (1), and Jensen, to get
\[
 \widehat E(D-x)_+\le E(A-x/q)_+,\qquad
 \widehat E(x-D)_+\le E(qx-A)_+.                                  \tag{4}
\]
For \(x>X\) use \(D\le X\) and the common mean 4. For \(p>1\) integrate the first bound against \(p(p-1)x^{p-2}\,dx\) from zero to infinity. For \(p<0\) integrate the second against the same positive weight. This gives
\[
                     \widehat E D^p\le q^{|p-1|} E A^p .            \tag{5}
\]
The corresponding powers are uniformly integrable when the right side is finite. For \(p>1\), the contribution of \(D>2K\) is bounded by a constant times the integral from \(K\) to infinity. Indeed for each such \(D\) integrate over \(D/2\le x\le3D/4\). For \(p<0\) use \(D<\delta/2\) and integrate over \(3D/2\le x\le2D\) in the integral from zero to \(\delta\). The bounds for \(p=1\) and \(0\le p<1\) follow from (4) and the fixed mean. Also
\[
       \widehat\rho_n(D\le x/2)\le 2 E(qx-A)_+/x\to0
                         \quad(x\downarrow0)
\]
uniformly in \(n\).

### Lower bounds and the singular case

In the regular case take the fixed test points \(x=q^r,\ r\in\mathbb Z\). As \(n\to\infty\), the two neighboring grid indices tend to infinity. Mean convergence of \(A_i\) in (1) and monotonicity give
\[
 \liminf_n \widehat E(D-x)_+\ge E(A-qx)_+,\qquad
 \liminf_n \widehat E(x-D)_+\ge E(x/q-A)_+ .
\]
The argument works for each real \(x>0\) as well. Integrating and applying Fatou shows \(\liminf_n\widehat E D^p\ge q^{-|p-1|}EA^p\) for \(p>1\) or \(p<0\), including infinite integrals. In particular there is no additional bounded-subsequence case for those orders.

If \(A_i\to0\) almost surely, use the first \(a_i\le x\) in (1) for fixed \(x\). We have \(\widehat E\min(D,a_i)=E\min(A_i,a_i)\to0\) by bounded convergence, and \(a_i>x/q\) for large \(n\). Thus \(D\to0\) in probability under \(\widehat\rho_n\). Its mean stays four. This gives convergence of the powers strictly between zero and one to zero in mean, and divergence of the negative moments. For \(p>1\) bounded moments on any subsequence would force uniform integrability and contradict the mean. Now apply (2).

## 3. A formula for every phase in the regular case

For \(a>0\) let
\[
 x(a)=E(a-B')_+-E(a-qA)_+,\qquad
 y(a)=E(a-A)_+-E(a-B')_+ .
\]
For a real phase \(t\) define \(x_r=x(q^{t-r}),\ y_r=y(q^{t-r})\), \(r\in\mathbb Z\). Set
\[
 \begin{split}
  \pi_{r,0}(t)&=\tfrac23(y_{r-1}-x_{r-1}),\\
  \pi_{r,1}(t)&=\tfrac13(2x_{r-1}+y_{r-1}-3y_r).
 \end{split}                                                       \tag{6}
\]

**Theorem 2.** In the regular case, at \(t=\{\log_q X\}\) the canonical law of \((H-m,e)\) differs in total variation from \(\pi(t)\) by \(o(1)\). Every \(\pi(t)\) is a probability on \(\mathbb Z\times\{0,1\}\). Put
\[
             b_{r,e}(t)=(r-t)\log3+e\log2 .
\]
The profiles in Theorem 1 and the Shannon entropy satisfy
\[
 \begin{split}
 f_s(t)&=\sum_{r,e}\pi_{r,e}(t)\exp((1-s)b_{r,e}(t)),\\
 \mathcal H(n)&=\gamma\log X+\sum_{r,e}\pi_{r,e}(t)b_{r,e}(t)+o(1).
 \end{split}                                                       \tag{7}
\]
All centered information moments have the corresponding formulas. On the open interval of finite profiles containing \(s=1\), **all but a discrete set of real orders have nonconstant profiles**. This last assertion does not decide whether the counting profile at \(s=0\) is constant.

**Proof.** By [the two-tree formula](renyi.md), for \(i=m+r\) the scaled hinges are \(E(q^{t-r}-A_i)_+\) and \(E(q^{t-r}-B'_i)_+\). Use \(F_{i+1}/q^i=E(q^{t-r}-qA_{i+1})_+\) for the next empty-word tree. Taking limits along any subsequence with convergent phase gives (6) coordinate by coordinate. Every phase can be approached by rounding \(q^{m+t}-3\).

Under \(\widehat\rho_n\), \(D=4q^{t-r}/(3+e)\) at \(H=m+r\). The uniform bounds in section 2 give tightness in \(r\) at both ends, and under \(\rho_n\) use the density \(D/4\). Hence the limiting arrays have mass one, and the tilted limiting array has entries \(\pi_{r,e}(t)(3+e)q^{r-t}\). The same tightness applies to the limiting laws by taking limits on finite sets. This proves continuity in total variation on \(0\le t\le1\). At \(t+1\) the index \(r\) shifts up by one, preserving \(b_{r,e}\). Compactness of the phase interval proves the approximation at moving phases.

Use (2) and uniform integrability to pass to the first line of (7) in every finite case. The [moment improvement for the fair length martingale](regularity.md) gives \(E A^{1+\epsilon}<\infty\) for some \(\epsilon>0\). For instance the padded length is a weighted sum of literal descendants and future births with the weights given in [the mixture proof](mixture.md). Apply convexity at every finite stage. Thus \(p=1\) is an interior point of the finite range, and the dimensionless information \(-\log\rho_n(w)-\gamma\log X\) has exponential tails uniformly. This gives the second line of (7) and the ordinary moments.

Finally compare \(t=0\) and \(t=1/2\). The sets of possible \(b_{r,e}(t)\) at those phases are disjoint. An intersection would require \(1/2\) to be an integer up to a difference of zero or \(\pm\log_3 2\), which is impossible. The two laws therefore have different Laplace transforms, by uniqueness. The difference of their transforms in (7) is analytic on the strip given by the interior of the real interval of finiteness, including \(s=1\). Its real zeros there are isolated. A constant profile would require such a zero. This proves both the oscillation assertion and Theorem 1.

## 4. Uniform sampling and a strict limsup

If \(E A^{1-\gamma}<\infty\), the corresponding law of \((H-m,e)\) under uniform sampling has the continuous approximation
\[
             \pi^U_{r,e}(t)=\frac{e^{b_{r,e}(t)}\pi_{r,e}(t)}{f_0(t)} .
\]
Indeed the finite likelihood ratio is \(e^{b_{r,e}(t)}/T_0(n)\). Uniform integrability at \(s=0\) proves convergence. The exact total variation of the full laws is that of the two height and terminal-length arrays since both laws are uniform within each class. Thus
\[
      d_n=\tfrac12\sum_{r,e}|\pi^U_{r,e}(t)-\pi_{r,e}(t)|+o(1).
\]
The two relative entropies have profiles \(\log f_0-E_\pi b\) and \(E_{\pi^U} b-\log f_0\) respectively. For the latter the [inverse moment improvement](weak_tails.md) puts \(s=0\) in the interior of the interval of finite profiles.

**Corollary.** Unconditionally,
\[
                         \limsup_n d_n>3-2\sqrt2 .
\]
When \(E A^{1-\gamma}=\infty\) we even have \(d_n\to1\) by the [overlap bound](word_entropy.md). Otherwise take the lengths in the final paragraph of the [gap proof](word_gap.md), with \(P(n)/(2\cdot3^j)\to1/\sqrt2\). Since \(T_0(n)\) is bounded above and away from zero, \(j-m\) stays bounded. Pass to a subsequence with fixed \(j-m\) and convergent phase. If the chord bound were attained in the limit, the limiting canonical law would be supported on \(H=j\) alone. Indeed equality in the chord comparison requires support at its two endpoints \(1/2,1\) for \(R=2^{e-1}3^{H-j}\). The limiting first moment is preserved by the uniform-sampling convergence.

The prefix coupling between the empty and singleton padded trees satisfies \(A<B'\) almost surely in this regular case. To see strictness, at each level the longer word contains the shorter as a prefix. The length of the excess suffix cannot decrease. It increases at the next step with conditional probability at least \(1/2\) since at least one of the two current orientations has a 2 there. Eventually this suffix has at least ten letters. Its next suffix is the integral of the old excess with the first site dropped and the last padded site appended. Consequently one may follow an interior letter with margins of at least three forever. A three-letter margin expands to at least four, sufficient for any one-site loss. The normalized literal descendant length of the chosen letter has a positive limit almost surely, by fresh orientations and regularity. This proves the strict inequality.

If \(z\) is the positive limit of \(X/q^j\), support on \(H=j\) forces \(y(z)=0,\ y(qz)=1\). Since \(A<B'\) and \(E(B'-A)=1\), this would give \(A\ge z\) and \(B'\le qz\) almost surely. Taking conditional expectations implies \(\min A_6\ge z\) and \(\max B'_5\le qz\). But the finite extrema satisfy \(\min A_6<\max B'_5/q\), already by literal generation. This rules out equality.

## 5. A complete finite sweep

[information_profiles.py](information_profiles.py) computes the two distributions and their total variation at **each integer length** from 1 to 1,001,871. Each length hinge is zero up to its first breakpoint and affine after its last. Storing only the intervening integer sums leaves a short list of levels to use at each length. We checked the exact mass, the unit mean of \(V\), and the total against the counting formula throughout. The lower hinge in (1) and the individual cylinder classes agree at all 177 lengths of the [separate calculation](data/cylinder_counts.csv).

The [extrema](data/information_extrema.csv) use bands \(3^j\le P(n)<3^{j+1}\), keeping the first occurrence of any tie. The last band is cut off by the available tree. The empty column refers to \(\widehat\rho_n(e=0)\) under the **changed** law. [Selected lengths](data/information_samples.csv) are available for plotting.

| \(j\) | Lengths tested | Minimum \(d_n\) | First at | Maximum \(d_n\) | First at |
|---:|---:|---:|---:|---:|---:|
|28|255666–383499|0.0558077783|336132|0.2010194450|275480|
|29|383500–575250|0.0558072104|504199|0.2010194541|413222|
|30|575251–862876|0.0558072249|756300|0.2010194601|619834|
|31 (partial)|862877–1001871|0.1765717678|1001871|0.2010194642|929753|

Only the six lengths identified in [the uniform gap theorem](word_gap.md) had distance at most \(1/20\). The proof of that theorem uses literal enumeration through 44 in place of this longer sweep. Closeness of successive extrema in the table gives no error bound for later bands.

## Further consequences

The [peak estimate](distance_peaks.md) proves that \(d_n>1/5\) for lengths of lower density greater than \(1/30\), and improves the limsup bound to \(0.2010194641\). The [support theorem](profile_corners.md) characterizes the positive entries of (6) and shows that the normalized smooth count and the distance cannot both converge to finite limits. Neither conclusion requires deciding regularity first.
