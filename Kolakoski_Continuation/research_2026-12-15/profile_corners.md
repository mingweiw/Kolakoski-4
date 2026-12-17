# Exact support of the information profiles and two unavoidable corners

15 December 2026

There is a natural quantity intermediate between a word count and a comparison of two probability measures. Sum the larger of one and the expected count of each word in \(P(n)\) draws from the canonical distribution,
\[
             J(n)=\sum_{|w|=n}\max\{1,P(n)\rho[w]\}
                 =P(n)(1+d_n).
\]
Here \(P(n)\) is the full smooth count and \(d_n\) is the [canonical versus uniform distance](word_gap.md). Put \(q=3/2,\ \gamma=\log 3/\log q,\ X=n+3\).

**Conclusion.** Either \(P(n)/X^\gamma\to\infty\) and \(d_n\to1\), or \(J(n)/X^\gamma\) has a continuous, nonconstant, asymptotically log-periodic profile. In the latter case it has a strictly positive jump of the first derivative at **two distinct phases per period**, possibly at others too. In particular the two sequences
\[
                       P(n)/X^\gamma,\qquad d_n
\]
cannot both have finite limits. If the first converges to a finite value, the second oscillates. This does not determine whether the counting profile itself is constant.

The main step is to identify exactly where the limiting probabilities of individual heights and terminal lengths are positive. A change of origin at the central cut of a padded expansion induces a binary shift on the entering colors. This prevents the probabilities required for the two corners from disappearing, even if the limiting lengths have atoms.

## 1. Reference height and support

Use \(A_i,C'_i\) from [the peak estimate](distance_peaks.md), and let
\[
       A=\lim A_i,\quad B=\lim C'_i,\quad
       l=\operatorname{ess\,inf} A,\quad u=\operatorname{ess\,sup} A,
       \quad v=\operatorname{ess\,sup} B .
\]
For the support result assume only [regularity](regularity.md), or equivalently \(A>0\) almost surely. Then \(E A=4,\ E B=5\). Fix a height sequence \(j\to\infty\) with \(X/q^j\to z>0\). At a canonical length-\(n\) word write \(p_e(z)\) for the limiting probability of \(H=j\) and terminal length \(e\) in the [information law](information_profiles.md). Thus height \(j+r\) has limiting mass \(p_e(z/q^r)\). We claim the exact open intervals
\[
  \boxed{\quad p_0(z)>0\iff l/q<z<u,\qquad
                p_1(z)>0\iff l/q<z<v .\quad}                   \tag{1}
\]
One may have \(l=0\) or infinite upper endpoints. In particular each terminal class has consecutive heights in its support.

Put \(f(t)=E(t-A)_+,\ g(t)=E(t-B)_+\). By the two-tree formula,
\[
 \begin{split}
 p_0(z)&=\tfrac23\{f(qz)-2g(qz)+q f(z)\},\\
 p_1(z)&=\tfrac23\{(f(qz)+g(qz))/2-2q f(z)+q g(z)\}.          \tag{2}
 \end{split}
\]
The negative terms make the support difficult to read directly from the marginals.

## 2. Four intervals on one sample

Expand the empty word if \(e=0\) or a fair singleton if \(e=1\) once by padded integration. Call the result \(w\), of length \(d\). Take the outer interval \([0,d)\) and an inner interval \([a,b)\) according to the table. The two intermediate intervals are \([0,b)\) and \([a,d)\).

| Start | \(d\) | \(a,b\) | Inner word | Intermediate words |
|---|---:|---:|---|---|
| Empty | 2 | 1,1 | Empty | Two singletons |
| Letter 1 | 3 | 1,2 | Singleton | Two unequal-letter pairs |
| Letter 2 | 4 | 2,2 | Empty | Two unequal-letter pairs |

On successive fresh colors expand all four inside the same full word. If \(S(i)\) sums the first \(i\) letters, a current interval \([a,b)\) goes to \([S(a),S(b)+2)\). This gives its padded expansion. Its first run color is the global one flipped by the parity of \(a\), so the induced future choices remain fair. Normalize the four lengths plus 4 by \(q^k\) after \(k\) further steps, and denote their limits by \(I,L,R,O\) from inner to outer. The two middle words are individually fair among their two possibilities. We have
\[
                     I+O=L+R,\qquad I<L,R<O\quad\text{a.s.}
\]
The equality holds already before taking limits by subtraction of endpoints. For strictness, a positive gap between like endpoints is replaced by the sum of its letters. It cannot shrink. At each stage with orientation still hidden, at least one of the two choices puts a 2 in the gap, so the length eventually exceeds ten almost surely. A letter with margins of at least three can then be followed by literal integration forever. A three-letter margin expands to at least four, absorbing the possible loss of one site from shifting an endpoint. The letter's descendants have a positive normalized limit by regularity and fresh entering colors. This proves the strict inequality for each of the finitely many gaps.

At \(e=0\) the marginals of \((I,L,R,O)\) are \(A,B,B,qA\). At \(e=1\) they are the equal mixture of \(A,B\) for \(I\), then \(qA,qA,qB\). Thus for \(t=qz\), (2) becomes
\[
 \begin{aligned}
 \tfrac32 p_e(z)
 &=E\{(t-I)_+-(t-L)_+-(t-R)_++(t-O)_+\}\\
 &=E\big[\min(t-I,O-t,L-I,R-I)_+\big].
 \end{aligned}                                                   \tag{3}
\]
Consequently \(p_e(z)>0\) precisely if \(I<t<O\) with positive probability. The [finite check](profile_corners.py) also recovers the actual integer counts by the same four-interval formula. It uses the unnormalized lengths and threshold \(n-1\).

## 3. Why there are no gaps

Use the infinite fair list \(\omega\) of choices, leading with the seed if present. Let \(Y(\omega)=A\) for \(e=0\), and \(Y(\omega)=B\) for \(e=1\). The outer limit is \(qY(\omega)\). After the first expansion select the subinterval \([1,1+e)\), and form the choice list \(T_e\omega\) for this subinterval. At \(e=1\) its leading digit is the first run color in the original integration. For the letter-2 case the inner empty interval is at the right edge of this selected singleton. Therefore
\[
                  I\le Y(T_e\omega)<qY(\omega).
\]
Every new bit at position \(i\) of \(T_e\omega\), numbering from zero, is bit \(i+1\) of \(\omega\) up to a flip depending only on bits 0 through \(i\). Indeed each new entering color is changed by an already determined cut parity. This includes the new seed at \(e=1\). Hence
\[
        \omega\ \longmapsto\
        \big(\omega_0,(T_e\omega)_0,(T_e^2\omega)_0,\ldots\big)
\]
is triangular, invertible and preserves the fair law. It conjugates \(T_e\) to the one-sided fair binary shift. In particular \(T_e\) is ergodic.

If \(\operatorname{ess\,inf}Y<t<q\operatorname{ess\,sup}Y\) and the strict crossing \(Y(T_e\omega)<t<qY(\omega)\) has zero probability, let \(F=\{Y<t\}\). Then
\[
                  T_e^{-1}F\subseteq\{qY\le t\}\subseteq F
\]
up to null sets. The extreme events have the same positive probability. Ergodicity forces that probability to be one, contradicting the upper endpoint. This proves positivity throughout the interval for \(e=0\), and for \(e=1\) above \(\operatorname{ess\,inf} B\). In the remaining case \(l<t\le\operatorname{ess\,inf} B\), the outer limit \(qB\) exceeds \(t\) almost surely while the mixture for \(I\) gives positive probability below \(t\). Outside the intervals in (1) the marginals prohibit the strict crossing. This proves (1), including the boundaries.

## 4. The two derivative jumps

By [the counting dichotomy](dilation.md) and [the overlap bound](word_entropy.md) it remains to treat \(E A^{1-\gamma}<\infty\). In the reference coordinate \(z\), the limit of \(P(n)/3^j\) is
\[
        m(z)=\sum_{i\in\mathbb Z}3^i f(q^{-i}z),
           \qquad m(qz)=3m(z).
\]
This is finite, convex, continuous and strictly increasing. The derivative from the left is positive at each positive \(z\), as is seen from a sufficiently negative index. Let \(z_c\) be the unique solution of \(m(z_c)=c\) for \(c=1,2\).

If \(l>0\), then \(m(l)\le l/2\) by comparison with deterministic length \(l\) in every term. Thus \(m(l/q)\le l/6<1\). When \(l=0\) both roots are automatically positive. If \(u<\infty\), comparison with length \(u\) gives \(m(u)\ge u/2\ge2\). Finally \(m(4)\ge2\) by Jensen, so \(z_2\le4<5\le v\). By (1),
\[
                    p_0(z_1)>0,\qquad p_1(z_2)>0 .            \tag{4}
\]

Write \(D(z)\) for the limiting total variation, continuous by the [uniform-sampling formula](information_profiles.md). In the limiting law the likelihood variable \(R\) has mass \(p_e(z/q^r)\) at \(2^e3^r\) and mean \(m(z)\). Set
\[
  V_c(z)=E(R-c)_+,\qquad L_c(z)=\Pr(R<c),\quad P_c(z)=\Pr(R=c).
\]
These probabilities are continuous by total variation convergence of the height laws. Both \(V_c\) are convex in \(z\). In fact (2) of [the peak proof](distance_peaks.md) gives
\[
 \begin{split}
 V_1(z)&=\tfrac13 g(qz)+\sum_{i\ge-1}3^i f(q^{-i}z),\\
 V_2(z)&=2f(z)+\sum_{i\ge1}3^i f(q^{-i}z).
 \end{split}
\]
For the first formula use \(V_1=m-1+U\), and cancel the earlier levels in \(m\) against the upper excesses in \(U\). The sums of the affine terms converge geometrically. The passages to the limit also follow by subtracting the below-threshold terms from the mean \(m\).

Near \(z_c\) no other likelihood level lies between \(m(z)\) and \(c\). Subtracting the lower tail at \(c\) from that at \(m(z)\) yields
\[
   m(z)(1+D(z))=c+V_c(z)+(m(z)-c)L_c(z)+(m(z)-c)_+ P_c(z).
\]
Let \(\Delta'\) denote right derivative minus left derivative at \(z_c\). The continuous probability factors are multiplied by quantities vanishing there, so no derivative of a probability is needed. We conclude
\[
 \Delta'[m(1+D)]=
     \Delta' V_c+L_c(z_c)\Delta' m+P_c(z_c)m'_+(z_c)>0 .
\]
The strict term follows from (4), and the other terms are nonnegative by convexity. Division by \(z^\gamma\) and passage to log phase preserve the sign of each jump. The two solutions satisfy \(z_1<z_2<qz_1\), so the phases are distinct. The claimed profile for \(J(n)/X^\gamma\) follows.

In particular if \(D\) is constant in this finite regime, the counting function \(m\) must itself have a corner at both roots. Each corner requires an atom of \(A\) on the corresponding geometric grid. Indeed \(m\) is a sum of convex hinges and its positive second derivative measure is the sum of their measures, by local convergence or integration against compactly supported tests. The argument does not assume that the limiting length is atomless.

The [classification theorem](decision.md) applies the two support intervals to the optimal comparison of a canonical word with a uniform sample. It proves sharp changes in the decision probabilities at crossings, even though their difference varies by at most a constant times the reciprocal length.
