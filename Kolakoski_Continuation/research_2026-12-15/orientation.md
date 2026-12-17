# A signed count for the two orientations

16 December 2026 · Proposed proof for review

Take \(W=221121\ldots\), \(S(t)=\sum_{i<t}W_i,\ q=3/2\). At a site record its place in its run (singleton, first of double or second of double), go to the parent in the run-length row \(W\), and repeat. Write \(z_h\) for the first \(h\) such trits. Keep a signed count in each box, giving a two weight \(+1\) and a one weight \(-1\). Define
\[
   B_h(n)=\sum_{z\in\{0,1,2\}^h}
       \left(\sum_{\substack{i<n\\z_h(i)=z}}(2W_i-3)\right)^2,
   \qquad b_h(n)=\frac{\sqrt{3^h B_h(n)}}{n}.
\]
Thus \(B_0(n)\) is the squared digit discrepancy. At positive heights we compare the two raw digits **at identical trits**. Empty boxes have cost zero. The test does not ask how evenly different trit lists are occupied.

* All ordinary canonical word frequencies hold if and only if \(b_{h(n)}(n)\to0\) at **some one height** \(h(n)\to\infty\).
* Suppose for some \(a>2\) and \(h(n)=\lfloor\log_3(n/(\log n)^a)\rfloor\) we have \(B_{h(n)}(n)=O(n)\). Then the word-length exponent in [the threshold theorem](sharp_windows.md) is as large as possible. We may take **any \(a>1\)** if the [length martingale is regular](regularity.md).
* Uniformly over all heights, for any fixed \(s>0\), a bound \(B_h(n)=O(n^s)\) is equivalent to an \(O(n^s)\) bound for the sum of squared errors of **all the individual address counts**. In particular a linear bound would give a square-root error for the digit and the largest possible word-length exponent.

All bounds on \(n\) in these tests run through all integers. They are open. The [finite scan](orientation_scan.md) deals with the supremum over every height and every prefix up to a specified length. It also compares the two scores at a much longer single prefix.

## 1. A recursion without normalization losses

Write \(N_{d,z}\) for the count with raw digit \(d\) and trits \(z\) in the prefix under consideration, and \(N_z=N_{1,z}+N_{2,z}\). Put
\[
  P_h(n)=\sum_{d,z}\left(N_{d,z}-\frac n{2\cdot3^h}\right)^2 .
\]
Resolving a pair into its sum and difference gives
\[
  2P_h(n)=B_h(n)+\sum_z\left(N_z-n/3^h\right)^2,\qquad
  B_h(n)=2\sum_{d,z} N_{d,z}^2-\sum_z N_z^2.                       \tag{1}
\]
Also \(b_h(n)\) is nondecreasing in \(h\), by Cauchy–Schwarz when merging three signed boxes.

For \(h\ge1\) choose \(t=\max\{j:S(j)\le n\}\), so \(n=S(t)\) or \(S(t)+1\). We have
\[
       P_h(n)\le\frac12 B_h(n)+
           \left(\sqrt{P_{h-1}(t)}+
                    \frac{\mathbf1_{n>S(t)}}{\sqrt2}\right)^2.     \tag{2}
\]
Indeed the trit-only counts at \(S(t)\) are the full \((h-1)\)-address counts at \(t\), with each cell of digit \(d\) copied \(d\) times. A partial final run adds just one to one entry. Center the copied vector at \(t/(2\cdot3^{h-1})\). The Euclidean norm of its error vector is at most \(\sqrt{2P_{h-1}(t)}\). The partial run costs at most one in norm and recentering at the actual mean can only decrease that norm. Equation (1) proves (2). In particular, at an exact cut the previous squared-error sum has coefficient one.

Now \(t\le3n/4\), since the first \(t\bmod3\) letters are twos and each remaining triple sums to at least four. Starting with \(P_0(n)=B_0(n)/2\) and zero counts at \(t=0\), we obtain for \(s>0\)
\[
 \sup_{h\ge0,\,1\le n\le X}\sqrt{P_h(n)/n^s}
   \le\frac{1+\sup_{h\ge0,\,1\le n\le X}\sqrt{B_h(n)/n^s}}
              {\sqrt2(1-(3/4)^{s/2})}.
\]
Use \(\sqrt{x+y}\le\sqrt x+\sqrt y\) in (2). The converse follows from \(B_h\le2P_h\). This proves the uniform power assertion. If \(1\le s<2\), the asserted bound implies total variation of full addresses tending to zero through every \(h\le c\log_3 n\) with \(c<2-s\), by Cauchy–Schwarz. The corresponding ordinary word-length exponent is at least \((2-s)\chi/\log3\), with \(\chi\) as in the threshold theorem.

## 2. A single moving height for fixed words

If \(b_{h(n)}(n)\to0\) with \(h(n)\to\infty\), then \(B_j(n)=o(n^2)\) at each fixed \(j\). Induction in (2) gives \(P_j(n)=o(n^2)\) there. The full address variation \(U_j(n)\) therefore tends to zero. For a fixed word length \(l\), the [tile coupling](sharp_windows.md) bounds the raw variation \(T_l(n)\) by \(U_j(n)+(l-1)q^{-j}\). Take the limits in that order.

Conversely, all ordinary canonical frequencies give uniform full addresses at fixed heights in the limit. To see locality, a bounded collar determines the run containing the mark and the lengths of any fixed finite number of neighboring runs since runs have size at most two. Iterate for a fixed height. The missing collar at the left endpoint has negligible frequency. The canonical full law is uniform, so the finite sum \(b_j(n)^2\) tends to zero for every fixed \(j\). Choosing successively later thresholds for tests \(b_j(n)<1/j\) gives the required moving height. An initial 1 in the classical word affects ordinary raw frequencies only by an endpoint.

## 3. From small signed errors to long addresses

For a more precise estimate take an exact chain \(m_i=S^i(t),\ 0\le i\le h\), with \(t\ge1\). Let \(I_h=E_P M_h\log M_h\), where \(P\) means fair bits (seed first) and \(M_i=L_i/q^i\) is the length martingale. Define
\[
                    V=(1+I_h)\sum_{i=0}^h b_i(m_i)^2 .
\]
There is an absolute constant \(C\) such that
\[
             U_h(m_h)\le C\sqrt V .                               \tag{3}
\]
Here the factor \(I_h\) involves possible dependence between the digit imbalance in a fair tile and its observed orientation. It is bounded under regularity, and is always \(O(h)\).

Use the \(t\) actual top letters, giving each equal mass \(1/t\). On the first \(i\) bits let \(a_i\) be the density of their empirical keys relative to \(P\), so \(a_0=1\). Thus \(a_{i+1}\) reveals the orientation of the \(i\)-tile. Put \(e_i=E_P M_i a_i=m_i/(tq^i)\). Write
\[
    a_{i+1}-a_i=\xi_i v_i,\qquad M_{i+1}/M_i=1+\xi_i u_i,
\]
where \(\xi_i\) is the next fair sign and \(u_i,v_i\) are known before revealing it. Then
\[
  E_P M_i v_i^2=e_i^2 b_i(m_i)^2,\qquad
            e_{i+1}-e_i=E_P M_i u_i v_i.                          \tag{4}
\]
For the first identity the difference of oriented counts at a key occurs, up to sign, at every one of its \(L_i\) offsets. Every height-\(i\) trit string is precisely a key and an offset. The value of \(|v_i|\) is \(2^i/t\) times that absolute count difference. This includes height zero. The second identity follows by averaging over the sign.

With \(Q\) the length tilt at \(h\), the conditional mean of \(\xi_i\) is \(u_i\) for \(i<h\). By the entropy chain rule
\[
        \sum_{i<h} E_Q u_i^2\le 2 I_h .
\]
Indeed the one-step function \(((1+x)\log(1+x)+(1-x)\log(1-x))/2\) dominates \(x^2/2\). By (4) and Cauchy–Schwarz, \(\sum_{i<h}|e_{i+1}/e_i-1|\le\sqrt{2V}\). When \(V\le1/32\), all the \(e_i\) therefore lie between \(1/2\) and 2.

Continue \(Q\) with a fair last sign at \(i=h\), using \(u_h'=0\) there and \(u_i'=u_i\) for \(i<h\). Write
\[
   a_{h+1}-1=\sum_{i=0}^h(\xi_i-u_i')v_i+\sum_{i<h}u_i v_i .
\]
Under this probability the first sum consists of orthogonal martingale differences, with second moment at most \(\sum e_i^2 b_i(m_i)^2\). The second has first absolute moment at most \(\sqrt{2 I_h\sum e_i^2 b_i(m_i)^2}\). Finally the full address density is \(a_{h+1}/e_h\) with the same value at every offset of each type. Thus \(2e_h U_h(m_h)=E_Q|a_{h+1}-e_h|\), where \(E_Q a_{h+1}=e_h\). This proves (3) for small \(V\). Otherwise use \(U_h\le1\).

## 4. How far below the last height to test

For sufficiently large \(n\) take
\[
                 H(n)=\lfloor\log_3(n/(\log n)^a)\rfloor,\qquad a>0 .
\]
Suppose \(B_{H(n)}(n)=O(n)\). For a given \(n\) put \(h=H(n)\) and choose the least \(t\) such that \(m_h=S^h(t)\ge n\). Then \(m_h-n<2^h\) and
\[
      m_i\ge m_h/2^{h-i}\ge n/2^h,\qquad H(m_i)\ge i.
\]
The second inequality follows since \(x/(\log x)^a\) is eventually increasing, and decreasing \(x\) by a factor \(2^{h-i}\) costs at most that factor in the quotient. In particular \(\log m_i\) is comparable to \(\log n\) uniformly. By monotonicity of the normalized signed score, \(b_i(m_i)^2=O((\log n)^{-a})\). Equation (3) and the cost of the last partial tile give
\[
             U_{H(n)}(n)\le
             C\sqrt{(1+I_h)(\log n)^{1-a}}+2^h/n .                \tag{5}
\]
Thus \(a>2\) always suffices, and \(a>1\) suffices for bounded \(I_h\). Also \(a=2\) suffices if the canonical law has almost sure digit balance, since then \(I_h=o(h)\) by [entropy increments](regularity.md) and the limiting variance.

Under any of these conditions \(U_{H(n)}(n)\to0\). This gives every ordinary canonical frequency and \(T_{\lfloor n^\alpha\rfloor}(n)\to0\) for every \(0<\alpha<\chi/\log3\). Indeed the coupled canonical tile has \(\log L_h/h\to\chi\) in physical probability and \(h/\log n\to1/\log3\). Hence the probability that the remaining part of that tile is too short goes to zero. The [threshold theorem](sharp_windows.md) excludes every larger power. These conclusions concern whole word distributions, with no relative approximation asserted for individually rare words.

## Why the information factor occurs

The factor \(1+I_h\) in (3) cannot be removed for general fair-bit martingales, even with all the \(e_i\) equal to one. This observation concerns the proof method. It gives no counterexample within the smooth language.

Fix \(0<u<1/3\), let \(M_0=M_1=1\) and use \(M_{i+1}/M_i=1+u\xi_i\) for \(1\le i<h\) on the fair tree. Let \(a_0=a_1=1\) and
\[
            a_{i+1}=1+\frac{\xi_0}{2h}\sum_{j=1}^i\xi_j
                                \qquad(1\le i\le h).
\]
This martingale lies in \([1/2,3/2]\). Under the length tilt with the last sign still fair, \(\xi_0\) is independent and fair. All \(e_i=1\), and the sum of the squared increments in (4) is \(1/(4h)\). Yet the final variation satisfies
\[
         \tfrac12 E_Q|a_{h+1}-1|\ge u(h-1)/(4h).
\]
In this example \(I_h=(h-1)((1+u)\log(1+u)+(1-u)\log(1-u))/2\). Thus the factor in the squared estimate must be at least of order \(I_h\) in this class. An improvement for the actual word would have to exploit additional structure.
