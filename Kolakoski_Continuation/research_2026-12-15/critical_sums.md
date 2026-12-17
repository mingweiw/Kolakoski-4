# Sums at the two critical growth rates of a length moment

16 December 2026 · Proposed proof for review

Use the [fair seed and fair colors](fair_speed.md), with law \(P\), and write \(L_j\) for the length after \(j\) integrations, \(L_0=1\). On the first \(j\) bits, including the seed and leaving the last orientation hidden, the tilted law \(Q\) has density \(M_j=L_j/q^j\), where \(q=3/2\). Use
\[
      \Psi(t)=\lim_n n^{-1}\log E_P L_n^t \quad(0\le t\le1).
\]
This agrees in that range with the [pressure from seed 2](length_pressure.md). By convexity, \(\Psi(t)\le t\log q\). Throughout §§1–2 suppose there is strict inequality at an interior point, hence at every interior point. Whether this happens is open here.

## 1. Bounds for whole sums

For \(0<t<1\) put
\[
      b=\Psi(t)/t,\qquad c=(\log q-\Psi(t))/(1-t).
\]
Thus \(b<\log q<c\). Consider the random series
\[
        S_b=\sum_{j\ge0} L_j e^{-bj}\quad\text{under }P,\qquad
        T_c=\sum_{j\ge0} e^{cj}/L_j\quad\text{under }Q .
\]
Define the largest contact orders by
\[
 \begin{aligned}
 p_b&=\max\{p\in[0,1]:\Psi(p)=pb\},\\
 r_c&=\max\{p\in[0,1]:\Psi(1-p)=\log q-pc\}.
 \end{aligned}
\]
These belong to \((0,1)\). They are \(t,1-t\) respectively except possibly for straight segments of the graph from its endpoints.

**Theorem.** Both series are finite almost surely under their indicated laws, with
\[
 \begin{aligned}
 P\{S_b>z\}&\le C_b z^{-p_b}, &\qquad
       \lim_{z\to\infty}\frac{\log P\{S_b>z\}}{\log z}&=-p_b,\\
 Q\{T_c>z\}&\le C_c z^{-r_c}, &
       \lim_{z\to\infty}\frac{\log Q\{T_c>z\}}{\log z}&=-r_c
                       \qquad(z\ge1).
 \end{aligned}                                                    \tag{1}
\]
The exponents in the limits are unchanged if the sums are replaced by the suprema of their terms. Each sum has finite positive moments at orders below the indicated exponent and infinite moments above it. At equality we give the displayed upper tail bound, without asserting divergence of the moment.

This is useful even at the typical speeds. For instance a straight segment from 0 of slope \(u=\Psi'_-(0)\) gives \(b=u\). Then exponential-rate estimates alone give no summability at all. A straight segment ending at 1 with slope \(\chi=\Psi'_+(1)\) likewise gives \(c=\chi\). The derivative at zero from the left is always taken with the seed-2 pressure.

**Proof.** Let \(V_j\) be the summand in either problem, with law \(\mathbb P=P\) or \(Q\), and let \(p=p_b\) or \(r_c\). In both cases \(V_0=1\) and
\[
 \mathbb P\{\sup_j V_j\ge y\}\le y^{-p}\quad(y\ge1),\qquad
 E_{\mathbb P}[V_{j+1}\mid\mathcal F_j]=a V_j,\qquad
 V_{j+1}\le D V_j .                                               \tag{2}
\]
The first bound is the [stopping argument](stopped_pressure.md) at the largest contact, using \(1-r_c\) there for the tilted law. For the fair series take \(a=q e^{-b},D=2e^{-b}\). For the tilted one take \(a=e^c/q,D=e^c\), since \(M_j^{-1}\) is a \(Q\)-martingale. In each case \(a>1\).

Let \(\tau\) be the first \(j\) with \(V_j\ge z\). For every integer \(n\ge1\),
\[
   (a-1) E_{\mathbb P}\sum_{j<\tau\wedge n} V_j
       =E_{\mathbb P} V_{\tau\wedge n}-1
       \le D E_{\mathbb P}\min(z,\sup_j V_j)
       \le D z^{1-p}/(1-p).                                      \tag{3}
\]
The equality telescopes the drift with the predictable indicator of \(j<\tau\wedge n\). On paths with no crossing take \(n\to\infty\) and apply Markov. Adding the crossing probability gives (1) with
\[
                     C=1+\frac{D}{(a-1)(1-p)} .
\]
This step retains the same power as the maximum bound even though there are infinitely many terms.

## 2. Sharpness of the exponents

In either case put \(K(s)=\lim_n n^{-1}\log E_{\mathbb P}V_n^s\) on \([0,1]\). It equals \(\Psi(s)-sb\) or \(\Psi(1-s)-\log q+sc\). Thus \(K(p)=0\), \(K(s)>0\) for \(p<s\le1\). Fix a differentiability point \(s\) strictly between \(p\) and 1. Then \(v=K'(s)>0\). Under the finite probability tilted by \(V_n^s/E_{\mathbb P}V_n^s\),
\[
                |\log V_n/n-v|<\epsilon
\]
has probability tending to one. This follows by exponential Markov bounds using \(s\pm\delta\) and differentiability. On the displayed event the original probability is therefore at least \(\exp(n[K(s)-s(v+\epsilon)+o(1)])\). Choose \(0<\epsilon<v\) and \(n=\lfloor\log z/(v-\epsilon)\rfloor+1\). This gives the lower bound on the log tail exponent for the supremum
\[
          \liminf_{z\to\infty}
             \frac{\log\mathbb P\{\sup_j V_j>z\}}{\log z}
                  \ge \frac{K(s)-s(v+\epsilon)}{v-\epsilon}.
\]
Let \(\epsilon\downarrow0\), then take differentiability points \(s\downarrow p\). The bound is at least \(-p\) in the limit. The upper bounds on both tails prove (1).

## 3. A consequence for the two typical speeds

With \(m_j=E_P\log L_j\), \(n_j=E_Q\log L_j\), the following necessary tests include the case that the rates coincide:
\[
\begin{aligned}
 &\Psi(t)=tu\ \text{at some }0<t<1,\quad
       \sum_{j\ge0}\exp(m_j-ju)=\infty
      &&\Longrightarrow\quad u=\log q,\\
 &\Psi(1-t)=\log q-t\chi\ \text{at some }0<t<1,\quad
       \sum_{j\ge0}\exp(j\chi-n_j)=\infty
      &&\Longrightarrow\quad \chi=\log q .
\end{aligned}                                                       \tag{4}
\]
In the second case almost every horizontal ergodic component of the canonical law has mean digit \(3/2\). In the first case the same additional conclusion holds under a uniform positive phase gap, as shown below.

Indeed if the indicated speed differs from \(\log q\), the strict inequality assumed in §1 is automatic. For either sum there, convexity of log-sum-exp gives
\[
     \sum_{j\le n} \exp(E_{\mathbb P}\log V_j)
         \le \exp E_{\mathbb P}\log\sum_{j\le n} V_j
         \le \exp((\log C+1)/p)
\]
by integrating the logarithmic tail in (1). Send \(n\to\infty\), proving (4). The identification of \(\chi=\log q+J\) and the equality case are from [the component formula](../background/985.md).

In particular let \(\delta_j\) denote the [odd graph gaps](phase_gap.md). Then
\[
  \boxed{\qquad
      \inf_j\delta_j>0,\qquad \sum_{j\ge0} e^{m_j-ju}=\infty
               \quad\Longrightarrow\quad u=\chi=\log q .
           \qquad}                                                \tag{5}
\]
A sufficient second condition is \(ju-m_j\le\log(j+1)+O(1)\) eventually. The [logarithmic phase estimate](phase_log.md) gives the first contact in (4) at \(t=\inf_j\delta_j/100\). Hence \(u=\log q\). Also \(\log L_j-m_j\) is tight under \(P\), uniformly in \(j\). For seed 2 this follows from that estimate and the bounded difference between the two seed expectations. For seed 1, use tightness at seed 2 and the nonnegative coupled log difference of mean at most \(2\log q\).

Consequently, for some \(a>0\) we have \(P\{L_j\ge a e^{m_j}\}\ge1/2\) at every height. Average these event indicators with deterministic weights \(e^{m_j-ju}\). The expectations are at least \(1/2\), so the limsup is positive with positive probability. Thus \(\sum_j M_j=\infty\) with positive probability. By [the single-path argument](one_path.md) this implies \(J=0\), proving (5). This conclusion concerns the canonical law. To conclude ordinary half-density for \(W\) one may in addition use [global tightness](../entropy/Half_Depth.md).

Conversely, under the uniform gap, \(u<\log q\) would imply
\[
       \sum_{j\ge0} L_j e^{-ju}<\infty \quad P\text{-almost surely},
       \qquad \sum_{j\ge0} e^{m_j-ju}<\infty .
\]
The random sum assertion also holds simultaneously from every fixed finite input word, with the same colors. Each of its finitely many letters receives a fair future by a triangular permutation, and the two fixed seeds inherit almost sure statements by conditioning.

The [finite checks](verify_drift.py) use exact rational arithmetic to test the stopping identities for both measures, including the change of density at crossings.
