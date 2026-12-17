# When the length martingale keeps its mass

15 December 2026

This note relates a test on **all tile lengths** to a test on multiplicities in the **prescribed word**. The two observations can run on different sequences of heights. We also give a result on negative moments that is useful for [smooth complexity](dilation.md).

## A sufficient pair of observations for the classical digit problem

Write \(q=3/2\), \(D_N=2\cdot3^N\) and \(W=221121\ldots\). For an \(h\)-tile choose its seed digit and successive entering colors independently and fairly. Let \(L_h\) be its length. Let \(\Gamma_N\) be the mean full \(N\)-address multiplicity at a uniform site of \(W[0:D_N]\), as in the [global census](censuses.md). In particular each repeated address of multiplicity \(r\) contributes \(r^2\) to \(D_N\Gamma_N\).

**Theorem 1.** Ordinary half-density holds for \(W\) and \(1W\) if both of the following are true.

1. For some \(a>0\), a fraction bounded below of the \(2^{h+1}\) tile types has \(L_h\ge a q^h\) for **infinitely many** \(h\).
2. \(\Gamma_N=O(N)\) as \(N\to\infty\).

The first observation concerns random colors on one seed. The second uses the actual word. In the first one may use just seed 2. In the second the cap may instead be imposed in probability, or at one lower height per prefix, as explained below. Neither limiting observation is established by our data.

### Two probability measures

Let \(P\) denote fair sampling, \(M_h=L_h/q^h\), \(M_0=1\) and \(dQ_h=M_h\,dP\) on the information \(\mathcal F_h\) of the first \(h\) choices. The seed is choice number one. The last output color is still hidden. If \(U_h\) is the mean digit sign \(2x-3\) in the expanded word, its magnitude is known and its sign is fair up to the possibility of zero. Then
\[
      M_{h+1}/M_h=1+U_h/3,\qquad |U_h|\le1 .
\]
These relations include the seed at height zero. The \(M_h\) are a nonnegative mean-one martingale. Denote its almost sure limit by \(M\). The consistent tilted probabilities define \(Q\) on the infinite choices. Its finite probabilities are the canonical physical weights for complementary pairs, with no loss for the quantities that ignore the terminal orientation.

Set
\[
   A_h=E_P M_h U_h^2,\quad A_0=1,\qquad
   I_n=E_P M_n\log M_n,\quad I'_n=E_P(-\log M_n).
\]
Here \(U_h^2\) is \(\mathcal F_h\)-measurable. The \(A_h\) decrease by conditional Jensen within larger tiles, as in [the pair calculation](phase_gap.md). Equivalently the canonical mark sees \(h\)-tile squared averages with the actual length weights. Put \(z_h=|U_h|/3\). The entropy chain rule, or a direct average over the next fair bit, gives
\[
 I_n=\sum_{h<n}E_Q \frac{(1+z_h)\log(1+z_h)+(1-z_h)\log(1-z_h)}{2},
 \qquad
 I'_n=-\frac12\sum_{h<n}E_P\log(1-z_h^2).
\]
In the first formula the coefficient at degree \(2j\) is \(1/(2j(2j-1))\). For \(j\ge2\) use \(1/12\) and sum the geometric series with \(z_h^2\le1/9\). This proves the finite bounds
\[
 \boxed{\qquad
 \frac{1}{18}\sum_{h<n}A_h\ \le\ I_n\ \le\
                 \frac{49}{864}\sum_{h<n} A_h .
 \qquad}                                                        \tag{1}
\]

## An equivalence and a moment improvement

**Theorem 2.** The following conditions are equivalent.

* \(P\{M>0\}>0\), or equivalently observation 1 of Theorem 1.
* \(M>0\) almost surely and \(E_PM=1\).
* The overlap \(E_P\min(1,M_h)\) has positive infimum.
* The sequence \(I_n\) is bounded, or equivalently \(\sum_h A_h<\infty\).
* The sequence \(I'_n\) is bounded, or equivalently \(\sum_h E_P U_h^2<\infty\).
* There is \(\epsilon>0\) for which
\[
        \sup_n E_P\big(M_n^{1+\epsilon}+M_n^{-\epsilon}\big)<\infty .
                                                                    \tag{2}
\]

The key input beyond martingale convergence is the conditional convexity of the length multiplier from [the archive](../spikes.md). For each finite history through step \(j\), the multiplier \(M_{j+k}/M_j\) is an average over the letters of the current word. Each summand under the fresh bits has the law of \(M_k\). The next color makes every particular input letter fair and the remaining colors at that letter are obtained by passing through the preceding letters, a permutation of phase lists. For any convex \(F\),
\[
 E_P[F(M_{j+k}/M_j)\mid\mathcal F_j]\le E_P F(M_k).                \tag{3}
\]
The same bound holds on each history at a bounded stopping time, with the appropriate remaining horizon.

**Proof.** Almost sure convergence proves the equivalence with observation 1. For the fixed seed 2 version, the expansion of 1 is a prefix of that of 2 with the same colors. Bounded convergence identifies the limit of the overlap, which decreases by concavity. If \(P\{M>0\}>0\), the [zero-or-one proof](dilation.md) for the two fixed seeds gives positivity almost surely and \(E_PM=1\), hence convergence in \(L^1(P)\). The zero-or-one argument uses only finite decompositions into descendant words. It does not use an entropy estimate.

We detail the self-improvement to (2). Choose \(b\in(0,1/2)\) so small and \(B>2\) so large that
\[
   \sup_k P\{M_k<2b\}<1/4,\qquad
   \sup_k E_P(M_k-B/2)_+<1/4 .
\]
The first is possible by almost sure convergence to a positive limit, since then \(\inf_k M_k>0\) almost surely. The second follows from uniform integrability.

Fix a horizon \(n\) and any starting history \(j\le n\). Write \(R_i=M_i/M_j\) for \(j\le i\le n\). By (3) and optional sampling for the convex function \((2b-R_i)_+\), the conditional \(P\)-probability of reaching \(R_i\le b\) by time \(n\) is at most
\[
 b^{-1} E_P(2b-M_{n-j})_+ \le 2P\{M_{n-j}<2b\}<1/2 .
\]
The conditional \(Q\)-probability of reaching \(R_i\ge B\) is at most
\(2E_P(M_{n-j}-B/2)_+<1/2\). Indeed on first crossing, \(R_i\le 2(R_i-B/2)_+\), and at that stop the likelihood under the conditional law is \(R_i\). Apply optional sampling to the last hinge and then (3).

Restart at each crossing. The probability of \(r\) successive downcrossings is at most \(2^{-r}\) under \(P\). The corresponding upcrossing bound holds under \(Q\). The factors of a single step lie in \([2/3,4/3]\). Thus with fewer than \(r\) crossings the entire minimum is at least \((2b/3)^r\) for the downward test, and the maximum is at most \((4B/3)^r\) for the upward test. Geometric summation gives, for some \(\epsilon>0\),
\[
   \sup_n E_P\max_{i\le n}M_i^{-\epsilon}<\infty,\qquad
   \sup_n E_Q\max_{i\le n}M_i^\epsilon<\infty .
\]
Changing measure at \(n\) proves (2).

The two powers in (2) bound both entropies. Conversely a bounded \(I_n\) gives uniform integrability and thus \(E_PM=1\). A bounded \(I'_n\) gives a bounded \(E_P\log^- M_n\) since \(E_P\log^+ M_n\le1\), so Fatou excludes any mass at zero. Formula (1) and its reverse-direction counterpart finish the equivalences.

In particular under observation 1,
\[
                 h A_h\longrightarrow0                           \tag{4}
\]
by summability and monotonicity. This gives the canonical almost sure digit mean by the ergodic theorem on growing enclosing tiles. The converse from that digit mean to observation 1 is not established. In the other case \(M=0\) almost surely and the two sampling measures are mutually singular. Indeed \(Q(M_h\le K)=E_P[M_h\mathbf1_{\{M_h\le K\}}]\to0\) by bounded convergence. Under \(Q\), \(1/M_h\) is itself a nonnegative martingale, so its almost sure limit is zero and \(M_h\to\infty\).

## Transfer to the actual word

Use the [common complete prefix and paired counts](tile_selection.md) of length \(m\) obtained by omitting the incomplete \(N\)-tile. In \(W[0:m]\) let \(p_{N,h}\) be the pair distribution of the containing \(h\)-tile and
\[
       r_{N,h}(u)=\frac{p_{N,h}(u)}{Q_h(u)}
                   =\frac{3^h c_h(u)}{m}.
\]
Here \(c_h(u)\) counts both orientations. Write
\(C_{N,h}=E_{p_{N,h}}r_{N,h}\). For any \(h\le N\) and \(R>0\),
\[
 \max_{0\le n\le D_N}\frac{|\Delta(W[0:n])|}{D_N}
 \le \frac{2^N}{D_N}
     +\min\left\{\sqrt{A_h C_{N,h}},\
           p_{N,h}\{r_{N,h}>R\}+\sqrt{R A_h}\right\}.              \tag{5}
\]
The discrepancy is \(\Delta=\#_2-\#_1\). The end of any partial prefix costs at most \(2^N\). The remaining absolute contribution is at most \(E_p |U_h|\). Apply Cauchy–Schwarz under \(Q_h\), either on all the pairs or only on \(r_{N,h}\le R\), using \(|U_h|\le1\) outside.

For \(h=N\), \(C_{N,N}\le (D_N/m)^2\Gamma_N\). Pairing can only lower the collision statistic relative to the reference, and deleting the incomplete tile cannot increase the unnormalized sum of squares. Thus (4) and (5) prove Theorem 1 by taking \(D_N/3\le n\le D_N\). An initial 1 has no effect on the limit.

More generally choose for each \(N\) a height \(h=h(N)\le N\) tending to infinity, arbitrarily slowly. Replace observation 2 by tightness of **\(r_{N,h}/h\)** under the empirical site law. In (5) take \(R=K h\), send \(N\to\infty\) and then \(K\to\infty\). A bound \(C_{N,h}=O(h)\) suffices. Observation 1 may be checked on a completely different sequence. In particular it follows if both \(C_{N,h}\) and the second collision sum \(T_{N,h}\) in the tile-selection note are bounded on just **one unbounded sequence** of observations with \(h\to\infty\). Indeed by Cauchy–Schwarz
\[
   E_P\min(1,M_h)
     =\sum_u\min(P_h(u),Q_h(u))
     \ \ge\ \frac1{C_{N,h}+T_{N,h}} .
\]
For that application the two bounded sums need to be observed together. In this display \(P_h,Q_h\) are probabilities on the pairs at height \(h\).

## Finite measurements

The [entropy table](data/regular.csv) uses [outward rational checks](verify_regular.py). Each entry in the [tile variance computation](data/phase_certificate.csv) was rounded up once per length with scale \(2^{30}\). Subtracting the largest length from that ceiling sum before division gives a lower bound. Including \(A_0\), we obtain
\[
 \begin{aligned}
 2.636285283533&\le\sum_{h=0}^{30} A_h\le2.636285284989,\\
 0.146460293529&\le I_{31}\le0.149511549728 .
 \end{aligned}
\]
The [second moments](data/moments31.csv) give \(E_P M_{31}^2\le1.283394115882\). By total variation and Cauchy–Schwarz,
\(E_P\min(1,M_{31})\ge 1-\sqrt{E_PM_{31}^2-1}/2\ge0.733826130188\).
By the second moment inequality the fraction with \(L_{31}\ge q^{31}/2\) is at least \(0.194795968678\). These are lower bounds at a single finite height. The point of Theorems 1 and 2 is to specify which limiting measurements would suffice.

## Further comparisons

The [finite restart argument](finite_restart.md) gives explicit entropy upper bounds without assuming regularity. It permits simultaneous growth of the complexity ratio and the classical multiplicities. With a hypothesis on the phase graph, [the two-cutoff argument](thin_gap.md) can convert polynomial moment bounds into uniform bounds and decay of address averages.
