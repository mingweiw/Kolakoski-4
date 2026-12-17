# A lower tail from successive parts of one expansion

15 December 2026

This note connects three questions. How fast can the number of smooth words grow? How much overlap is there between sampling a cut and sampling a site? How large can the digit discrepancy be in the classical word? We give implications with explicit asymptotic scales. They allow a *vanishing* overlap. The hypotheses on its rate of decay, and on counts in the prescribed word, remain open.

## Results

Use \(q=3/2\). Choose a fair seed and then independent fair starting colors. Write \(L_h\) for the length of the resulting \(h\)-tile, \(M_h=L_h/q^h\), and \(U_h\) for its mean digit sign, with sign \(+1\) for 2 and \(-1\) for 1. We use natural logarithms. The two laws and the two statistics of interest are
\[
 \begin{split}
 &P=\text{fair choices},\qquad dQ_h=M_h\,dP,\qquad
    A_h=E_{Q_h} U_h^2,\\
 &\Theta_h=E_P\min(1,M_h)
        =\sum_u \min\left(2^{-h},L_h(u)/3^h\right).
 \end{split}
\]
Here \(u\) ranges over complementary pairs, differing in the last color. \(Q_h\) is the pair law at a uniform canonical physical mark. The sequence \(A_h\) decreases to \(A_\infty\), the mean square of the limiting digit sign average in the canonical stationary law. See [the reverse martingale argument](../background/985.md) or [the finite variance identity](variance.md). In particular, \(A_\infty=0\) means that almost every canonical row has ordinary half-density.

Let \(P_{\rm sm}(n)\) count *all* smooth words of length \(n\), and put \(d_0=\log 2/\log q,\ \gamma=1+d_0\). We will prove the following.

* **A necessary rate for a canonical bias.** If \(A_\infty>0\), there is \(c>0\) such that for all sufficiently large \(h,n\)
\[
  \Theta_h\le\exp(-c\log h\,\log\log h),\qquad
  P_{\rm sm}(n)\ge n^\gamma
      \exp(c\log\log n\,\log\log\log n).                             \tag{1}
\]
In particular either a polynomial lower bound on the overlap or a polynomial-in-\(\log n\) excess factor over \(n^\gamma\) in an upper bound on complexity, on just **one unbounded subsequence**, gives canonical almost sure half-density. A formula below relates \(c\) to the canonical speed.
* **Rates at finite heights.** Along any unbounded sequence with \(\Theta_h\ge h^{-D+o(1)}\), \(D>0\), we have
\[
        A_h\le(\log h)^{-1/D+o(1)} .                              \tag{2}
\]
If instead \(-\log\Theta_h=O(\sqrt{\log h})\), some \(c'>0\) gives \(A_h\le\exp(-c'\sqrt{\log h})\) along those heights.
* **A test solely on the prescribed row.** In \(W=221121\ldots\), take \(D_N=2\cdot3^N\) sites, and let \(\Gamma_N\) be the mean multiplicity of the full \(N\)-address at a uniform site. Retain all complete \(N\)-tiles of this prefix and list their lengths \(l_i\). Define
\[
               R_N=\frac{\sum_i l_i^2}{q^N\sum_i l_i}.
\]
Ordinary half-density in \(W\) and in \(1W\) follows if
\[
       \log\Gamma_N=o(\sqrt{\log N}),\qquad
       \log^+ R_N=O(\sqrt{\log N}) .                               \tag{3}
\]
Every fixed power of \(\log N\) is allowed for both counts. A second sufficient pair is
\(\Gamma_N\le(\log N)^{a+o(1)},\ R_N\le N^{b+o(1)}\)
with \(a,b\ge0,\ ab<1\). These statements concern all sufficiently large \(N\). They do not require tightness of the full-address counts.

The key comparison is (4). Even when a long initial word has been fixed by earlier colors, one of its letters can be sampled so that its descendant has *exactly* the ordinary site law for the next part of the expansion. We will use this separately on successive parts of a **single** expansion.

## A conditional distribution bound

Let \(\mathcal F_j\) reveal the first \(j\) choices, counting the seed first. In particular \(\mathcal F_0\) is trivial. The \(j\)-th output word is known up to complementation, so \(L_j\) and \(U_j^2\) are known. The sign of \(U_j\) is fair under \(P\) conditional on \(\mathcal F_j\), with both outcomes zero if the word is balanced. Thus \(M_{j+1}=M_j(1+U_j/3)\) is a positive martingale with \(M_0=1\). The measures \(Q_j\) define a consistent law \(Q\). Write \(Y_j=\log M_j\).

For any \(j\ge0,\ k\ge1\), on **every** history through \(j\),
\[
 \boxed{\quad Q\{L_{j+k}\le n\mid\mathcal F_j\}
                 \le Q\{L_k\le n\},\quad
 Q\{Y_{j+k}\le b\mid\mathcal F_j\}
                 \le Q\{Y_k\le b+j\log q\} .\quad}                \tag{4}
\]
The two statements are equivalent. To prove them, let \(l=L_j\) and let \(L_k^{(i)}\) be the length of the descendants of position \(i\) of that word through the next \(k\) expansions. Under the conditional fair law each \(L_k^{(i)}\) has the law of \(L_k\). Indeed the color of the current row, still unrevealed, makes this letter fair. Passing through the earlier letters of the row permutes the remaining phase vectors. This is the same mechanism as in [conditional convexity](regularity.md).

The conditional likelihood is \(M_{j+k}/M_j=\sum_i L_k^{(i)}/(lq^k)\). Equivalently, choose \(i\) uniformly, then weight the new choices by \(L_k^{(i)}/q^k\). The chosen length now has law \(Q_k\) and is bounded by \(L_{j+k}\). This proves (4). No independence of the descendants of different letters is used.

Fix a positive real \(R\), and integers \(k_i\ge1,\ s_i=\sum_{a\le i}k_a,\ s_0=0,\ s_m\le H\). Then
\[
 \boxed{\qquad
 \Theta_H\le e^{-R}
       +\prod_{i=1}^m Q\{Y_{k_i}\le R+s_{i-1}\log q\} .
       \qquad}                                                    \tag{5}
\]
Indeed the contribution to \(E_P\min(1,M_H)\) on any path that reaches \(e^R\) is bounded by \(P\{\max_{j\le H}M_j\ge e^R\}\le e^{-R}\). On other paths bound \(\min(1,M_H)\) by \(M_H\) and apply (4) at the indicated times under \(Q\). In general, for \(b\ge0\),
\[
 Q\{Y_H\le b\}\le e^{b-R}
         +\prod_{i=1}^m Q\{Y_{k_i}\le R+s_{i-1}\log q\}.           \tag{6}
\]
This time the contribution from a path that reached \(e^R\) and ended below \(e^b\) is bounded using \(M_H\le e^b\). These are bounds for the *whole history ending at \(H\)* even if \(s_m<H\).

## A relative lower tail on dyadic heights

We prove an absolute constant bound, for \(0<\tau\le1\), with
\(b_0=1/(65536\cdot32\cdot72)\),
\[
    \sum_{\substack{k=8,16,32,\ldots\\ A_k\ge\tau}}
                Q\{Y_k\le b_0 \tau k\}\le C\log(2/\tau).          \tag{7}
\]
The small numerical constant is used only to make the proof explicit.

First, with \(V_k=\sum_{i=0}^{k-1}U_i^2\),
\[
                        E_Q e^{-Y_k/2+V_k/72}\le1 .
\]
In fact the conditional \(Q\)-mean of \((M_{i+1}/M_i)^{-1/2}\) equals the conditional \(P\)-mean of \((1+U_i/3)^{1/2}\), at most \(1-U_i^2/72\) by the square-root inequality. Multiply by \(e^{U_i^2/72}\) and iterate.

Next apply [equation (3) of the variance proof](variance.md) to the odd sign function. At a canonical mark in a \(k=8m\) tile, the entire unmarked output has law \(Q_k\) on pairs. Undoing \(j\) integrations recovers the **same** initial part of its expansion, the \((k-j)\)-tile at the \(j\)-th ancestor. Consequently the law of \(\sum_{m<j\le2m}U_{k-j}^2\) under \(Q\) is exactly that of \(m Z_m\) in that proof. This common upper endpoint is essential. Thus, outside events of total probability at most \(C_1\log(2/\tau)\) summed over the indicated dyadic heights,
\[
          V_k\ \ge\ m Z_m\ \ge\ \frac{m A_{6m}}{4\cdot65536}
                           \ \ge\ \frac{\tau k}{32\cdot65536}.
\]
On this good event, \(Y_k\le b_0\tau k\) costs probability at most \(e^{-b_0\tau k/2}\) by the exponential bound. Its sum over powers of two is \(O(\log(2/\tau))\), by separating \(k\le 1/(b_0\tau)\) from the rest. This proves (7).

## Quantitative decay of variance

Suppose \(A_H\ge\tau>0\). In (5) choose \(k_1\) to be the first power of two at least \(\max(8,2R/(b_0\tau))\). Multiply successive lengths by the first power of two \(B\) at least \(1+2\log q/(b_0\tau)\). Stop at the last \(m\) with \(s_m\le H\). Since \(s_{i-1}\le k_i/(B-1)\), the thresholds in (5) are at most \(b_0\tau k_i\). By monotonicity \(A_{k_i}\ge\tau\). Use (7) and the arithmetic-geometric mean inequality. For \(m\ge1\),
\[
       \Theta_H\le e^{-R}+
                 \left(\frac{C\log(2/\tau)}{m}\right)^m .         \tag{8}
\]
For fixed \(\tau\) take \(R=(\log H)^2\). Then \(m\) is of order \(\log H\) and (8) gives the first conclusion of (1).

For (2) take \(\tau=(\log H)^{-\alpha}\) for fixed \(\alpha>0\) and the same \(R\). Now \(\log B=\alpha\log\log H+O(1)\), \(\log k_1=O(\log\log H)\) and \(m\sim\log H/(\alpha\log\log H)\). Consequently (8) implies
\[
               -\log\Theta_H\ge(1/\alpha-o(1))\log H .
\]
If \(\alpha<1/D\), this is impossible along the given sequence at all sufficiently large \(H\), proving (2). In particular when \(-\log\Theta_H=o(\log H)\) every fixed \(\alpha\) is allowed.

Finally, for \(\tau=\exp(-a\sqrt{\log H})\) with fixed \(a>0\), \(m\sim\sqrt{\log H}/a\), and \(C\log(2/\tau)/m\to C a^2\). Choose \(a\) sufficiently small that \(Ca^2<1/2\) and \((\log 2)/a\) exceeds the given upper bound for \((-\log\Theta_H)/\sqrt{\log H}\). Again (8) is impossible. This proves the stated stretched exponential in \(\sqrt{\log H}\).

## A constant in terms of the canonical speed

Let \(J=\lim E_Q Y_k/k\), the canonical excess log speed from [the length pressure proof](length_pressure.md). The [entropy identity](regularity.md) gives \(J\ge A_\infty/18\). Suppose \(J>0\). We show that for \(b\ge0\) and \(r=H/(b+1)\to\infty\),
\[
 \boxed{\qquad
 \liminf \frac{-\log Q\{Y_H\le b\}}{\log r\,\log\log r}
       \ge \kappa:=\frac{1}{\log(1+\log q/J)} .
 \qquad}                                                         \tag{9}
\]
The same bound holds for \(-\log\Theta_H\) with \(r=H\). A zero probability has negative log \(+\infty\).

First, for any list of increasing integers \(k_i\) with successive ratios at least \(\lambda>1\), and for any fixed \(v<J\),
\[
                     \sum_i Q\{Y_{k_i}\le v k_i\}\le C_{\lambda,v}.
                                                                    \tag{10}
\]
The constant may also depend on the canonical law, and is uniform in the choice of the list. Here is a direct proof. On a canonical row \(x\), let \(G_d(x)=\log(1+U_d(x)/3)\), using the mean sign of the containing \(d\)-tile, and let \(\Phi\) take a mark to its ancestor one level higher. By the successive length ratios, the random variable
\[
                 \sum_{j=1}^k G_{k-j}(\Phi^j x)
\]
has the law of \(Y_k\) under \(Q\). Expand each summand starting from \(G_0\) and adding increments \(G_{\min(2d,k-j)}-G_d\) at \(d=1,2,4,\ldots<k-j\), including \(G_1-G_0\) when \(k-j\ge1\). The initial terms use at most two trits each. At any \(d\), a summand uses only trits \(j,\ldots,j+2d\). Its squared mean in the sense of the second moment is bounded by \(C(A_d-A_{2d})\), by the Lipschitz bound on the logarithm, the reverse martingale identity and the ancestor tilt bounded by \(4/3\). Overlapping windows have at most \(4d+1\) possible starting positions relative to a given one. Disjoint windows are independent. The triangle inequality for centered \(L^2\) norms therefore gives
\[
 \frac{\sqrt{\operatorname{Var}_Q Y_k}}{k}
 \le C\left(k^{-1/2}+\sum_{d<k\ {\rm dyadic}}
                    \sqrt{d/k}\sqrt{A_d-A_{2d}}\right).
\]
The matrix \(\sqrt{d/k_i}\mathbf1_{d<k_i}\) has bounded row and column sums by geometric series. Weighted Cauchy–Schwarz and telescoping show that the squares of the right sides are summable over the list, uniformly. Since \(E_QY_k/k\to J\), Chebyshev's inequality proves (10).

Now choose a real \(B>1+\log q/J\) and \(\log q/(B-1)<v<J\). In (6) set \(R=b+(\log r)^2\) and \(k_i=\lceil t B^{i-1}\rceil\), with \(t=C_B(1+R)\) for a sufficiently large constant depending on \(B,v\). We have
\[
       s_{i-1}/k_i \le 1/(B-1)+(i-1)/(t B^{i-1}).
\]
Hence \(R+s_{i-1}\log q\le v k_i\), and the successive ratios are at least \((1+B)/2\) by increasing \(C_B\) if needed. For the longest such list ending by \(H\), \(m\sim\log r/\log B\), since \(\log(H/t)=\log r+O(1+\log\log r)\). Bound the product by \((C_{\lambda,v}/m)^m\) using (10). The first term of (6) is \(e^{-(\log r)^2}\). Let \(B\) decrease to \(1+\log q/J\) to obtain (9). Equation (5) with \(b=0\) and the same choices gives the overlap assertion.

## Consequences for fair expansions and complexity

For \(s\ge0\),
\[
                P\{Y_H\ge-s\}\le e^s\Theta_H .
\]
Thus under the hypothesis \(J>0\), for every \(0<c<\kappa\), the probabilities that \(M_H\ge\exp(-c\log H\log\log H)\) are summable. Almost surely under \(P\) the reverse strict inequality holds eventually. This also holds for a fixed seed 2, by conditioning on the first bit. For \(0<t<1\) Hölder's inequality on the two sides of \(M_H=1\) gives
\[
       E_P M_H^t\le \Theta_H^t+\Theta_H^{1-t}.
\]
In particular any one of these fractional moments bounded below by an inverse power of \(H\) along a subsequence also forces \(J=0\).

For the count, take any \(0<c<c'<\kappa\) and
\[
 H=\left\lfloor
        \frac{\log n+c\log\log n\,\log\log\log n}{\log q}
      \right\rfloor .
\]
The preceding probability estimate with \(c'\) shows that a fraction tending to one of the \(2^{H-1}\) seed-2 pairs have length at most \(n\). Indeed \(q^H\exp(-c'\log H\log\log H)\le n\) eventually. By [the stabilized count comparison](weak_tails.md), \(P_{\rm sm}(n)\ge n U(n)/1024\) and \(U(n)\) includes all these pairs. Taking logs and letting \(c\uparrow\kappa\) gives
\[
 \boxed{\quad
 \liminf_{n\to\infty}
 \frac{\log P_{\rm sm}(n)-\gamma\log n}
      {\log\log n\,\log\log\log n}\ge d_0\kappa\quad(J>0).
 \quad}                                                          \tag{11}
\]
This proves the second assertion in (1). The much weaker statement that the logarithmic complexity exponent equals \(\gamma\) would allow the excess in (11).

There is a finite rate version. Suppose for all sufficiently large \(n\) that
\(P_{\rm sm}(n)\le n^\gamma(\log n)^{b+o(1)}\), \(b\ge0\). Fix \(a>b/d_0\) and put \(n=\lfloor q^H/H^a\rfloor\). The same comparison now bounds
\[
 2^{-H}U(n)\le1024\,2^{-H}P_{\rm sm}(n)/n
          \le H^{b-a d_0+o(1)} .
\]
The full fair-seed pair count below \(n\) at height \(H\) is at most \(U(n)\). Therefore \(\Theta_H\ge(1-o(1))H^{-a}\), by considering lengths exceeding \(n\). In (2) we may use any \(D>b/d_0\).

## Transfer to the prescribed sequence

Retain the complete \(N\)-tiles of the prefix as above. Write \(m=\sum_i l_i\), and fix a height \(h\le N\). For the pair probabilities \(p_u\) at a uniform site of this complete prefix put
\[
 C=\sum_u p_u^2/Q_h(u),\qquad T=\sum_u p_u^2/P_h(u),\qquad
 R=\sum_u p_u M_h(u)=\frac{1}{m q^h}\sum_{h\text{-tiles}}l_i(h)^2 .
\]
Here \(l_i(h)\) lists the lengths of the \(h\)-tiles, \(P_h(u)=2^{-h}\), \(Q_h(u)=L_h(u)/3^h\), and \(R=R_N\) at \(h=N\). The [two collision sums](tile_selection.md) give
\[
              \Theta_h\ge\max\left\{\frac1{C+T},
                                      \frac1{C(1+R)}\right\}.      \tag{12}
\]
For the first use Cauchy–Schwarz with \(\min(P_h,Q_h)\), since its reciprocal is at most \(1/P_h+1/Q_h\). For the second, apply the same inequality to
\(\sum p_u/\sqrt{\max(1,M_h(u))}\le\sqrt{C\Theta_h}\). By Jensen the sum is at least \(1/\sqrt{1+R}\). One can also replace \(R\) by a quantile. If \(p\{M_h\le K\}\ge\delta\) with \(K\ge1\), then \(\Theta_h\ge\delta^2/(CK)\).

From [the elementary transfer bound](regularity.md),
\[
 C\le (D_N/m)^2\Gamma_N,\qquad
 \max_{0\le n\le D_N}\frac{|\#_2(W[0:n])-\#_1(W[0:n])|}{D_N}
                      \le 2^N/D_N+\sqrt{C A_h}.                  \tag{13}
\]
For the first inequality use also projection of the trit law from depth \(N\) to \(h\), which decreases the collision sum relative to the uniform reference. For the second, keep whole tiles and use Cauchy–Schwarz for the mean of \(|U_h|\) under \(p\).

At \(h=N\) assumption (3) and (12) give \(-\log\Theta_N=O(\sqrt{\log N})\), so (13) tends to zero by the variance rate. For the second test choose \(D>b\) with \(aD<1\). Equation (12) gives \(\Theta_N\ge N^{-D}\) eventually, so (2) implies \(C A_N\to0\). In each case \(m/D_N\to1\), and \(D_N/3\le n\le D_N\) covers every large length. This proves ordinary half-density. In the preceding complexity rate version it likewise suffices to have \(\Gamma_N\le(\log N)^{a+o(1)}\) with \(ab<d_0\).

If the archive's [global tightness condition](../entropy/Half_Depth.md) holds, any of the subsequence tests that give \(J=0\) also gives ordinary half-density. One may use (5) of [the transfer proof](regularity.md) with a fixed cutoff and then let the cutoff tend to infinity. None of these arguments deduces horizontal ergodicity from the digit mean alone.

## Exact finite comparisons

[The verifier](verify_overlap.py) reconstructs the fair-seed length counts using the singleton delay and the [seed-2 length tables](data/seed_hist.csv.gz). It checks the conditional inequality (4) on every history for every split through height 13 in the extended test. The two conditional distributions are evaluated by sorting literal lengths, weighting each by itself and checking cumulative mass at every jump. This gives 196,610 comparisons, counting ties. For the analytical proof all thresholds are covered by the mixture argument.

At height 31 the [overlap table](data/overlap.csv) gives
\[
 \Theta_{31}=\frac{1029984598136871140132904}{1326443518324400147398656}
       \ge 0.776500909317,\qquad
 0.959438116946\le E_P\sqrt{M_{31}}\le0.959438116947 .
\]
In that row the bounds from (12) in the prescribed prefix are \(0.291968647810\) and \(0.291969418936\), rounded down. The observed \(R_{31}\) is at most \(1.283392683507\). The canonical overlap \(\Theta_{31}\) and the [overlap within the prescribed word](speed.md) happen to be close. Their definitions and attribution are different. Each number here is finite, and no rate of decay follows from it.
