# One prediction test at one growing height

17 December 2026 · Proposed proof for review

For each prefix length \(t\) in \(W=221121\ldots\) choose one list length \(H\). At every start \(i<t\), take the parities of the first \(H\) iterates beginning at \(i\), under the prefix-sum map \(S\). Use one of two experiments.

1. Fit the digit in each parity class and measure the total reduction in log loss from the fair guess.
2. Fit equality with the next digit in each class specified by the digit and the parity list, and measure the total reduction from probability \(1/3\).

Use natural logs and empirical proportions. The last comparison may use \(W_t\). Denote the chosen total gain by \(G_H(t)\). Both gains are nondecreasing with the list length. For example splitting a class can only improve its maximum likelihood. All limits below concern deterministic counts.

## 1. Testing only powers of two

**Theorem 1.** Either experiment gives an equivalent test for all ordinary canonical word frequencies. The test is
\[
                   G_{H_N}(2^N)=o(2^N)
                 \quad\text{at some } H_N\longrightarrow\infty.     \tag{1}
\]
Equivalently the gain per site tends to zero at every fixed height. This permits different heights at the different powers of two.

Here and below \(\beta\) is the supremum of exponents of ordinary consecutive word lengths with convergence in total variation at **all** large physical prefix lengths. Put
\[
        q=3/2,\quad \chi=\log q+J,\quad b=\log(7/5),\quad
        \gamma=b/\log2,
\]
where \(\chi\) is the [canonical physical growth rate](fair_speed.md).

**Theorem 2.** Fix \(0<\lambda,\sigma\le1\). Suppose at \(t=2^N,\ H=\lfloor\lambda N\rfloor\) either experiment gives
\[
                       1+G_H(t)\le t^{1-\sigma+o(1)}.             \tag{2}
\]
Then
\[
            \boxed{\displaystyle
              \beta\ \ge\ \frac{\chi}
                    {\log q+\max\{\log2/\lambda,\ b/\sigma\}}.}   \tag{3}
\]
In addition \(S^j(x)/(q^j x)\to1\) uniformly in \(0\le j\le C\log x\) through all integer \(x\), for each fixed \(C\).

**Theorem 3.** If (2) holds at **all** integers \(t\), with \(H=\lfloor\lambda\log_2 t\rfloor\), one can replace \(b\) in (3) by \(J\). In this case \(|2S(t)-3t|\le t^{1-\sigma/2+o(1)}\).

These are criteria. We have no proof that (1) or (2) holds for the actual word. The power test with \(\lambda=1\) would necessarily have \(\sigma\le\gamma\), by the [cost at large height](skew_local.md).

## 2. The two gains

Write \(I_m(t),K_m(t)\) for the two scores with \(p=1\) in [the comparison at one cut](skew_local.md). They equal the gains up to absolute constant factors. At a fixed height, ordinary canonical frequencies imply uniform joint digit and phase counts in the limit by [phase reconstruction](phase_frequencies.md). Thus \(I_m(t)=o(t)\), and the single-cut comparison at the last complete run gives \(K_m(t)=o(t)\). A diagonal choice proves (1).

Conversely assume (1). In the first experiment put \(r_N=2^N\). In the second take the largest \(r_N\) with \(S(r_N)\le2^N\). In both cases (6) of the single-cut comparison and refinement give
\[
                     1+I_m(r_N)=o(r_N),\qquad m\le H_N.
\]
For the second experiment one uses \(K_{H_N}(2^N)\) to control \(I_{H_N+1}(r_N)\). Since \(I_0(r)=(2S(r)-3r)^2/r\), in this case \(r_N\sim2^N/q\). Thus always \(r_N\sim c\,2^N\) for \(c=1\) or \(1/q\).

For each fixed \(m\ge1\), (7) of the single-cut comparison implies that the counts of digit and list, divided by \(r_N\), tend to the uniform probabilities. Dropping the digit leaves a uniform list. Apply the [unweighted geometric test](plain_clocks.md), since \(r_{N+1}/r_N\to2\). This proves Theorem 1.

## 3. Converting a power saving at dyadic lengths

Use the same \(r_N\). At \(1\le m\le H\), write \(f\) for the empirical density of the joint counts at \(r_N\) relative to the fair law \(P\) on the \(2^{m+1}\) keys. Write \(M_m=L_m/q^m\) for the physical length of a key divided by the mean and \(Q_m=M_m P\). The [physical graph estimate](physical_gap.md), applied at the shorter height by refinement, gives
\[
             E_{Q_m}(\sqrt f-1)^2
                     \le C(7/5)^m t^{-\sigma+o(1)} .               \tag{4}
\]
This controls both the exceptional long keys and the total physical length without assuming regularity or any concentration hypothesis on lengths. In particular
\[
       \left|\sqrt{S^m(r_N)/(q^m r_N)}-1\right|
                  \le\|\sqrt f-1\|_{L^2(Q_m)} .
\]
Both errors tend to zero uniformly up to \(m=\lfloor d\log t\rfloor\) whenever \(0<d<\min(\lambda/\log2,\sigma/b)\).

This calibration extends to every \(x\) and \(j\le C\log x\) by the [two-sided bracketing argument](dyadic_rates.md). Indeed the model points \(c\,2^N q^k\), with bounded nonnegative \(k\), can bracket any sufficiently large \(x\) at arbitrarily small positive log distances on both sides, by irrationality of \(\log2/\log q\). The actual \(S^k(r_N)\) still bracket \(x\). Apply \(S^j\) to these endpoints for \(j\le d(\log x)/2\), then let the bracketing error decrease. Concatenate a bounded number of such steps to cover any \(C\).

Take \(m=\lfloor d\log t\rfloor\). By (4) and Cauchy–Schwarz, \(E_{Q_m}|f-1|\to0\). Thus the full address law at total physical length \(S^m(r_N)\sim c\,2^N q^m\) tends to uniform in variation. Indeed both laws have uniform offsets within any key they charge. For arbitrary large physical lengths, apply the [geometric conditioning argument](dyadic_rates.md#1-a-direct-test-with-lengths). In that argument the fixed multiplier \(c\) translates the logarithmic grid by a constant. It leaves the net property unchanged. Conditioning back by a bounded number of ancestors reaches every smaller height coefficient than \(d/(1+d\log q)\) at the requested lengths. The [window threshold](sharp_windows.md) gives \(\beta\ge d\chi/(1+d\log q)\). Increase \(d\) to its endpoint to prove (3).

## 4. If every prefix is tested

At any \(t\), the gain assumption controls the digit score \(I_m(t)\) for all \(m\le H(t)\). For the second experiment use \(H(S(t))\ge H(t)\), (6) of the single-cut comparison at \(S(t)\), and projection. In particular the bound on \(I_0\) proves the claimed digit estimate and \(S^j(t)\sim q^j t\) uniformly in **all** \(j\), by summing the relative errors along geometrically increasing arguments.

A useful estimate also works without any rate hypothesis. Put \(U_m(t)=\|\sqrt f-1\|_{L^2(P)}\) for the digit and \(m\) parities at \(t\). Then
\[
  U_m(t)\le U_{m-1}(S(t))
             +C\sqrt{(1+I_m(t))/t},\qquad m\ge1.                 \tag{5}
\]
Indeed the vector of driver counts consists of the two halves \(x,y\) from the single-cut comparison. The vector of output counts is \(c=x+y+Bx\). By (4)–(6) and the comparisons in §2 of that proof, the square roots of \(x,y\) are within \(C\sqrt{1+I_m(t)}\) of \(\sqrt{c/3}\) in Euclidean norm. Stack two copies of the latter. Normalizing both vectors to norm one costs at most twice their distance divided by \(\sqrt t\), by the reverse triangle inequality. The normalized stack has distance \(U_{m-1}(S(t))\) to the uniform square root. At zero \(U_0(t)\le C\sqrt{I_0(t)/t}\).

Iterate (5) up to \(m\le H(t)\). The arguments grow geometrically and all later heights are still allowed. Thus
\[
                          U_m(t)^2\le t^{-\sigma+o(1)}.
\]
For instance one may replace \(\sigma\) by any smaller positive exponent before summing. For \(m=\lfloor d\log t\rfloor\) with \(d<\min(\lambda/\log2,\sigma/J)\) take \(B=\exp((J+\epsilon)m)\), using \(+\infty\) for the second constraint at \(J=0\). On the set \(M_m\le B\) the \(Q_m\) integral of \((\sqrt f-1)^2\) costs at most \(B U_m(t)^2=o(1)\) for small enough \(\epsilon>0\). On \(M_m>B\) the missing mass is at most \(Q_m(M_m>B)=o(1)\) by the canonical physical growth law. Elsewhere use \((1-f)_+\le2|\sqrt f-1|\). Since \(E_{Q_m}f=S^m(t)/(tq^m)\to1\), the entire weighted absolute error tends to zero. The address and conditioning argument of §3, now with \(r_N=2^N\), proves Theorem 3.

There is also a version with no power saving. Suppose \(G_{H(t)}(t)=o(t/(\log t)^2)\) at every length, and the [length martingale is regular](regularity.md). Then (5) gives \(U_m(t)=o(1)\) through \(m\le H(t)\), since there are \(O(\log t)\) terms, each \(o(1/\log t)\) uniformly. The digit estimate is now \(o(t/\log t)\), enough for calibration through \(C\log t\) iterations. Regularity gives uniform integrability of \(M_m\), so one may first hold \(B\) fixed, then send it to infinity. This gives \(\beta\ge\chi/(\log q+\log2/\lambda)\). When \(\lambda=1\) this is the full possible exponent.
