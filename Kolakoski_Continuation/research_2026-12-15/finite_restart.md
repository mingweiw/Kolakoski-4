# From short tiles to an upper bound on physical entropy

16 December 2026

This argument is finite at each height. A bound on the **short** end of the length distribution controls the logarithm of the **long** lengths seen from a physical site. It gives a power tradeoff between the full smooth complexity and the repetition count in the prescribed sequence. No spectral hypothesis enters the argument.

Write \(q=3/2\), \(d=\log2/\log q\), \(\gamma=1+d\). Let \(P(n)\) count all length-\(n\) smooth words. At height \(H\) choose a fair seed digit and independent fair entering colors. Let \(M_H\) be the literal length divided by \(q^H\), \(U_H\) its average digit sign, and
\[
 I_H=E[M_H\log M_H],\qquad A_H=E[M_H U_H^2],\qquad
 \Theta_H=E\min(1,M_H).
\]
Write \(X_H\) for the corresponding normalized length with **fixed seed 2**, and \(C_{H,s}=E X_H^{-s}\) for \(s>0\). The fixed seed removes an initial delay consisting of singleton runs.

## Bounds

For every \(H\ge1\) and \(s>0\),
\[
 \boxed{\quad
 \frac{H A_H}{18}\ \le\ I_H\
 \le\ \min\left\{
    4(2C_{H,s})^{1/s}\log(16/3),\
    \frac2{\Theta_H}\log\frac8{3\Theta_H}
                 \right\} .\quad}                                 \tag{1}
\]
With \(n\ge q^H\) an integer one has
\[
              C_{H,d}\le1+2048\,P(n)n^{-\gamma}.                  \tag{2}
\]
In particular if \(P(n)=O(n^\gamma(\log n)^b)\) then
\(A_H=O(H^{-1+b/d})\). This is useful for \(0\le b<d\). The [longer argument for small overlap](overlap.md) gives conclusions also for arbitrarily large \(b\). The two estimates have different ranges of strength.

In \(W=221121\ldots\), sample a site uniformly in \([0,D_N)\), \(D_N=2\cdot3^N\). Let \(n_N\) be the number of occurrences of its full \(N\)-address there, including itself, and \(\Gamma_N=E n_N\). Put \(l_N=\lceil q^N\rceil\). Either one of the following suffices for ordinary half-density in \(W\) and \(1W\).
\[
 \begin{aligned}
 &n_N\big(P(l_N)/l_N^\gamma\big)^{1/d}=o(N)
                      &&\text{in probability},\\
 &n_N\,\Theta_N^{-1}\log(8/(3\Theta_N))=o(N)
                      &&\text{in probability}.
 \end{aligned}                                                     \tag{3}
\]
An average bound with \(\Gamma_N\) in place of \(n_N\) also suffices. For example, a sufficient pair of power bounds is
\[
 \Gamma_N\le N^{a+o(1)},\qquad
 P(n)\le n^\gamma(\log n)^{b+o(1)},\qquad a+b/d<1.
\]
These are hypotheses on growth. The finite data do not establish them. In the bounded case \(b=0\) with an actual constant factor on \(P(n)/n^\gamma\), [regularity and summability](regularity.md) allow even \(\Gamma_N=O(N)\).

## Likelihood and successive crossings

Let \(\mathbb P\) be the fair law. Reveal the seed and successive colors one at a time, leaving the last orientation of the current word hidden. At zero nothing is known. The martingale \(M_j\), starting at 1, has next multiplier \(1\pm |U_j|/3\) with the two signs equally likely. Write \(\mathbb Q\) for the law with density \(M_H\) through time \(H\). The first inequality of (1) follows from the [entropy increment](regularity.md) and the decrease of \(A_j\).

Condition at any time \(j<H\) and put \(k=H-j\), \(R_i=M_i/M_j\) for \(j\le i\le H\). On this history, sample one of the letters of the current word uniformly under the fair law. Let \(Y\) be its descendant length through the remaining \(k\) integrations divided by \(q^k\). Its letter is fair since the final orientation is hidden. The later colors at that letter are fair since earlier letters act by permutations. Thus \(Y\) has the law of \(M_k\), and given all future colors its average over the auxiliary position is \(R_H\). The conditional density of the future under \(\mathbb Q\) is \(R_H\).

For \(B>1\) let \(E_B\) denote the event that \(R_i\) **never reaches** \(B\) by \(H\). We have \(\mathbb P(E_B^c)\le1/B\) by the martingale inequality. Suppose that on every history the conditional \(\mathbb Q\)-probability of \(E_B\) is at least \(p>0\). Restart this same test relative to the current value every time a crossing occurs. Each overshoot is bounded by the factor \(4/3\), and the conditional statement applies at the crossing times by partition over their finitely many possible values. If \(Z\) counts the crossings then
\[
 \mathbb Q\{Z\ge r\}\le(1-p)^r,\qquad
     \max_{i\le H}\log M_i\le (Z+1)\log(4B/3).
\]
It follows that \(I_H=E_{\mathbb Q}\log M_H\le p^{-1}\log(4B/3)\). The displayed geometric bound also controls upward excursions at times chosen after inspecting the path.

For the first upper bound take \(B=4\). In the conditional fair experiment the event \(E_4\) **and** the sampled letter being 2 has probability \(v\ge1/4\). Call this event \(G\). Since \(X_k\) is a martingale from time 1, \(C_{k,s}\le C_{H,s}\). By conditional Jensen,
\[
 \begin{aligned}
 \mathbb Q(E_4)&= E_{\mathbb P}[Y\,\mathbf1_{E_4}]
     \ \ge\ v E_{\mathbb P}[Y\mid G]\\
 &\ge v\left(\frac{E_{\mathbb P}[Y^{-s}\mathbf1_G]}v\right)^{-1/s}
     \ \ge\ v(2v/C_{H,s})^{1/s}
     \ \ge\ \tfrac14(2 C_{H,s})^{-1/s}.
 \end{aligned}
\]
Only the half of the experiment with sampled letter 2 was used to bound the negative moment. No independence of \(E_4\) and that letter is needed.

For the second upper bound take \(B=2/\Theta_H\). By concavity of the minimum, \(E_{\mathbb P}\min(1,R_H)\ge\Theta_k\ge\Theta_H\). Removing the paths that hit \(B\) costs at most \(1/B\) here. Thus \(\mathbb Q(E_B)\ge\Theta_H/2\), completing (1).

A third option uses the reverse entropy \(I'_H=E_{\mathbb P}[-\log M_H]\). Conditional Jensen gives \(E_{\mathbb P}[-\log R_H]\le I'_H\) on every history. With \(v=\mathbb P(E_B)\), the binary relative entropy inequality gives
\[
             I'_H\ge v\log(1/\mathbb Q(E_B))-\log2 .
\]
Taking \(B=2+I'_H\) and using \(v\ge1-1/B\) gives
\(I_H\le 2e\,e^{I'_H}\log(4(2+I'_H)/3)\).

## Passing to word counts and prefixes

On the seed-2 tree stop at \(T\), the first height with \(L_T>n\), where \(L_j=q^jX_j\). The stopping time has a finite deterministic upper bound, by uniform growth from seed 2. On the event \(T>H\), conditional Jensen at \(H\) gives an upper bound for the contribution to \(C_{H,d}\) by the corresponding contribution at \(T\). On \(T\le H\), \(X_H\ge n/q^H\ge1\). Thus
\[
 C_{H,d}\le1+E X_T^{-d}
        \le1+2\,n^{-d}\mathcal U(n).
\]
Here \(\mathcal U(n)\) is the number of leaves of the first longer cut of the tree of complementary pairs. Each leaf at height \(t\) has probability \(2^{1-t}\) and \(q^{td}=2^t\). By [the short-tile comparison](weak_tails.md), \(n\mathcal U(n)\le1024 P(n)\). This proves (2).

Finally remove the terminal partial \(N\)-tile from \(W[0:D_N]\). On the remaining interval the empirical density of an oriented \(N\)-address relative to uniform equals its count there times the factor \(D_N\) divided by the retained length. This factor tends to 1 and the count is at most \(n_N\) at every retained site. The average of the absolute tile means over a portion of density at most \(R\), relative to the empirical law, is at most \(\sqrt{R A_N}\) by Cauchy–Schwarz. The complementary portion costs only its empirical probability. In (3), \(n_N A_N\to0\) in probability by (1) and (2), using the positive lower bound on \(P(n)n^{-\gamma}\) from [dilation](dilation.md). Truncate at \(R=\epsilon/A_N\), with the case \(A_N=0\) immediate. Let \(N\to\infty\) and then \(\epsilon\downarrow0\). This bounds every shorter prefix after division by \(D_N\), with at most \(2^N/D_N\) for the one partial tile at its end. Using \(D_N/3\le m\le D_N\) proves ordinary half-density, unchanged by the leading 1.
