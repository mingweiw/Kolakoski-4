# Three tests for reading the component from its tile

17 December 2026 · Proposed proof for review

Use the [component coding theorem](ancestor_code.md). Its conclusion includes an equality for derivative entropy and limits in probability for ordinary prefix information. The following tests for its hypothesis are alternatives. The first two can be stated just in terms of ordinary blocks. The third concerns the possible stationary laws on the same support.

Throughout, \(e\sim\tau\) is an ergodic horizontal law and \(\tau\) is invariant and ergodic under the normalized derivative \(D\). The site has conditional law \(e\). Let
\[
       \Delta_N(x,e)=\left|N^{-1}\sum_{i<N,\ i\ge0} x_i-\lambda(e)\right|,
              \qquad \lambda(e)=\int x_0\,de .
\]
All block tests are averaged over both \(e\) and the site. Natural logarithms are used.

**Theorem.** Each of the following conditions implies (1) of the [coding theorem](ancestor_code.md#1-the-statement).

1. \(E\Delta_N=o(1/\log N)\).
2. For some \(c>0\), \(\sup_{N\ge2} E\exp(c\log N\,\Delta_N)<\infty\).
3. Every probability \(J\) on pairs \((e,f)\) of horizontally invariant laws satisfying
   \[
   \begin{gathered}
    (D,D)_*J=J,\qquad (\mathrm{pr}_1)_*J=\tau,\qquad
         \operatorname{supp} f\subseteq\operatorname{supp}e
               \quad J\text{-almost surely},\\
                \int\log\lambda(f)\,dJ\ \ge\ \int\log\lambda(e)\,d\tau
   \end{gathered}                                                    \tag{1}
   \]
   is supported on \(e=f\). The law \(f\) may be a mixture.

For example, the last test holds if almost every \(e\) is the unique stationary law of **maximum digit mean** on its own support. Unique ergodicity of those supports suffices as well. The first condition permits nonsummable errors at geometric lengths, for instance errors of order \(1/(\log N\log\log N)\). The second allows mean error of order \(1/\log N\) with a uniform tail condition. Neither proof takes a stationary law of ancestors as input.

## 1. Transporting small probabilities between two depths

At a typical top cut use the law \(\pi\) of the sequence of integrations from [§2 of the coding theorem](ancestor_code.md#2-sampling-at-the-left-boundary). Let
\[
  \nu_j=M_j\pi,\qquad M_j=\frac{|v_j|}{\prod_{i<j}\lambda(e_i)},\qquad
  \delta_j=|m(v_j)-\lambda(e_j)| .
\]
Here \(m(v)\) is the average digit. The step from \(v_j\) to \(v_{j+1}\) has length ratio \(m(v_j)\) for either orientation. Hence on the same space of infinite histories
\[
          \frac{d\nu_{j+1}}{d\nu_j}=\frac{m(v_j)}{\lambda(e_j)}.
                                                                    \tag{2}
\]
Under \(\nu_j\), the word \(v_j\) is the entire tile at a typical physical mark of component \(e_j\). Its length tends to infinity in probability since
\[
         \nu_j\{|v_j|<L\}\le L(3/4)^j                              \tag{3}
\]
by cut intensity. All means lie in \([4/3,5/3]\) by the absence of triples. By the horizontal ergodic theorem, empirical frequencies on **every** sufficiently long interval containing the mark approach the component frequencies, almost surely. Split at the mark and use the two ergodic averages. The short side, when bounded, has vanishing relative length. Periodic closure changes each fixed cylinder average by \(O(1/|v_j|)\). It follows that \(d(\eta(v_j),e_j)\to0\) in \(\nu_j\)-probability.

It suffices that for each fixed \(0<a<1\), uniformly for \(an\le j\le n\), events of vanishing \(\nu_j\)-probability have vanishing \(\nu_n\)-probability. Apply this to the event of a fixed positive empirical error. The first \(an\) terms of the bounded average cost at most \(a\sup d\). Send \(a\) to zero.

For the first test it suffices that \(E_{\nu_j}\delta_j=o(1/j)\). The total variation distances from (2) then sum to \(o(1)\) over every such range. More generally it is enough that
\[
                   \sum_{i=\lceil an\rceil}^n E_{\nu_i}\delta_i\to0
                   \quad\text{for each fixed }a>0 .                \tag{4}
\]
For the second test suppose \(E_{\nu_j}\exp(bj\delta_j)\le B\) with \(b>0,\ B>1\). For one event \(E\) put \(p_i=\nu_i(E)\). All the finite tilts are equivalent, so assume \(p_i>0\). By Jensen on \(E\) and (2),
\[
         p_{i+1}\le p_i\left(1+\frac{K}{i}\log(B/p_i)\right),
                    \qquad K=3/(4b).
\]
Consequently \(\log(B/p_{i+1})\ge(1-K/i)\log(B/p_i)\). For \(j>2K+1\), multiplication gives
\[
       \boxed{\quad
          p_n\le B\,(p_j/B)^{c_K(j/n)^K}\quad(n\ge j)               \tag{5}
       }
\]
with \(c_K>0\), since \(\log(1-K/i)\ge -K/i-2K^2/i^2\) in this range. This gives the asserted uniform transfer on proportional ranges. Absolute summability of successive changes in the tilts is unnecessary.

## 2. Ordinary windows suffice

Read the tile containing a physical site in component \(e\). For a window length \(N\), its mean absolute error is bounded pointwise by
\[
      \delta_j\le
       \frac1{|v_j|}\sum_{s\ \mathrm{in\ tile}}\Delta_N(T^s x,e)
                              +\frac{2N}{|v_j|},                    \tag{6}
\]
where \(T\) is the horizontal shift and the origin is the sampled site. Average the digit sum over shifts by \(0,\ldots,N-1\), paying for the two endpoints. By stationarity the expected average of an observable over the tile of the mark equals its expected value at the mark. This follows by sampling the tile at its start, weighting by length and choosing the uniform offset.

Fix \(0<2\theta<\log(4/3)\) and use \(N=\lfloor e^{\theta j}\rfloor\). The expected endpoint cost is at most \(2N(3/4)^j\), by the intensity of cuts. Thus the first test implies (4).

For the second, on \(|v_j|\ge e^{2\theta j}\) the endpoint term in \(bj\delta_j\) is bounded by \(2bj e^{-\theta j}\). Apply Jensen inside the average in (6) and use the same marked-site identity. For all large \(j\), \(bj\le c\log N\) if \(b<c\theta\). On the discarded event use \(\delta_j\le1\) and (3), so the contribution is at most \(\exp[(b+2\theta-\log(4/3))j]\). Choose \(b\) strictly below both positive limits. This gives the exponential moment used in (5).

## 3. A stationary competitor if the tile test fails

We prove the contrapositive for the third test. Take a subsequence along which the expected distance in the coding hypothesis stays bounded away from zero. Under \(\nu_n\), average uniformly over \(0\le j<n\) the triples
\[
                (e_j,\eta(v_j),1/L_j),\qquad L_j=|v_j|.
\]
Take a weak limit on the compact ambient product, keeping also the triple at \(j+1\) in the same joint limit. The two marginals coincide by telescoping. The length coordinate never increases in reciprocal form, so the two reciprocal lengths are equal almost surely in the limit.

Write \((e,f,z)\) for the first triple and \((e',f',z')\) for its successor. The first component has marginal \(\tau\), and \(De'=e\) by continuity of the [normalized derivative on stationary laws](law_pressure.md#1-a-probability-on-probabilities). The event \(z=0\) is preserved by the step. On \(z>0\), \(z'=z/\lambda(f)\) implies \(\lambda(f)=1\), so this portion contributes **zero** log growth.

On \(z=0\) the word lengths diverge in the limiting observation. Both \(f,f'\) are stationary laws on smooth rows and \(Df'=f\). To verify this, take any convergent sequence of such pairs of words with lengths tending to infinity. A forbidden word of fixed length can only occur across the artificial join. Reading a fixed number of runs on the longer integrated word recovers the corresponding letters in the parent, except at a bounded number of starts at the two ends. The number of starts differs from \(L_j\) by at most a constant. Divide by the number of starts and pass to the limit. This argument applies on the support of the limiting joint distribution by closure. It also covers artificial joins that create a triple before passage to the limit.

The support requirement needs an additional check since support inclusion is not in general closed. For each cylinder \(w\), at a finite stage with \(e_j[w]=0\) the frequency \(\eta(v_j)[w]\) is at most \(|w|/L_j\), almost surely. Indeed each unclosed word is in the support of its row law, by conditioning on a positive intensity of cuts. The inequality for the expectation of
\[
        \mathbf1_{\{e_j[w]=0\}}\big(\eta(v_j)[w]-|w|/L_j\big)_+
\]
passes to the joint limit by approximating the indicator in \(L^1(\tau)\) by continuous functions. The first marginal is always \(\tau\). Thus on \(z=0\), \(e[w]=0\) implies \(f[w]=0\) simultaneously for all cylinders.

Finally, the expected log growth satisfies
\[
 \frac1n E_{\nu_n}\log L_n
     =\chi+\frac1n\int M_n\log M_n\,d\pi\ \ge\ \chi>0 .             \tag{7}
\]
The left side equals the mean of \(\log\lambda(\eta(v_j))\) over the triples. This is a bounded continuous observable. Hence \(s=\Pr\{z=0\}>0\). Condition on this event and let \(J\) be the resulting law of \((e,f)\). The step is stationary there and \((De',Df')=(e,f)\), so \(J\) is invariant. Its first marginal is invariant and absolutely continuous with respect to \(\tau\), hence equals \(\tau\) by ergodicity. We have
\[
                         s\int\log\lambda(f)\,dJ\ge\chi.
\]
Thus (1) holds. If \(J\) were diagonal the last inequality would force \(s=1\), making the mean distance tend to zero on the chosen subsequence, a contradiction. This proves the third test. In particular, if the height test fails, a competing law must preserve at least the original speed **within the component supports**, even when the component is changing with height.
