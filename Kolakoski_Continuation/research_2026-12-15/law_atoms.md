# A gap in word growth if the ergodic laws are countable

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots\), and consider its **bilateral** hull, the two-sided rows all of whose factors occur in \(W\). By an ergodic law we mean one for the ordinary one-site horizontal shift. Let \(P_W(n)\) count all distinct length-\(n\) factors in the original one-sided word. Write \(C_W(n)\) for their total probability under the canonical law \(\rho\) on the full smooth language.

**Theorem 1.** If the hull has at most countably many ergodic laws, one of the following holds.

* Every smooth word occurs in \(W\). The canonical probability is horizontally ergodic. The exponent of \(P_W(n)\) is exactly \(\log3/\log(3/2)=2.70951129\ldots\).
* At least one smooth word is missing, and
  \[
          \lim_n\frac{\log P_W(n)}{\log n}<1.855,\qquad
          \lim_n\frac{\log C_W(n)}{\log n}<-0.8546 .              \tag{1}
  \]

Thus, for example, growth with exponent two would require **uncountably many** ergodic probabilities. No countability or growth hypothesis has been verified for \(W\). Ergodicity of \(\rho\) alone is not a statement that \(W\) is generic for it.

The argument gives a more precise obstruction. A distribution that is sufficiently close to maximizing the [law formula at order one](law_pressure.md) in an ergodic sense cannot put positive average component mass on **any particular** noncanonical ergodic law. The numerical gap comes from the fact that in the remote ancestry of such a law at most every other step can be invariant under complementation.

## 1. Distributions and the atom inequality

Use \(\mathcal M\) for the set of stationary horizontal laws on the bilateral hull, \(D\) for the map taking the row of lengths at a typical run start, \(J\) for complement, and \(\lambda(\eta)=\int x_0\,d\eta(x)\). We work also in the full smooth space so \(J\) is always defined. For an ergodic law \(e\) let
\[
               m_\eta(e)=\text{mass of }e\text{ in the ergodic
                                         decomposition of }\eta.
\]
This is measurable in \(\eta\), for example by taking the measure of the set of rows generic for \(e\) on every cylinder. Write \(c(e)=2\) if \(Je=e\) and 1 otherwise.

For a \(D\)-invariant probability \(\pi\) on \(\mathcal M\), put
\[
            p(\eta)=\frac{d\pi}{d(\pi+J_*\pi)}(\eta),\qquad
            F(\eta)=\log\lambda(D\eta)-\log p(\eta).
\]
The function \(F\) is integrable since the entropy contribution is at most \(\log2\) on average. Its mean is \(h_\pm(\pi)+\chi(\pi)\) in the [pressure notation](law_pressure.md). We claim, for every \(e\) and \(n\ge1\),
\[
 \boxed{\quad
 \int m_\eta(e)\exp\left(\sum_{i=0}^{n-1}F(D^i\eta)\right)d\pi(\eta)
 \ \le\ \prod_{i=0}^{n-1}c(D^i e)\lambda(D^{i+1}e) .\quad}         \tag{2}
\]

Indeed differentiation takes ergodic laws to ergodic laws. Passing to run starts in a mixture weights a component \(f\) by \(1/\lambda(Df)\), before normalization. Therefore
\[
    \lambda(D\eta)\,[m_\eta(e)+m_{J\eta}(e)]
                    \le c(e)\lambda(De)m_{D\eta}(De).
\]
For \(e\ne Je\) we used the two different components \(e,Je\) of \(\eta\) projecting to \(De\), and for \(e=Je\) we counted the same component twice. Multiply by any nonnegative measurable function of \(D\eta\). Integrating \(m_\eta(e)\lambda(D\eta)/p(\eta)\) with this multiplier under \(\pi\) costs at most the integral of \(m_\eta(e)\lambda(D\eta)\) times the multiplier under \(\pi+J_*\pi\), since \(p>0\) almost surely under \(\pi\). As \(DJ=D\), the latter is bounded by the right side above integrated with the same multiplier. Use \(D_*\pi=\pi\) and iterate. This proves (2).

Let \(F^*(\eta)\) be the Birkhoff average under \(D\), defined almost surely. For a **fixed** \(e\), at almost every \(\eta\) with \(m_\eta(e)>0\),
\[
           F^*(\eta)\ \le\ \liminf_n \frac1n
                 \sum_{i=0}^{n-1}\log(c(D^i e)\lambda(D^{i+1} e)).   \tag{3}
\]
Otherwise along a subsequence attaining the liminf, divide the integrand in (2) by the right side. It would tend to infinity on a set of positive measure, contradicting Fatou's lemma. The exceptional null set can depend on \(e\).

## 2. How often can an ancestor be symmetric?

We give the parity argument, also used in [the project's component gap](../background/650.md). If \(e\ne\rho\) is ergodic then
\[
                   \#\{0\le i<n:J D^i e=D^i e\}\le n/2+O_e(1).
                                                                    \tag{4}
\]
At the starts of an ergodic child the dynamics over the parent is a row shift and a flip of the color bit. If the parent has a measurable period-two factor this extension has two ergodic graphs interchanged by complement, neither giving a symmetric child. Otherwise it has a unique ergodic probability over the parent, using a fair color, and gives a symmetric child. To see the dichotomy directly, the difference of the conditional color probabilities changes sign under the parent shift. A nonzero difference yields a period-two factor, and once that factor exists ergodicity selects one graph.

Suppose two successive laws, parent \(d\) and its child, are both symmetric. Then \(d\) has no period-two factor. Its digit-1 indicator \(u\) modulo two cannot be a coboundary on \(d\), nor can \(u+1\). Indeed by symmetry one would give the other, making the constant 1 a coboundary. On the full two-color extension of \(d\), a pulled-back increment that is a coboundary must be cohomologous on the parent to 0 or to 1. The difference of the transfer values on the two sheets is invariant and hence constant, and subtracting that constant times the color bit gives a transfer from the parent. The constant 1 on the child returns at starts as the run length modulo two, namely \(u\). Thus the child has no period-two factor either. Repetition forces every further child to be symmetric.

If adjacent symmetric ancestors occurred arbitrarily far up the chain \(e,De,\ldots\), every law on the chain would therefore be symmetric. Each downward step to a symmetric law is a normalized fair lift, by the identity \((\eta+J\eta)/2=B(D\eta)/\lambda(D\eta)\) of [the lift calculation](eigenlaws.md). Arbitrarily many such lifts force \(e=\rho\), by testing the marked tile partitions of every fixed height. This proves (4).

## 3. A uniform threshold and its application

Take \(a=q-1/(2Q),\ b=q+1/(2Q),\ q=3/2\), with any established interval bound giving \(a\le\lambda\le b\) on smooth stationary laws. Put
\[
                       U=\tfrac12\log(3b).
\]
Every symmetric law has mean \(q\), so the right side in (3) for \(e\ne\rho\) is at most \(U\) by (4), shifting the mean index by one at a bounded total cost. Hence on \(\{F^*>U\}\) the average of the ergodic decompositions has no atom except possibly \(\rho\). More precisely for every fixed ergodic \(e\ne\rho\) the integral of \(m_\eta(e)\) over that set is zero.

Suppose the ergodic laws are countable. The union of all those exceptional null sets is null. Thus almost every \(\eta\) on the indicated set must itself equal \(\rho\), which is then supported on the hull and ergodic if the set has positive probability. This is the only step requiring countability.

In a proper language \(\rho\) cannot be supported on the hull, since every smooth word has positive canonical probability. We have proved for every invariant \(\pi\)
\[
             h_\pm(\pi)+\chi(\pi)\le U.
\]
In particular \(a(1)\le U\) in the notation for the actual pressure. By [the two optimization formulas](law_pressure.md#2-the-formula),
\[
          1+d_W\le\frac{U}{\log a},\qquad
          \tau_W-1\ge\frac{\log3-U}{\log b},\qquad
          H\le U-\log a .                                         \tag{5}
\]
These prove (1) with just \(Q=8192\) from [the height-28 interval bound](smooth_bound.md). The first bound in (5) is below \(1.8549920\), and the second lower bound is above \(0.8546197\). In particular, data establishing growth strictly greater than the first threshold in a proper language would force a diffuse distribution on horizontal ergodic laws.

In the full case \(\pi=\delta_\rho\) gives \(F^*=\log3>U\), so the same atom argument already forces horizontal ergodicity. There is a further conclusion about **length moments**.

## 4. If the full smooth space has only countably many ergodic laws

Under this hypothesis, on the set with \(F^*>U\) we have \(\eta=\rho\) almost surely as just proved. The Birkhoff average of \(\log\lambda\) there is \(\log q\) since \(D\rho=\rho\), and \(F^*=\log3\) there since \(p(\rho)=1/2\) at an atom of \(\pi\). On the rest of the space the Birkhoff averages of \(F\) and \(\log\lambda\) are bounded by \(U\) and by the interval \([\log a,\log b]\), respectively. Put \(\Gamma=\log3-U\). It follows that whenever
\[
 \begin{cases}
        (1-t)\log(q/a)<\Gamma, &t\le1,\\
        (t-1)\log(b/q)<\Gamma, &t\ge1,
 \end{cases}                                                       \tag{6}
\]
the unique maximizing probability for \(h_\pm+t\chi\) is \(\delta_\rho\). Indeed on the second set the averaged objective \(F^*+(t-1)(\log\lambda)^*\) is strictly below \(\log2+t\log q\). On the first set it equals that value.

For \(Q=8192\) this proves
\[
                        \Psi(t)=t\log q\qquad(-8000\le t\le8000).
\]
Here \(\Psi\) uses a seed 2 and independent fair colors. For orders at most zero and at least one use [the variational formula](law_pressure.md). For the remaining orders use convexity and equality on either side of zero and at one. This gives \(d=d_0=\log2/\log q\) by the [counting equation](complexity.md). It also gives both one-sided exponential large-deviation bounds at each nonzero fixed deviation of \(\log L_h/h\) from \(\log q\) under fair colors. It does not bound the maxima over every list.

The [verifier](verify_law_pressure.py) checks the numerical thresholds and the finite probability identities. The theorem makes no claim that the actual set of ergodic laws is countable. For finitely many laws [the cycle formulas](law_cycles.md) identify the exponents exactly. Even for countably many, at orders at least one [periodic probabilities](law_periods.md) attain the pressure and its extreme slopes.
