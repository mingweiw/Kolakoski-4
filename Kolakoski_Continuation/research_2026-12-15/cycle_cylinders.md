# A finite list of normalized cylinder probabilities on a cycle

16 December 2026 · Proposed proof for review

Use a [cycle of minimal subshifts](minimal_cycles.md) \(Y_i,\ i\bmod s\), in integration order. At a free step either orientation is allowed for every parent row. At every other step the parent determines the orientation by a finite right window. Let \(\mu_i\) be the distinguished cycle of horizontal probabilities using a fair choice at each free step. Write
\[
        r_i=\int x_0\,d\mu_i,\qquad R=\prod_{i=0}^{s-1} r_i,\qquad
        b=\#\{\text{free steps}\},\qquad
        \gamma=2^bR,\qquad \alpha=\frac{\log\gamma}{s\log3}.
\]
The proof also applies to the supports of any ergodic cycle satisfying the proviso of [the support theorem](speed_order.md#4-when-the-orientation-choices-cannot-increase). Nothing here assumes that such a cycle actually occurs in the classical word.

A finite smooth word \(w\) has height \(H(w)\), the number of trimmed run derivatives to reach length zero or one for the first time. Its mass under the full canonical law is \(\rho[w]=3^{-H(w)}2^{-e(w)}\), with \(e(w)\) its terminal length. As usual the empty cylinder has probability one.

**Theorem 1.** There is a finite set \(C\) of positive numbers in the number field \(\mathbb Q(\gamma)\) such that for every nonempty word \(w\) of \(Y_i\),
\[
              \boxed{\qquad \gamma^{\lfloor H(w)/s\rfloor}
                                  \mu_i[w]\in C .\qquad}            \tag{1}
\]
In particular \(\mu_i[w]\asymp \rho[w]^\alpha\), with constants uniform in the phase and the word. All conditional probabilities of a next digit given an observed finite prefix, including the possible zeroes, lie in a finite set of algebraic numbers. This is a finite set of **values**. The amount of past needed to choose among them need not be bounded.

## 1. An exact recurrence for long cylinders

Write \(v\) for the trimmed derivative of \(w\). From its list of run lengths delete the first run if it is a singleton and the last if it is a singleton. Suppose \(|v|\ge L\), with \(L\ge4\) a common right window length for the determined steps. Write \(b_i=0\) or 1 according as the step from \(Y_i\) into \(Y_{i+1}\) is determined or free. Then for \(w\) occurring in \(Y_{i+1}\),
\[
                           \mu_{i+1}[w]
                                   =\frac{\mu_i[v]}{2^{b_i}r_i}.    \tag{2}
\]

To see this mark the first site of the first retained run. If the first visible run of \(w\) is a singleton, that site is one position after the start of \(w\). Otherwise it is at the start of \(w\). At this run boundary, \(w\) specifies \(v\) exactly and specifies the entering color of the integration. Conversely these data force the entire observed word. A deleted singleton on the left needs only the last site of the preceding run, automatically the opposite color. A deleted singleton on the right needs only the first site of the next run, again automatic. No condition on the lengths of these outside runs is needed. The shift of the mark is fixed and the run-start intensity is \(1/r_i\). A prescribed orientation costs \(1/2\) in the free case. In the determined case it has conditional probability one, since \(v\) includes the determining window and \(w\) occurs. This proves (2).

Iterate (2) until the next derivative has length less than \(L\). The word still present has length at most \(2(L-1)+2\) and belongs to a finite list, as does its residual height. Every \(s\) successive divisions cost exactly \(\gamma\), regardless of phase. The finitely many residual factors and cylinder probabilities lie in \(\mathbb Q(\gamma)\) by the window-matrix calculation. This gives (1). Appending a digit preserves the height or increases it by one by [the extension rule](sequential.md), proving the assertion about conditional probabilities. Formula (1) also works with any longer prescribed prediction string in place of a single digit, for each fixed prediction length.

## 2. An intrinsic metric

Project each component to its forward rays. For distinct rays \(x,y\) with longest common prefix \(v\), put \(d_\rho(x,y)=\rho[v]\). This is an ultrametric. It gives the product topology since the heights tend uniformly to infinity. **In this metric the projected law is Ahlfors regular of dimension \(\alpha\)**. In particular the Hausdorff and packing dimensions are \(\alpha\), and the Hausdorff measure at that dimension is positive and finite.

Indeed the closed ball of radius \(0<\delta<1\) at \(x\) is the cylinder of its shortest prefix \(w\) of mass at most \(\delta\) under \(\rho\), intersected with the projected support. At each one-letter extension the canonical conditional probability of an allowed continuation is at least \(1/3\), by the [three-way rule](sequential.md). Thus \(\delta/3<\rho[w]\le\delta\), giving the uniform ball estimates from (1). For a disjoint family of cylinders covering the support, finite or countably infinite, one consequently has
\[
                    \sum_w\rho[w]^\alpha\asymp1 .                  \tag{3}
\]
Here each cylinder must meet the support. The comparison in (3) follows directly by adding the individual mass estimates.

This metric counts the canonical information in the observed digits. Physical prefix length gives a [different metric](raw_metric.md).

## 3. Returning to the ordinary number of digits

Suppose each \(Y_i\) is uniquely ergodic. This is automatic on a minimal cycle inside the classical hull if there are finitely many horizontal ergodic laws there. Indeed every free step must send each ergodic law to a symmetric law by injectivity of differentiation on that finite family. Every other step has its determined rule. Thus every ergodic probability on the cycle follows the same operators for a multiple of the period. The simple strictly dominant eigenvalue in [the matrix argument](minimal_cycles.md#3-an-integer-matrix-and-its-dominant-eigenvalue) fixes each probability vector of arbitrarily long windows.

For a word \(w\) of length \(n\) in one of these supports, uniformly,
\[
          \log n = (H(w)/s)\log R+o(H(w)).
\]
Indeed the ratio of a word length to its derivative length is the mean digit in that derivative up to an endpoint error at most two divided by the derivative length. The means tend to the corresponding \(r_i\) uniformly by unique ergodicity. The number of steps with derivative shorter than a fixed threshold is bounded independently of \(n\). Add the logarithms and let the threshold grow.

Writing \(\beta=\log\gamma/\log R\), we obtain
\[
          \mu_i[w]=n^{-\beta+o(1)}\quad\text{uniformly},\qquad
          P_{Y_i}(n)=n^{\beta+o(1)} ,
\]
where \(P_{Y_i}\) counts different words in that support. The raw prefix metric \(1/\max(1,n)\) at common length \(n\) gives Hausdorff and packing dimensions \(\beta\), by the cylinder mass lower bound on dimension and the word count upper bound. Every ray has information dimension \(\beta\) using the law of its support. The normalized Rényi block entropies divided by \(\log n\) converge to \(\beta\) at every real order, with the sums restricted to positive probabilities.

If in addition the uniform digit errors on these supports are \(O(n^\theta)\) for some \(\theta<1\), the accumulated logarithmic error is bounded. To see this, all sufficiently long successive words grow geometrically in integration order, so the relative errors \(O(n^{\theta-1})\) form a summable sequence. In that case \(\mu_i[w]\asymp n^{-\beta}\) and \(P_{Y_i}(n)\asymp n^\beta\).

## 4. A subset carrying the entire dimension

Assume now just finitely many horizontal ergodic probabilities in \(X_W\). Let \(1+d_W\) be the exponent of its one-sided word count. There is a minimal subsystem inside \(X_W\) whose forward rays already have **both raw dimensions \(1+d_W\)**. For \(d_W>0\) take the maximizing cycle of [the arithmetic argument](algebraic_exponents.md#1-which-cycles-control-the-ordinary-count). It has minimal uniquely ergodic supports, and \(\beta=1+d_W\) by the formula for \(d_W\). If \(d_W=0\), all cycles have no symmetric probabilities. Choose any minimal subsystem. Differentiation permutes the finitely many minimal subsystems since it permutes the ergodic probabilities and sends minimal supports to minimal supports. There are no free steps, so \(\beta=1\).

This proves that the Hausdorff, packing and box dimensions of the whole one-sided orbit closure are \(1+d_W\) under the finiteness hypothesis. Indeed the subsystem gives the lower bound and the ordinary word count gives the upper bound. The result does not assert that the prescribed ray is typical for the measure on the smaller set.
