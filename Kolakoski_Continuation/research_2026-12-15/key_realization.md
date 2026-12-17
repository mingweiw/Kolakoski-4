# Realizing the return test by ergodic smooth rows

17 December 2026 · Proposed proof for review

We complete the converse of [the cycle criterion](key_cycles.md). Start with a single infinite key \(k\) satisfying both series tests (2) there. Use its ordered substitution \(\theta\), alphabet \(S\), period \(d\), and the vectors \(\nu_i\), totals \(\beta_i\) and weights \(c(l)\) of [the renewal calculation](key_renewal.md). Residues are modulo \(d\). In particular
\[
       \nu_i A=R\nu_{i+1},\qquad \sum_l\nu_i(l)c(l)=1,\qquad
                   R^{-n}\delta_l A^n=c(l)\nu_{i+n}+o(1)          \tag{1}
\]
in total variation for \(\nu_i(l)>0\), where \(A\) counts the children.

## 1. Constructing the laws without an endpoint convention

For a nonempty finite word \(U\) of \(m\) letters from \(S\), use \(N(U,v)\) for the number of copies lying entirely inside \(v\). Put
\[
        B_{i,n}(U)=\frac{1}{R^n\beta_i}
            \sum_l \nu_{i-n}(l) N(U,\theta^n(l)) .                 \tag{2}
\]
The numbers increase with \(n\). Indeed in \(\theta^{n+1}(l)\) count first just copies inside the individual \(n\)-step images of its children. Equation (1) gives exactly the previous term. The new copies cross boundaries.

The sum of (2) over all \(U\) of length \(m\) is between
\(1-(m-1)\beta_{i-n}/(R^n\beta_i)\) and 1. This follows from the total expected length in (1) and the loss of at most \(m-1\) starting sites per input letter. The limits sum to one, by monotone convergence. Summing (2) over all one-letter extensions on either side gives (2) for the shorter word up to at most \(\beta_{i-n}/(R^n\beta_i)\). Thus the limits define a stationary law \(\zeta_i\) on bilateral rows of \(S\), with single-letter probability \(\nu_i/\beta_i\). In particular
\[
       0\le \zeta_i[U]-B_{i,n}(U)\le
                      \frac{(m-1)\beta_{i-n}}{R^n\beta_i}.          \tag{3}
\]

All adjacent key pairs in these rows have consistent phase transport. Indeed in any block of keys \((a_t,\phi_t)\) this means \(\phi_{t+1}=\phi_t\cdot g_{a_t}\). It holds vacuously on a single letter. A substitution preserves it by (1) of [the criterion](key_cycles.md#the-test). Inside a parent run this is the child formula. Across runs it follows because the parent decoder switches the first color and transports the remaining list over the entire run. Thus consecutive runs in the substituted row have opposite colors and are exactly the prescribed complete runs. This proves consistency on all finite images, hence almost surely under the limiting laws.

## 2. Expansion and differentiation

Write \(a(z)\) for the seed at site zero, \(T\) for translation, and \(\Theta z\) for the expanded row marked at the first child there. Then
\[
 \begin{split}
          r_i&=\int a(z)\,d\zeta_i(z)=R\beta_{i+1}/\beta_i,\\
   \int G\,d\zeta_{i+1}&=\frac1{r_i}
         \int\sum_{t=0}^{a(z)-1}G(T^t\Theta z)\,d\zeta_i(z) .      \tag{4}
 \end{split}
\]
The first equality uses (1). For a forward cylinder \(G\) of length \(m\), the sum in (4) depends on at most \(m\) consecutive parent keys. Compare the sums for the finite words \(\theta^n(l)\) with the counts in \(\theta^{n+1}(l)\). At most \(2(m-1)\) child positions near the right endpoint need be discarded in this comparison. Use (2) for the two phases, noting that \(R^{n+1}\beta_{i+1}=r_i R^n\beta_i\). The bounded sum over \(m\)-letter parents passes to the limit since the probabilities there converge in total variation, by the unit limiting mass. This proves (4) for forward cylinders. The right side is shift invariant by cancellation at consecutive runs, so the identity holds for all bounded measurable functions on marked rows.

The digit laws \(e_i\) under \(\zeta_i\) are therefore carried by smooth rows. For each fixed number of derivatives, iterate (4) from sufficiently far back to obtain the complete run hierarchy with probability one. Intersect over the countably many levels. Conditioning in (4) on a run start leaves just \(t=0\) in the sum and recovers \(e_i\) on differentiation. This proves \(D e_{i+1}=e_i\).

The infinite keys constructed from these laws and the prescribed cycle also have exactly the laws \(\zeta_i\). Indeed conditioning on a run start and reading **marked** runs recovers the original parent keys by prepending the length to the first child's key. Iterating (4) and conditioning on \(n\)-cuts recovers the corresponding \(n\) colors of the key at every site of the parent by actual run reading. Thus every finite horizon of the construction in [§1 of the cycle proof](key_cycles.md#1-the-row-law-above-a-cycle) agrees.

## 3. The limiting frequencies within one large tile

Fix \(\nu_j(l)>0\), \(c(l)>0\). For \(n\to\infty\) with \(j+n\equiv i\), (1) gives
\[
                         L_n(l)\sim R^n c(l)\beta_i .
\]
Let \(t\) be fixed, \(n>t\). In \(\theta^n(l)\) count copies of \(U\) entirely inside the \(t\)-step images of the letters in \(\theta^{n-t}(l)\). After division by \(L_n(l)\), (1) for the earlier generation gives the limit \(B_{i,t}(U)\). The summand \(N(U,\theta^t(b))\) is bounded by \(2^t\), so total variation suffices. The remaining copies number at most \((m-1)L_{n-t}(l)\), giving limiting upper cost \((m-1)R^{-t}\beta_{i-t}/\beta_i\). Let \(t\to\infty\) and use (3) to conclude
\[
              \frac{N(U,\theta^n(l))}{L_n(l)}\to\zeta_i[U].        \tag{5}
\]
Closing the interval periodically changes the proportion by at most \((m-1)/L_n(l)\). The result also holds for digit cylinders by summing over the countable labeled words of length \(m\), since the limiting masses in (5) sum to one.

## 4. A typical physical site and ergodicity

At phase \(i\), draw the row of law \(\zeta_i\) with its actual \(n\)-tile containing the origin. Iterating (4) gives the ancestor key \(l\) the probability
\[
                        \frac{\nu_{i-n}(l)L_n(l)}{R^n\beta_i}.
\]
By [the probability convergence](key_renewal.md#3-starting-anywhere-in-the-alphabet), along each residue of \(n\) these probabilities approach \(\nu_{i-n}(l)c(l)\) in total variation. In particular, except for arbitrarily small probability, the ancestor belongs to a **fixed finite list** with \(c(l)>0\). On this finite list the lengths tend to infinity and (5) applies uniformly. Hence the frequency of each fixed marked word on the tile containing the origin converges in probability to its unconditional probability.

On the other hand the two-sided ergodic theorem gives the horizontal component probability of the word as the limit of frequencies along intervals containing the origin with lengths tending to infinity. For an interval with small left or right part, that part has negligible weight. For two long parts apply the forward and backward theorems separately. This also gives convergence in probability for random intervals growing in probability, since at almost every row the supremum of the errors over all such intervals of length at least \(m\) tends to zero. Endpoints affect a fixed word by a vanishing fraction. The two limits agree, so the component probabilities equal the unconditional ones. The countable collection of cylinders determines a probability, proving ergodicity of \(\zeta_i\) and thus of the digit factor \(e_i\).

Finally the cycle cannot shorten. If two digit laws agreed, repeated differentiation around the cycle would give a period \(0<s<d\) with \(e_i=e_{i+s}\) everywhere. At every finite horizon the marked distributions would then agree in phases 0 and \(s\), by the reconstruction after (4). This contradicts (1) of [the renewal proof](key_renewal.md), since \(\nu_0(k)=1\) and \(\nu_s(k)=0\). Thus \(d\) is the exact period. The key \(k\) has mass \(1/\beta_0\) at phase zero. Taking \(l=k\), \(c(k)=d/M\) proves the asserted limits and liveness in [the criterion](key_cycles.md). This completes the converse.

## 5. Which part of the hypothesis has been tested?

Given two different first returns, the corresponding trit words give different primitive periodic sequences decoding to the same key. If a first-return word were a proper power, repetition of its shorter root would give an earlier return. If two first-return words had the same infinite repetition, both would be its shortest period. Since \(R>1\), a single first return cannot have total weight one. Thus at least two different primitive sequences must coincide in their infinite decoding for any cycle covered by this result.

A finite verification can often rule out coincidences for a given pair by finding one different bit. Failure to see a different bit up to a finite height cannot certify equality at infinite depth. No passage from finite agreement to (2) of the criterion is implicit in this proof.
