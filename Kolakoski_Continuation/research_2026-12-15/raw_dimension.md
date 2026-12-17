# The Hausdorff dimension equals the factor-count exponent

16 December 2026 · Proposed proof for review

Let \(X\) be either of the following one-sided spaces.

* All infinite smooth rows on \(1,2\).
* The closure \(X_W\) of the successive suffixes of \(W=221121\ldots\).

Let \(P_X(n)\) count their distinct raw prefixes of length \(n\). Give unequal rays with common prefix of length exactly \(n\) the distance \(1/\max(1,n)\). In particular balls of radius \(1/n\), \(n\ge2\), specify the **first \(n\) ordinary digits**. All logarithms are natural.

**Theorem.** In both cases
\[
 \boxed{\qquad
   \dim_H X=\dim_P X=\lim_{n\to\infty}\frac{\log P_X(n)}{\log n}
                 =1+d_X .
        \qquad}                                                     \tag{1}
\]
Here \(d_X\) is \(d\) in the [full counting theorem](complexity.md) or \(d_W\) in the [actual counting theorem](classical_complexity.md). This also holds for the suffix closure of \(K=1W\), since it adds at most one point and one word at each length. In the full language every nonempty open set has the same Hausdorff dimension by [the cylinder embeddings](raw_packing.md).

There is no uniform discrepancy, ergodicity, regularity or recurrence hypothesis. This does **not** determine whether the two spaces have equal dimensions, or whether the full value is \(\log3/\log(3/2)\). It closes the gap in [the earlier dimension bounds](raw_levels.md) without evaluating the pressure. We also obtain a variational formula for all nonpositive orders.

The issue for the lower bound is that a typical **position** in a large tile need not see the growth of a typical **tile**. Even if we control the number of positions in the whole tile, some sites deep inside it might have exceptionally fast expansions of their own. We allow the duration of each new block of position choices to depend on the whole future of the tile. When a fast expansion is possible we deliberately take its full duration. This turns a question about many overlapping intervals into one about disjoint intervals. The number of possible partitions is part of the cost.

## 1. Notation and variational statement

Use \(j\) integrations from one seed 2. For the full space let \(\mathcal B_j\) consist of every list of \(j\) entering colors with this seed. For \(X_W\) use only those lists actually occurring at a seed 2 as in [the orbit description](orbit_spectrum.md). Keep the final orientation. Write \(L_j(z)\) for the length, which is independent of the final color, and
\[
            Z_j(t)=\sum_{z\in\mathcal B_j} L_j(z)^t,
       \qquad b(t)=\lim_{j\to\infty} j^{-1}\log Z_j(t)
                         \qquad(t\le0).
\]
The counting theorems give existence, convexity and \(b(-d_X)=0\). The secant slopes are between \(\log(4/3)\) and \(\log(5/3)\). In the full case \(b(t)=\log2+\Psi(t)\). The box dimension in (1) follows already from those theorems.

Use trits \(0,1,2\) in the order singleton, first of double, second of double. We work in the full trit shift or the actual trit shift \(\Xi\) of [the orbit proof](orbit_spectrum.md). For \(j\) trits \(v\) write \(\ell(v)\) for the length of the output they specify. They encode a seed and \(j-1\) entering colors, and one site in that output. A subblock encodes the expansion starting at the then selected site. The elementary nesting inequality is
\[
                  \ell(uv)\ge\ell(v).                              \tag{2}
\]
Indeed the site followed by \(v\) was inside the output of \(u\), and all its descendants are retained. Final colors do not affect lengths. In particular for any stationary ergodic law \(\mu\) on the corresponding trit space,
\[
             \overline v(\mu)=\limsup_n\frac{\log\ell(T_{0:n})}{n}
\]
is almost surely constant. The random limsup dominates its shift by (2), so it equals its shift almost surely. We require \(\mu\{T_0\ne0\}>0\), thus excluding only the all-singleton ergodic law. The speed is then at least \(\log(4/3)\) by (2), starting at the first seed 2.

Use \(h(\mu)\) for the entropy rate of the trits. The second result is
\[
       \boxed{\begin{aligned}
 b(t)&=\sup_{\mu}\{h(\mu)+(t-1)\overline v(\mu)\}\qquad(t\le0),\\
 1+d_X&=\sup_{\mu} h(\mu)/\overline v(\mu).
       \end{aligned}}                                              \tag{3}
\]
Both suprema range over the ergodic laws just specified. In either supremum we can additionally require
\[
              c_\mu=H_\mu(T_0\mid T_{<0},\pi(T_{\ge0}))>0
\]
as in [the trit entropy formula](trit_pressure.md). The formula for negative orders uses an upper growth rate. Substituting conditional entropy for it in (3) would not be justified.

For the upper bound in (3), at \(T_0\ne0\) the number of possible trit prefixes with \(\ell(T_{0:n})\le e^{ny}\) is at most
\[
                  e^{n(1-t)y} Z_n(t).
\]
Each admissible history supplies at most its length in positions. Apply Shannon–McMillan–Breiman on the positive-probability start event with \(y>\overline v(\mu)\) and let \(y\downarrow\overline v(\mu)\). This gives \(h(\mu)\le b(t)+(1-t)\overline v(\mu)\).

## 2. Sampling with variable durations

Fix a differentiability point \(t<0\) of \(b\), and put
\[
                  x=b'(t),\qquad h_*=b(t)+(1-t)x.
\]
Here is the main assertion. Given arbitrarily small \(\epsilon>0\) there is an ergodic law with
\[
         \overline v(\mu)\le x+2\epsilon,\qquad
              h(\mu)\ge h_*-\epsilon,\qquad c_\mu>0.               \tag{4}
\]

For an integer \(n\), draw an oriented list \(z\in\mathcal B_n\) with probability \(L_n(z)^t/Z_n(t)\). With \(L=L_n(z)\),
\[
                 E\log L/n\longrightarrow x                       \tag{5}
\]
by convergence of derivatives at a differentiability point of a convex limit. At first the mark is the original seed 2. Choose integers \(k\ge3\) and \(M>k\) with \(\epsilon M\ge(x+\epsilon)k\). Use the following procedure until all \(n\) integrations have been performed.

1. From the current marked site inspect every possible duration \(m\ge M\) within the remaining time. If for some such duration its expansion has length at least \(\exp((x+\epsilon)m)\), use the first such \(m\) as a **long block**.
2. Otherwise use a **short block** of \(k\) steps or the entire remainder if shorter.
3. At the end of the chosen block select a uniform site with digit 2 among the descendants of the current mark, using fresh randomness. At the very last endpoint we may select uniformly among **all** descendants instead. The selected site determines all the trits inside this block. Repeat from it.

Every block starts at a 2. A seed-2 expansion of at least three steps has at least one fifth of its letters equal to 2. In fact the length is then at least three, and there are no triples. No choice at a short final remainder requires a 2. The oriented history is known throughout, including at the block ends. All the block histories are permissible, including in the actual-word case.

Let \(\xi\) be the resulting \(n\)-trit word. The partition into durations \(m_1,\ldots,m_r\) is determined by \(z,\xi\). Put \(X_i=\ell(\xi^{(i)})\), where \(\xi^{(i)}\) is block \(i\), and \(B=\prod_i X_i\). With \(r\le n/k+1\), we have
\[
  \Pr(\xi\mid z)\le 5^r/B,\qquad
  \Pr\{\log B>\log L+\delta n\mid z\}
           \le 5^{n/k+1} e^{-\delta n} .                           \tag{6}
\]
The second bound follows by counting at most \(L\) possible trit words for that \(z\).

## 3. The cost of making the partition depend on the future

For any fixed \(\delta,\eta>0\), take \(k\) sufficiently large depending on these numbers, \(t\) and \(\epsilon\). As \(n\to\infty\),
\[
 \begin{split}
   \Pr\{|\log L-\log B|>\delta n\}&\longrightarrow0,\\
   \Pr\{\text{total duration of long blocks}>\eta n\}
                                         &\longrightarrow0 .
 \end{split}                                                       \tag{7}
\]
The estimates will be uniform in \(M\) satisfying the rule above.

Here are details. For any **fixed** partition with the stated minimum length except possibly at the end, compare its words to independent finite trit distributions on the blocks. At length \(m\) use weights
\[
                           \ell(v)^{t-1}
\]
on the permissible trit words starting with seed 2. Their total is at most \(Z_m(t)\), since deleting the last orientation can only reduce the count of keys. For a given \(\xi\) there are at most two original \(z\)'s. From (6) its probability with this partition, summing over those possibilities, is bounded by
\[
          2\cdot5^{n/k+1}\,
            \frac{(L/B)^t}{Z_n(t)}
                      \prod_{i=1}^r X_i^{t-1}.                    \tag{8}
\]
Use this bound only where \((L/B)^t\) is bounded above as needed. When summing the remaining product we can drop all compatibility and selection rules between the blocks. This is the reason it is permissible to look ahead at step 1.

For clarity, the sum of \(\prod_i Z_{m_i}(t)/Z_n(t)\) over these partitions, times \(2\cdot5^{n/k+1}\), has exponential upper rate tending to at most zero as \(k\to\infty\). Indeed the number of partitions is bounded by
\(\sum_{i\le n/k}\binom{n-1}i\), with upper rate tending to zero. Also
\[
             \sup_{m\ge k}|m^{-1}\log Z_m(t)-b(t)|\to0 .
\]
One final \(m<k\) contributes a bounded error for fixed \(k\). These two estimates account for all losses from the variable partition and the seed-2 restriction.

For \(\log L-\log B>\delta n\) the extra factor in (8) is at most \(e^{t\delta n}\), exponentially small. This and (6) prove the first part of (7) for any fixed \(\delta>0\).

To see the second part choose \(p>0\) small with \(t+p<0\) and
\[
                b(t+p)-b(t)<p(x+\epsilon/2).
\]
For a designated long block the sum of the weights in (8) at that block is at most \(e^{-p(x+\epsilon)m} Z_m(t+p)\). Compared to \(Z_m(t)\) this saves a factor \(e^{-p\epsilon m/3}\) for every sufficiently large \(m\). Sum over the possible designations, at a cost of at most \(2^{n/k+1}\). On the event that their lengths sum to at least \(\eta n\) the saving is \(e^{-p\epsilon\eta n/3}\). Apply (8) on \(\log B-\log L\le\delta' n\), choosing \(0<\delta'\le\delta\) with
\[
                         |t|\delta'<p\epsilon\eta/6 .
\]
Now take \(k\) large enough to absorb the partition losses and make the complementary bound from (6) exponentially small at \(\delta'\). This proves (7). The comparison needs \(t<0\) for the first part. No estimate at \(t=0\) is assumed.

## 4. Passing to a stationary law

Write \(P_n\) for the resulting trit law of length \(n\). By (5)–(7), increasing \(k\) for any prescribed loss \(\zeta>0\), we have
\[
 \begin{aligned}
 \liminf_n n^{-1} H_{P_n}(T_{0:n}\mid\pi_n)&\ge x-\zeta,\\
 \liminf_n n^{-1} H_{P_n}(T_{0:n})&\ge h_*-\zeta .
 \end{aligned}                                                     \tag{9}
\]
Indeed conditioning further on the last color gives the oriented \(z\), and (6) bounds the conditional entropy below by \(E\log B-(n/k+1)\log5\). Both log lengths are between 0 and \(n\log2\). The history \(\pi_n\) has entropy at least \(\log Z_n(t)-tE\log L-\log2\), by forgetting just one color of \(z\).

Average the \(n\) translates of \(P_n\) at a uniform time, padding outside the sampled string in any way. Take a subsequential weak limit \(\sigma\) on the two-sided trit space. It is stationary by cancellation at the ends. Any finite forbidden trit block can occur only at an end of the sample, so \(\sigma\) is supported on the required language. It satisfies
\[
                  c_\sigma\ge x-\zeta,\qquad h(\sigma)\ge h_*-\zeta .
                                                                    \tag{10}
\]
To see this for \(c_\sigma\), for each fixed \(m\) consider the entropy of the trit at the random time given \(m\) past trits and the first \(m\) history bits starting there. Condition further on the chosen time. Except for at most \(2m\) terms the resulting entropy dominates the corresponding term of the chain rule for the first line of (9). Earlier trits and the global bits determine the local bits by reading through the preceding letters. This is the [bit equivalence](trit_pressure.md#2-entropy-of-the-bits-and-of-the-positions). Pass to the limit on the finite alphabet and then let \(m\to\infty\). Use the same argument omitting the bits for the second line.

A time \(i\) in a short block can never witness
\[
 \log\ell(T_{i:i+m})>(x+2\epsilon)m,\qquad M\le m\le n-i .
\]
Otherwise if \(j\) is the short block start, \(0\le i-j<k\). By (2) the expansion from \(j\) for duration \(m+i-j\) would qualify as a long block, since \(\epsilon m\ge(x+\epsilon)k\). This contradicts the rule at \(j\). For any finite \(D\ge M\) the fraction of times with a witness in \([M,D]\) is therefore at most the fraction of time in long blocks plus \(D/n\). Use (7), take the weak limit, and then send \(D\to\infty\). We obtain
\[
     \sigma\{\exists m\ge M:\log\ell(T_{0:m})>(x+2\epsilon)m\}
                            \le\eta.                               \tag{11}
\]
This use of all future durations at the start of a short block avoids an inference from a single large scale to an infinite sequence of scales.

We give the selection of a component in detail. Use first a smaller tolerance \(\theta\in(0,\epsilon)\) in the construction in place of \(\epsilon\). Almost all components \(\mu\) satisfy \(c_\mu\le\overline v(\mu)\) by the conditional information bound in [the trit proof](trit_pressure.md#pointwise-versions). By the constancy of the limsup on each component and (11), the total weight of components with \(\overline v(\mu)>x+2\theta\) is at most \(\eta\). Write \(q_0\) for the weight of the remaining components with \(c_\mu=0\). By (10), affinity of the conditional entropy and \(c_\mu\le\log3\),
\[
            x-\zeta\le (1-q_0)(x+2\theta)+\eta\log3 .
\]
Thus the combined excluded weight tends to zero as \(\theta,\eta,\zeta\downarrow0\). Since \(h(\mu)\le\log3\) and averages to \(h(\sigma)\), a remaining component has \(h(\mu)\ge h_*-\epsilon\) for sufficiently small parameters. It has \(c_\mu>0\), so it also charges a seed 2. This proves (4).

By (4) the supremum in (3) is at least \(b(t)\) at each negative differentiability point. These points are dense and the supremum is Lipschitz in \(t\) since \(0\le\overline v\le\log2\). This gives equality through \(t=0\). Evaluating at \(-d_X\), using that the denominators are bounded away from zero, proves the ratio assertion.

## 5. From a stationary choice of positions to a raw ray

For completeness let \(\mu\) be any ergodic law here with \(c_\mu>0\) and \(y=\overline v(\mu)\). We claim
\[
                            \dim_H X\ge h(\mu)/y.                 \tag{12}
\]
Use the trits at negative times and the digit at zero to form the nested marked tiles ending at time zero, as in [the fixed-end construction](orbit_spectrum.md#4-a-mark-with-a-fixed-end-time). For each \(\delta>0\), there is \(J\) for which the event \(\ell(T_{0:m})\le e^{(y+\delta)m}\) for every \(m\ge J\) has positive probability. The negative-time visits to this event have positive asymptotic density. For every sufficiently large \(j\) there is such a visit at time \(-m\) with \(j\le m\le(1+\delta)j\), by subtracting past counts. By nesting, the entire \(j\)-tile has length at most \(e^{(y+\delta)(1+\delta)j}\). Thus its upper exponential rate at this fixed end is at most \(y\).

First children of doubles have positive probability since \(c_\mu>0\). The right arm of the \(j\)-tile grows without bound and has trimmed height \(j-o(j)\), by counting seven such choices near the beginning as in [§4 of the orbit proof](orbit_spectrum.md#4-a-mark-with-a-fixed-end-time). Its rays belong to \(X\). Each observed depth-\(j\) address has information \(j h(\mu)+o(j)\) almost surely by backward Shannon–McMillan–Breiman. Restrict to a positive-probability set where the upper bound \(e^{(y+\delta)j}\) for arm length, the lower bound \((1-\delta)j\) for height, and the upper bound \(e^{-j(h(\mu)-\delta)}\) for address probability hold from a common cutoff. For any fixed raw prefix of length \(n\ge e^{(y+\delta)j}\), take its shortest prefix reaching the height threshold. Each contributing address specifies this prefix and its canonical probability is at most \(3^{-(1-\delta)j}\). Distinct addresses are disjoint with canonical mass \(1/(2\cdot3^j)\). This bounds the number of contributing addresses by \(2\cdot3^{\delta j}\).

Consequently the restricted mass in any raw cylinder of length \(n\) is at most \(2\exp\{-j(h(\mu)-\delta-\delta\log3)\}\) with \(j=\lfloor\log n/(y+\delta)\rfloor\). Cylinder bounds imply Hausdorff lower bounds here since every nonsingleton set of small diameter lies in a prefix cylinder at that precision. Send \(\delta\downarrow0\) to prove (12). Taking the supremum in (3) proves (1), since packing dimension is bounded by upper box dimension.

The [exact finite tests](verify_durations.py) check the adaptive choice probabilities, the two comparisons in (6) and (8), the sum over possible partitions and the exclusion of fast starts throughout short blocks. The pressure limit and the passage to stationary laws are mathematical arguments.
