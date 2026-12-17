# Almost sure growth from a fair sequence of integrations

15 December 2026

Choose a fresh independent fair entering color at each successive run integration. Write \(L_n(v)\) for the length after \(n\) integrations of a fixed nonempty word \(v\) on 1 and 2, \(q=3/2\), and
\[
        \Psi(t)=\lim_{n\to\infty}\frac1n\log E L_n(2)^t,\qquad
        u=\Psi'_-(0).
\]
The pressure exists by [the complexity proof](complexity.md). All logarithms here are natural.

**Theorem.** Almost surely, simultaneously for every finite \(v\),
\[
                  \boxed{\ \lim_{n\to\infty}\frac{\log L_n(v)}n=u.\ }       \tag{1}
\]
This also holds for the padded integrations from any fixed finite seed, including the empty word after its first padded step. For the literal seed 2 the lower deviation below \(u-\delta\) has exponentially small probability at each fixed \(\delta>0\). We need no right derivative formula at zero and make no claim of a matching exponential upper tail.

There is a consequence for horizontal laws. With \(r_-\) and \(r_+\) the [extreme seed-2 growth rates](variational.md), one has
\[
           r_-\le 2^{1/d}\le e^u\le q\le r_+,\qquad
                      \Psi(-d)=-\log2 .
\]
**Every** \(r\in[e^u,r_+]\), and also \(r_-\), occurs as the mean digit of a horizontally stationary probability \(\nu\) on two-sided smooth rows satisfying \(A\nu=\nu/r\) for the [linear run derivative](eigenlaws.md). The new part of the interval is the segment from \(e^u\) to \(q\). The inequalities leave open whether the segment has positive length.

## Expected log length and the lower tail

Use first a fair seed as well as fair colors. Put \(L_n=L_n(\mathrm{seed})\), \(L_0=1\), and \(Y_n=\log L_n\). The information \(\mathcal F_j\) determines the first \(j\) choices, counting the seed first. It determines \(L_j\) but leaves the final color hidden. At \(j=0\) the seed is still hidden. For all \(n\ge1\) simultaneously,
\[
               \exp(Y_{j+n}-Y_j)=\frac1{L_j}
                       \sum_{a=1}^{L_j} L_n^{(a)}.                       \tag{2}
\]
Here one follows the descendants of each letter of the word at stage \(j\). Conditional on \(\mathcal F_j\), each **whole path** \((L_n^{(a)})_{n\ge1}\) has the original fair-seed law. The letter is fair by complementation. Each subsequent color entering its descendants is the next fresh bit up to a flip determined by all previous choices. Different letters can be strongly dependent.

Let \(m_j=E Y_j\). By Jensen in (2), \(m_{j+n}\ge m_j+m_n\). Similarly the moments of \(L_n^t\) are submultiplicative at \(t<0\). Write
\[
 U=\lim_n m_n/n=\sup_n m_n/n,\qquad
 P(t)=\lim_n n^{-1}\log E L_n^t=\inf_n n^{-1}\log E L_n^t\quad(t<0).
\]
Jensen gives \(P(t)\ge tU\). Dividing the infimum bound by negative \(t\), then taking \(t\uparrow0\) at fixed \(n\), gives \(P'_-(0)\ge m_n/n\). Thus \(P'_-(0)=U\). Near zero \(P(t)=\Psi(t)\). Indeed delaying the first 2 by \(k\) singleton stages has probability \(2^{-k-1}\) for \(0\le k<n\) and leaves the remaining seed-2 recipe unchanged, while all \(n\) delays have probability \(2^{-n}\). The exponential rate of this sum is \(\max(-\log2,\Psi(t))\). Hence \(U=u\). The exponent inequalities above follow from the chord from \(-d\) to 0, the finite lower extreme and Jensen. In particular \(u\ge\log(4/3)>0\).

For any \(\delta>0\), a fixed sufficiently small negative \(t\) gives \(P(t)-t(u-\delta)<0\). Markov's inequality gives an exponential lower-tail estimate for the fair seed and therefore for each fixed seed, since each had probability \(1/2\). By (2) the same bound works conditionally for \(Y_{j+n}-Y_j\) at **every** start \(j\), with the same constants. Borel–Cantelli gives \(\liminf Y_n/n\ge u\) almost surely.

## A maximal estimate for fast segments

The needed upper bound is less immediate. An atypically fast input letter can dominate a sum of expansion lengths. We compare successes across **a window of possible durations**, allowing the winning duration to depend on the letter.

Fix \(b>u,\ \eta>0\), integers \(K\le H\) with \(K\ge1\), and put
\[
 p=\Pr\{\exists n\in[K,H]:Y_n\ge(b+\eta)n\},\qquad
 z=\sum_{n=K}^H e^{-\eta n}.
\]
If \(z<1\), then
\[
                         \boxed{\quad p\le z+(1-z)u/b .\quad}      \tag{3}
\]

Call a start \(j\) good if \(Y_{j+n}-Y_j\ge bn\) for some \(n\in[K,H]\). Given \(\mathcal F_j\), the expected fraction of letters whose individual path meets the higher threshold at some such \(n\) is \(p\), by (2). At a start which is not good, the fraction meeting it at one fixed \(n\) is at most \(e^{-\eta n}\), by comparison with the sum at that \(n\). Thus the fraction ever meeting it is at most \(z\) at such a start and always at most one. In particular the conditional probability of a good start is at least \((p-z)/(1-z)\).

Partition a realized path of length \(M>H\) from the left. When at least \(H\) steps remain, use a witnessing interval at a good start, and a single step otherwise. Leave the final fewer than \(H\) steps unused. All increments are nonnegative. The good intervals have total length at least \(M-H\) minus the number of bad starts among **all** \(0,\ldots,M-H\), including skipped starts. Therefore
\[
 E Y_M\ \ge\ b\left(M-H-(M-H+1)\frac{1-p}{1-z}\right).
\]
No selected starting index is being treated as a stopping time. Divide by \(M\) and let \(M\to\infty\) to get (3).

For \(c>u\), let \(E_c=\{\limsup Y_n/n>c\}\). Its probability is zero or one. Indeed for each \(j\) take just the first letter in (2). Its future log length exceeding rate \(c\) in limsup implies the same for the whole path. The conditional probability of \(E_c\) given \(\mathcal F_j\) is therefore at least \(\Pr(E_c)\) almost surely. The increasing fields reveal the path, so their conditional probabilities converge to its indicator. This proves the assertion.

Take \(b+\eta=c\) with \(b>u\). Let \(H\to\infty\), then \(K\to\infty\) in (3). The probability of \(E_c\) is at most \(u/b<1\), hence zero. Taking a countable sequence of \(c\downarrow u\) finishes the fair-seed proof of (1).

## Other seeds and padded lengths

Both fixed seeds inherit the almost sure conclusion. In any finite input, each letter receives a fair sequence of future entering colors, so its log length divided by \(n\) tends to \(u\) almost surely. Summing finitely many lengths preserves this rate. There are only countably many finite inputs.

The same proof gives a lower bound for padded lengths by following one original letter, or one from the first nonempty padded generation. For an upper bound surround the fixed nonempty input by three 2's on each side and use literal integrations. Choose the entering color so that the interior word receives its prescribed fair color, by flipping if necessary according to the current left margin. The global color is still conditionally fair. A margin of three sites has total digit sum at least four initially and at every subsequent integration, since an integrated word has no triple. After including the new padded site at that edge at least three sites remain. This couples the padded word to a subinterval of a literal output at every step. The upper bound in (1) applied to that output completes the proof.

## A segment of eigenmeans using just one path

On an almost sure fair trajectory from 2 write \(v_j\) for the current word, \(l_j=|v_j|\), and \(\nu_j\) for its periodic repetition with a uniform shift. The length ratio \(\lambda_j=l_{j+1}/l_j\) is the mean digit in \(v_j\). Before revealing its last color, the two possibilities for \(\lambda_j\) sum to 3. With conditional probability at least \(2^{-k}\), the next \(k\) such means are all at least \(q\). Test successive disjoint groups of \(k\) decisions. The probability of failure on \(m\) consecutive groups is at most \((1-2^{-k})^m\) by successive conditioning. Thus for every \(k\) there are arbitrarily late blocks with \(l_{a+k}/l_a\ge q^k\).

Fix \(e^u<r<q\). Take such a block starting at \(a\ge k\), and set \(w_j=l_j/r^j\). Then \(w_a/w_{a+k}\le(r/q)^k\). By (1), \(w_j\to0\), so choose \(b>a+k\) with \(w_b/w_{a+k}\le(r/q)^k\) too. Average \(\nu_a,\ldots,\nu_b\) with weights \(w_j\), normalized to sum one. As \(k\to\infty\) every weak limit is a stationary law on smooth rows. Indeed smoothness holds off periodic joins, whose density tends uniformly to zero. On any fixed test cylinder, the local rule for reading runs at starts gives
\[
          A\nu_{j+1}=(l_j/l_{j+1})\nu_j+O(1/l_{j+1}).
\]
For the finite periodic approximants use the cylinder test at interior runs, with an arbitrary bounded local convention where a join violates smoothness. Only boundedly many starts near that join affect the identity. After multiplication by \(w_{j+1}\) the main term is \(w_j\nu_j/r\). The two endpoint errors vanish by the displayed weight comparisons, and the normalized cylinder error is \(O(1/l_a)\). Thus every limit satisfies \(A\nu=\nu/r\), forcing its mean digit to be \(r\).

The lower endpoint \(e^u\) follows by compactness if \(e^u<q\). At \(q\) the canonical law is available. Combine with the [extreme-speed construction](eigenlaws.md) for the rest of the asserted set. This argument gives no inclusion of these laws in the prefix hull of the classical word.

## Consequences for word counts

The following conditions are equivalent by (1), the fair-color conditional rule and bounded martingale differences.

* \(u=\log q\).
* In a fair trajectory from 2, the Cesàro mean of the squared digit-sign averages tends almost surely to zero.
* Every stationary fair integration process of [the variational formula](variational.md) has mean digit \(q\) at almost every state.

For the second assertion, if \(D_j\) is the mean digit sign of the current word, the conditional expectation of \(\log(\lambda_j/q)\) before revealing the last color is \(\tfrac12\log(1-D_j^2/9)\). Its negative lies between \(D_j^2/18\) and \(D_j^2/16\). The averages of the bounded centered differences tend to zero almost surely, for example by the martingale strong law. The third assertion uses the minimum over stationary fair processes in that formula and equality in Jensen.

In particular the case \(u<\log q\) forces \(1+d\ge1+\log2/u>\log3/\log q\) for the smooth complexity exponent. A smaller-than-central typical fair growth rate would thus force both a larger complexity exponent and an interval of noncentral stationary eigenmeans. Even \(u=\log q\) alone would not prove that \(L_n/q^n\) retains its mass. See [length regularity](regularity.md) for the stronger criterion.

## The other sampling law on the same forward tree

There is a second pathwise result. Return to the fair seed experiment and write \(\mathbb P\) for the original probability. Set
\[
            d\mathbb Q|_{\mathcal F_n}=(L_n/q^n)\,d\mathbb P|_{\mathcal F_n},
         \qquad w=\Psi'_+(1)=\log q+J .
\]
The lengths divided by \(q^n\) form a mean-one martingale, so this defines a consistent law on **forward** paths. The identity for \(w\), the convergence \(E_\mathbb Q Y_n/n\to w\), and an exponential upper tail above \(w+\delta\) are in [the pressure proof](length_pressure.md). They only involve single-height laws. In particular an almost sure limit on a sequence of *enclosing* tiles under a stationary horizontal law would not, on its own, prove an almost sure limit on this different coupling.

**Theorem.** On the infinite forward path,
\[
                \boxed{\quad Y_n/n\longrightarrow w
                                    \quad\mathbb Q\text{-almost surely}.\quad}  \tag{4}
\]
The two rates satisfy \(u\le\log q\le w\). They are computed from opposite exterior derivatives of the same convex function.

**Proof.** At any start \(j\) condition on \(\mathcal F_j\). Under \(\mathbb Q\) the next \(n\) choices have density \(L_{j+n}/(L_jq^n)\) relative to fresh fair choices. By (2) this is a uniform mixture of densities \(L_n^{(a)}/q^n\). Each is itself consistent across \(n\), since a fresh color is fair at that letter's descendants. We may therefore first select a uniform \(I\) among the \(L_j\) letters and then use its density at every time. The selected descendant length process has the original \(\mathbb Q\) law. Moreover
\[
          \Pr(I=a\mid\mathcal F_{j+n})= L_n^{(a)}/L_{j+n}
\]
in this mixture. The auxiliary index may be introduced separately at each start.

Apply the preceding window proof to the nondecreasing process \(Z_n=n\log2-Y_n\), now with mean rate \(v=\log2-w\). At a start \(j\) consider the event
\[
       n\log2-\log L_n^{(I)}\ \ge (b+\eta)n
            \quad\text{for some } K\le n\le H,\qquad b>v .
\]
Its conditional probability is the corresponding probability \(p\) under \(\mathbb Q\) from the beginning. If at a given \(n\) the entire increment \(Z_{j+n}-Z_j\) is less than \(bn\), the posterior probability that the selected letter meets this higher threshold is at most \(e^{-\eta n}\). Indeed each eligible length is at most \(2^n e^{-(b+\eta)n}\), and the average length exceeds \(2^n e^{-bn}\). Summing over \(n\) gives
\[
 \mathbb Q\{\exists n\in[K,H]:Z_{j+n}-Z_j\ge bn\mid\mathcal F_j\}
                                      \ \ge\ p-z .
\]
Here the bound for each \(n\) uses only the event at that \(n\), before taking the union. Partitioning as above yields \(p\le v/b+z\).

For the zero-one step, if \(\limsup Z_n/n>c\), the selected descendant must also have limsup above \(c\) for its own process, since its length is bounded by \(L_{j+n}\). Thus the conditional probability of the whole-path event at every \(j\) is at most its unconditional probability. Martingale convergence again forces probability zero or one. Send \(H\) and then \(K\) to infinity with \(v<b<b+\eta=c\). The window inequality forces probability zero. Combining with the exponential upper tail for \(Y_n/n\) proves (4).

The conclusion holds on the fixed-seed-2 tree with density \(L_n(2)/(2q^{n-1})\) at height \(n\ge1\), by conditioning on the seed. More generally on the tree from any fixed word \(v\) one can use the density \(L_n(v)/(q^{n-1}\sum v_i)\) before revealing the final orientation. This is the mixture over its letters with initial weights \(v_i/\sum v_i\). The chosen letter gives the lower rate by (4). For the upper rate, for any \(t>1\) the unweighted moment is at most \(|v|^t E L_n(2)^t\) by convexity and the phase permutation rule. Use the right derivative of \(\Psi\) at 1 and Markov's inequality under the tilt.

At a fair seed with \(J>0\), (4) states exponential growth of the likelihood along \(\mathbb Q\)-typical paths. A strictly negative fair log likelihood rate would require \(u<\log q\), which has not been deduced from \(J>0\) here. The [geometry of the forward tree](tree_dimension.md) makes use of both couplings.

## Observing the path one generation at a time

The [tilted path theorem](tilted_path.md) recovers the distribution of horizontal ergodic components and approximates the canonical word law at growing lengths by averaging generation laws, with no hypothesis on growth. Under fair starting colors the [two-letter criterion](fair_windows.md) characterizes \(u=\log q\) by the time average of just the change rate, and gives a total variation bound. [The positive-operator argument](one_path.md) recovers the whole component distribution from the fair path under divergence of the sum of normalized lengths. These are results about ensembles and almost sure time averages.

Starting a new independent marked block at regular vertical intervals leads to the [raw-prefix dimension bound](raw_levels.md) \(\dim_H X\ge1+\log2/u\) and to an exact dimension for the corresponding information level.
