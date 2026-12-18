# Growth of the allowed color lists as stationary entropy

17 December 2026 · Proposed proof for review

Keep a whole infinite list of colors at the successive ordinary cuts. A step from \(c v\) drops \(c\) and leaves either \(v\) or \(g_{3-c}^{-1}v\), where \(g_d(a w)=(3-a)g_a^d w\). Each choice has probability \(1/2\), independently over time. Write \(Q\) for this transition. We allow any nonempty closed set \(A\) of lists preserved by **both** moves. In particular take
\[
      A_W=\overline{\{f_i:i\ge1\}},\qquad
      f_i=(2-(S^j(i)\bmod 2))_{j\ge0}
\]
for \(W=22112122\ldots\) and its prefix sum \(S\). The two images are the lists at \(S(i)\) and \(S(i)-1\), both positive.

We use bits. Let \(A[n]\) denote the allowed prefixes of length \(n\), and \(H_n(f)\) the entropy of the [walk endpoint](walk_limits.md) in column \(f\). For a probability \(\alpha\) supported on \(A\) and stationary under \(Q\), set
\[
      h(\alpha)=\lim_{n\to\infty}H(\alpha[n])/n,\qquad
      \beta(\alpha)=\int\psi\,d\alpha .
\]
Here \(\alpha[n]\) is its prefix distribution and \(\psi\) measures the limiting information about the first side. Such probabilities exist by averaging iterates of any initial law and using continuity of \(Q\) on continuous functions.

**Theorem 1.** For every real \(t\),
\[
  \lim_{n\to\infty}\frac1n\log_2
            \sum_{f\in A[n]} 2^{tH_n(f)}
       =\max_{\alpha Q=\alpha,\ \alpha(A)=1}
                         \big\{h(\alpha)+t\beta(\alpha)\big\}.       \tag{1}
\]
Every limit in this statement exists. In particular \(\lim_n n^{-1}\log_2|A[n]|=\max h(\alpha)\). For the complete list space the maximum is one, attained only by independent fair colors. Also
\[
 \lim_n\frac{\min_{f\in A} H_n(f)}n=\min_\alpha\beta(\alpha),\qquad
 \lim_n\frac{\max_{f\in A} H_n(f)}n=\max_\alpha\beta(\alpha).        \tag{2}
\]
Both extremes are attained by stationary laws ergodic in walk time. The almost sure information rates in those experiments achieve the two values.

## 1. Recording the visited colors

Run the chain with initial state \(Y_0\) of law \(\alpha\). Record the pairs \(\xi_j=(c_j,b_j)\), where \(c_j\) is the color at the site actually visited and \(b_j\) the fresh side. A block of \(n\) pairs is in bijection with the initial ordinary \(n\)-list and the \(n\) sides. For fixed sides one reconstructs the list from the end, repeatedly sending \(v\) to \(c\,g_{3-c}^{b}v\). Hence
\[
                 H(\xi_0,\ldots,\xi_{n-1})=n+H(\alpha[n]).          \tag{3}
\]
This holds for any initial law and also on any later block with the corresponding starting law.

Under stationarity the entropy rate of this finite-alphabet process exists by subadditivity. Consequently \(h(\alpha)=\inf_n H(\alpha[n])/n\) exists, is upper semicontinuous and belongs to \([0,1]\). It is affine since the entropy cost of specifying which of two laws was chosen is at most one bit per block. For equality at one every finite prefix must be uniform. The product of fair colors is stationary since both list permutations preserve each finite uniform distribution. This proves the uniqueness assertion about maximal entropy.

The other functional is continuous and affine by [uniform convergence of the first-side information](walk_limits.md#1-the-loss-of-information-about-the-first-choice). From (4) there, for **any** starting law \(\sigma\), with \(\bar\sigma_n=n^{-1}\sum_{j<n}\sigma Q^j\),
\[
          0\le E_\sigma H_n-n\!\int\psi\,d\bar\sigma_n\le\log_2 3.    \tag{4}
\]
Every limit of \(\bar\sigma_n\), even for starting laws varying with \(n\), is stationary by telescoping.

## 2. The variational argument

Write \(Z_n\) for the sum in (1). For any stationary law on \(A\), the entropy inequality for the weights \(2^{tH_n(f)}\) gives
\[
          \log_2 Z_n\ge H(\alpha[n])+t E_\alpha H_n .
\]
Divide by \(n\) and use (4). Conversely choose a representative in \(A\) for each prefix and assign the normalized weights to them, giving \(\sigma_n\). This gives equality with \(\sigma_n\) in the finite inequality. Pass to a subsequence realizing the upper limit and along which \(\bar\sigma_n\) converges, writing \(\alpha\) for the limit.

Fix \(k\). Bound the entropy of the \(n\) pairs from \(\sigma_n\) by the sum of the entropies of disjoint length-\(k\) blocks and the two uncovered ends. Do this for each of the \(k\) offsets. Summing counts each full block starting at \(0,\ldots,n-k\) once. Each uncovered pair costs at most two bits. Adding the remaining block starts through \(n-1\) and using concavity of entropy together with (3) gives
\[
         \frac{H(\sigma_n[n])}{n}
          \le\frac{H(\bar\sigma_n[k])}{k}+\frac{4k}{n}.
\]
Take the limit on the subsequence and then the infimum over \(k\). For the second term use (4) and continuity. This proves (1).

For (2) apply (4) to point masses realizing the extrema and to stationary initial laws. Each extremizing face of the compact convex set of stationary probabilities has an extreme point. Extreme stationary laws give time-ergodic Markov chains. To recall the argument, use an invariant event of the one-sided process with states and sides. Its conditional expectation given the history up to the current state is a fixed function of that state by invariance and the Markov property. These conditional expectations form a stationary bounded martingale, so their squared norms force them to be constant along time. Their limit is the event indicator. Conditioning on a nontrivial such event would split the stationary state law into two stationary laws. The bilateral process has the same ergodicity by approximation by finite blocks and time translation.

For a time-ergodic law the time average of \(\psi(Y_j)\) converges to \(\beta(\alpha)\). The [pathwise comparison](walk_limits.md#4-a-pathwise-comparison) therefore gives \(I_n/n\to\beta(\alpha)\) almost surely. Given \(Y_0=f\) the conditional expectation of \(I_n\) is \(H_n(f)\), so \(H_n(f)/n\) also tends to this number for \(\alpha\)-almost every list by bounded convergence on the conditional paths.

## 3. The exponent of the prescribed word

Use \(a_W=\max\{h(\alpha):\alpha Q=\alpha,\ \alpha(A_W)=1\}\). If \(P_W(n)=n^{1+d_W+o(1)}\) counts the distinct length-\(n\) factors of \(W\), then
\[
  \boxed{\displaystyle
     \frac{a_W}{\log_2(1.500015600271525)}
      \le d_W\le
     \frac{a_W}{\log_2(1.499984389662743)} .}                         \tag{5}
\]
Furthermore \(a_W=1\) if and only if **every smooth word occurs in \(W\)**.

Indeed the [factor exponent formula](classical_complexity.md) uses allowed color lists of length \(n\) at seed digit 2. Let their number be \(B_n\), including the site zero if necessary. Then
\[
                     B_n-1\le |A_W[n]|\le 3 B_n .
\]
Only the initial site could be lost. From an occurrence of a list at a digit 1 advance to the next 2, crossing one or two ones. The map on the list is a fixed permutation for each of the two distances. Thus \((\log_2 B_n)/n\to a_W\). Combine the defining zero of the negative length pressure in that formula with the [two uniform growth bounds](growth.md) on seed-2 tiles. Specifically the sum of the \((-d_W)\)-powers of their lengths has zero exponential rate. Bounding each length between constants times the two bases to power \(n\) gives (5).

If \(a_W=1\), uniqueness in §1 gives the full fair law supported on \(A_W\), so \(A_W\) is the whole list space. Every finite list occurs, since its cylinder is open. The [last step of a walk](walk_language.md#1-the-tests) then gives every possible seed with every finite color list. The padded expansions in that paper contain all smooth words. Conversely if every smooth word occurs, realize any finite list by integrating an interior marked site in a smooth row and using those colors. A finite neighborhood in the final row fixes the runs through the finitely many required differentiations, including their colors. One can enlarge the neighborhood on the left to keep the recovered site positive. Its occurrence in \(W\) realizes the list. This proves the claimed equivalence.

There is a useful strictness statement. On the full list space the function of \(t\) in (1) is differentiable at zero, with derivative the [random-column rate](walk_information.md) in bits. For any maximizers as \(t\to0\), every limit has entropy one by upper semicontinuity, so continuity of \(\beta\) proves this by the two supporting-line inequalities. On a proper closed invariant subset the intercept is strictly smaller. The remaining question for \(W\) is which intercept applies. Even establishing the full intercept would leave the ordinary frequencies to be determined.
