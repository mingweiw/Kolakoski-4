# Information in an endpoint ray and in the remaining colors

17 December 2026 · Proposed proof for review

Let \(a_n\) be an [entrance law](walk_entrance.md) of ordinary colors for the walk choosing the two sides of a run start with equal probability. Thus the law \(a_n\) at time \(-n\) is obtained from \(a_{n+1}\) by one move. Its endpoint ray has law \(\eta\). The fair entrance has uniform distributions \(\lambda_n\) and endpoint law \(\nu\). Write \(A_n\) for the terminal digit and the \(n\) nearest greedy trits, and \(\eta_n,\nu_n\) for the distributions of \(A_n\). Use bits for both entropy and relative entropy.

**Theorem 1.** For all \(n\),
\[
 \begin{aligned}
 \left|H(\eta_n)-H(a_n)-\sum_f a_n(f) H_n(f)\right|
       &\le\log_2 7,\\
 -\log_2 27\ \le D(\eta_n\Vert\nu_n)-D(a_n\Vert\lambda_n)
       &\le\log_2 56 .
 \end{aligned}                                                       \tag{1}
\]
Here \(H_n(f)\) is the [fixed-column endpoint entropy](walk_limits.md). On infinite rays there is the exact identity
\[
            D(\eta\Vert\nu)=\lim_n D(a_n\Vert\lambda_n),             \tag{2}
\]
including infinite values. The two likelihoods compared in (1) have a uniformly bounded probability of a large logarithmic difference, made precise below.

## 1. Two records of the same experiment

Run the process on past pairs of visited colors and sides. Write \(F\) for the ordinary list at time \(-n\) through time zero, and \(X\) for the final position relative to the ordinary cut from that site. The record \(Y=(F,X)\) has probabilities \(a_n(f)\pi_n^f(x)\) since the sides are uniform given \(F\). Given \(A=A_n\) there are at most seven possible \(Y\). Given \(Y\), the first three letters at time \(-n\), one of six possible triples, fix \(A\). These are the [bounded choices in the endpoint proof](walk_information.md#1-two-descriptions-of-the-outcome). In particular they do not require independence between the triple and \(F\). This proves the first assertion of (1).

Define, at the sampled records,
\[
       R=\frac{\eta_n(A)/\nu_n(A)}{2^n a_n(F)},\qquad
       q(A)=2^n\nu_n(A).
\]
We claim
\[
                        E R\le56,\qquad E(1/R)\le27 .              \tag{3}
\]
Indeed \(R=\eta_n(A)\pi_n^F(X)/(\Pr(Y)q(A))\). The second factor \(\pi_n^F(X)/q(A)\) is at most eight by the [path identity](walk_fixed.md#1-counting-paths-with-the-same-six-matrices). The expectation of \(\eta_n(A)/\Pr(Y)\) is at most seven, by conditioning on \(Y\), then summing over each \(A\) and its at most seven neighbors.

For the reverse direction,
\[
          E(1/R)=\sum_{A:\,\eta_n(A)>0}q(A) E[a_n(F)\mid A].
\]
Bound the conditional mean by the sum of \(a_n(f)\) over the lists compatible with \(A\). For fixed \(f\), all compatible addresses arise by trying the six triples. For each triple the reachable interval meets at most three shifted \(n\)-tiles. Within one such tile the sum of \(q(A)\) is at most \(3/2\), by the [key mass estimate](walk_information.md#3-extreme-probabilities-and-the-cost-of-specifying-a-tile). Thus the sum over addresses for a given list is at most \(6\cdot3\cdot3/2=27\). This proves (3), and with Jensen's inequality gives the second assertion of (1). Also
\[
                      \Pr\{|\log_2 R|>t\}\le83\cdot 2^{-t}.
\]

For (2), the past pairs determine the ray and their conditional distribution given that ray is the **same kernel** for both laws by the [reset proof](walk_entrance.md#3-a-common-conditional-law-given-the-ray). The two data processing inequalities give equality of the full relative entropies. Restricting past pairs to the last \(n\) positions gives, in equivalent coordinates, the list and \(n\) independent fair sides. The restricted discrepancy is exactly \(D(a_n\Vert\lambda_n)\). These restrictions increase to the entire past field, proving (2) by the increasing finite-partition formula for relative entropy.

## 2. Rates under stationarity

Now take a [stationary list law](walk_stationary.md) \(\alpha Q=\alpha\). Write \(Y_t\) for the whole future ordinary list at time \(t\), \(\xi_t=(c_t,b_t)\) for the visited color and side, \(x_t\) for the forward ray at the mark. The use of \(Y_t\) here concerns the state of the chain. In §1 the unsubscripted \(Y\) was a finite record. Use the stationary bilateral version of the process. Its terminal law has \(a_n=\alpha[n]\).

If the chain is ergodic in time, almost surely under \(\eta\)
\[
 \begin{aligned}
       -n^{-1}\log_2\eta_n(A_n)&\longrightarrow h(\alpha)+\beta(\alpha),\\
       -n^{-1}\log_2\nu_n(A_n)&\longrightarrow 1+\beta(\alpha),\\
        n^{-1}\log_2(\eta_n(A_n)/\nu_n(A_n))&\longrightarrow1-h(\alpha).
 \end{aligned}                                                       \tag{4}
\]
Indeed apply the Shannon–McMillan–Breiman theorem to the pairs in the backward direction. A length-\(n\) pair block has probability \(2^{-n}\alpha[n](F)\), and the pair entropy rate is \(1+h(\alpha)\). Hence the list information per symbol tends to \(h(\alpha)\). From the [pathwise estimate](walk_limits.md#4-a-pathwise-comparison) over the last \(n\) steps and the backward ergodic theorem, the endpoint information \(-\log_2\pi_n^F(X)\) divided by \(n\) tends to \(\beta(\alpha)\). The two-sided comparison (2) of the [offset calculation](walk_offsets.md) gives the same limit for \(-n^{-1}\log_2 q(A_n)\) by Borel–Cantelli. Finally use (3). The corresponding limits for entropies and relative entropy in (4) follow from (1) and the stationary mean formula even without ergodicity.

## 3. Prediction from a current ray

Let \(K_x\) be the conditional distribution of \(Y_0\) given \(x_0=x\). In this section \(x(0)\) denotes the leading digit of \(x\). We have
\[
   H(Y_0[k]\mid x_0)=k h(\alpha),\qquad
                K_{Tx}=(g_{x(0)})_*K_x                             \tag{5}
\]
for every \(k\), with the second identity almost surely and \(T\) the horizontal shift.

Here are the conditioning details. The conditional distribution of past pairs given the present ray and any finite future list is still the common kernel of §1. For a past block of desired length \(m\), read through a reset at some depth \(j\ge m\). Given all earlier pairs and \(Y_{-j}[j+k]\), the \(j\) sides are uniform. This follows by first starting still earlier, specifying the longer ordinary list and the sides up to time \(-j\), then passing to the earlier field. In the fixed column all compatible paths to an observed ray must start at its greedy ancestor at depth \(j\). They all reach the same offset of that tile. Thus they all give the **same** future \(k\)-list, while their conditional weights remain equal. The resulting distribution on the last \(m\) pairs is determined by the ray alone. Partition by the first suitable reset.

Consequently conditioning on the entire past of pairs gives the same conditional law of \(Y_0[k]\) as conditioning on \(x_0\), since the ray is itself determined by that past. The next \(k\) pairs are equivalent to this list and the \(k\) fresh sides independent of it and of that past. Their conditional entropy given the past is \(k(1+h(\alpha))\) by stationarity and the entropy rate formula. Subtract \(k\) to obtain the first part of (5).

For the second, take a tile containing the mark and the site one place to its right. Read higher trits through a reset at depth \(j\) above that tile. Again specify the earlier pairs and the list through \(j+k\) steps. At the two offsets every path must come from the same greedy ancestor, and their path counts have ratio \(D_1(x)\) by the [fixed-column proof](walk_fixed.md#3-passing-exact-ratios-to-the-limit). With this extra list information, translating the mark advances the future \(k\)-list by exactly \(g_{x(0)}\). Thus the joint law has the same translation ratio with that change of list. Partition into the countably many such substitutions, as for the ray marginal. Disintegrate and cancel the positive marginal ratio to get (5) on each finite list, hence on the full list space.

## 4. A restriction under horizontal ergodicity

Suppose the endpoint law \(\eta\) is ergodic for nonsingular horizontal translation. Then
\[
                  h(\alpha)\in\{0,1\}.
\]
If it is one the list law is fair and \(\eta=\nu\). If it is zero the entire ordinary future list is a measurable function of the current ray.

Indeed let \(q(x)=K_x\{c_0=2\}\). By (5), \(q(Tx)=1-q(x)\). Therefore \(|q-1/2|\) is almost surely a constant \(r\). If \(0<r<1/2\), there is a strictly preferred color at each parent mark, and it changes to its opposite upon moving the mark one parent site. In the child row, go to a run start and compare its color with the preferred color of its derivative there. This comparison is invariant under changing the run, since both colors alternate. The test is measurable on the child ray using its almost surely unique bilateral extension, and applies along all translates by nonsingularity. In the stationary experiment its probability of agreement is \(1/2+r\), since it can be performed at the actual chosen run, even when the walk lands on its left. This contradicts horizontal ergodicity of the child law, which by time stationarity is again \(\eta\).

The cases \(r=0,1/2\) now give the assertions by (5) and uniqueness of the entropy maximizer. The argument does not decide whether a zero-entropy stationary law exists, or whether \(\nu\) is itself horizontally ergodic.
