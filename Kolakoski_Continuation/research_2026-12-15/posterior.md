# A support test using the whole future of an expanding word

16 December 2026

In the [forward trit construction](ray_offsets.md) write \(H\) for the seed and all successive colors. Its probability law is \(Q\). The fair independent bit law on the same lists is \(P\). Put \(q=3/2\), \(L_i\) equal to the length after \(i\) integrations and \(M_i=L_i/q^i\). On the first \(i\) bits (including the seed), \(dQ=M_i\,dP\). The last orientation of the word at depth \(i\) is irrelevant to its length.

Of the \(L_i\) positions possible at that depth given the first \(i\) bits, let \(N_i(H)\) be the number having **positive conditional probability given the entire infinite history**. This is a support count. A position is counted in full however small its positive probability. Write \(\mu_H\) for the conditional law of the trit sequence and \([t]_i\) for the first \(i\) trits of \(t\).

**Theorem 1.** There is an equality of limits in \([1,\infty]\),
\[
           \boxed{\quad \lim_i q^{-i} E_Q N_i
                         =\lim_i E_P M_i^2 .\quad}                  \tag{1}
\]
In particular, boundedness on **one subsequence** on the left implies that no position at any finite depth is ever eliminated, for almost every history. In that case \(P,Q\) are equivalent, \(N_i=L_i\) simultaneously and the two expectations in (1) agree at every depth. If \(P,Q\) are singular, keeping only the positions still possible after revealing the infinite future cannot reduce the left side to a bounded subsequence.

There is an equivalent criterion for [regularity](regularity.md), which asks only for some positive moment improvement over the first moment. Write \(S\) for the shift on trit sequences. With \(\alpha(t)=\mu_{H(t)}([t]_1)\), regularity is equivalent to existence of a positive finite integrable \(Z\) on the fair trit space such that
\[
                         q\alpha(t)=Z(t)/Z(St) .                   \tag{2}
\]
If this holds the solution is unique up to a constant factor. Normalized to have mean one it is \(1/\lim M_i\) evaluated on \(H(t)\).

These equivalences require an asymptotic hypothesis to give a regularity conclusion. In particular the infinite conditional support in (1) is not determined by a finite enumeration.

## From the support to a ratio

Let expectations without subscripts use independent trits, write \(b=\log(q\alpha)\) and \(B_i=\sum_{r<i}b\circ S^r\). The [conditional product formula](ray_offsets.md) gives
\[
           E b=-J\le0,\qquad
           B_i=\log(q^i\mu_H([t]_i)),\qquad
           E e^{-B_i}=q^{-i}E_Q N_i .                             \tag{3}
\]
For the last identity, conditional expectation cancels each strictly positive probability. There are only finitely many such prefixes at fixed \(i\).

Suppose \(E e^{-B_{n_j}}\le C\) along \(n_j\to\infty\). Jensen gives \(J=0\), and \(E|B_{n_j}|=2E B_{n_j}^-\le2C\). In fact \(\sup_i E|B_i|\le4C\). To see this, fix \(i\) and use
\[
       B_i-B_i\circ S^{n_j}=B_{n_j}-B_{n_j}\circ S^i .
\]
By mixing the pair on the left tends in distribution to two independent copies of \(B_i\). Truncating the absolute difference and then increasing the truncation gives \(E|B_i-\widetilde B_i|\le4C\). Jensen and the zero mean give the claim.

Here are details passing from this bound to a ratio, to avoid assuming a bounded transfer function. Extend the trits to the two-sided Bernoulli space with probability \(\lambda\). Along a subsequence take a weak limit \(\zeta\) of the signed measures with densities \(k^{-1}\sum_{i=1}^k B_i\) with respect to \(\lambda\). This is possible by the variation bound and compact metrizability. Subtract the pushforward by \(S^{-1}\). The densities of the differences are \(b-k^{-1}\sum_{i=1}^k b\circ S^i\), which tend to \(b\) in \(L^1\) by the ergodic theorem (or first by bounded approximation). Both shifts are continuous. Taking the absolutely continuous part of \(\zeta-(S^{-1})_*\zeta=b\lambda\) gives
\[
                       b=f-f\circ S
\]
with \(f\in L^1\). The two parts of the Lebesgue decomposition are preserved separately by an invertible measure-preserving shift. Moreover \(f\) uses only the nonnegative trits up to null sets. Indeed \(f=B_i+f\circ S^i\), and \(f\circ S^i\) is approximable with vanishing \(L^1\) error by functions of nonnegative trits, by approximating \(f\) on \([-i,i]\) first.

Put \(Z=e^f\). Mixing once more, this time using \(e^{-B_{n_j}}=Z(S^{n_j}t)/Z(t)\) and truncating the two factors, gives \(E Z\cdot E(1/Z)\le C\). Thus (2) has an integrable solution.

## Why the ratio forces fair histories

For this direction assume only (2) with \(0<Z<\infty\), \(E Z=1\), and again put \(f=\log Z\). A key point is that \(Z\) must be measurable in \(H\).

Conditionally on \(H\) and the first \(i\) trits, the tail \(S^i t\) has the conditional trit law for its own history \(H_i=H(S^i t)\). Indeed the first \(i\) trits specify the selected position at step \(i\) and the colors through \(i-1\). The seed of the tail is read from the next color and the position parity. The remaining entering colors at that position are obtained by passing through the preceding letters at each step. This is an invertible triangular change of bits when the initial trits are fixed. Thus the information \((H,t_0,\ldots,t_{i-1})\) is exactly \((H_i,t_0,\ldots,t_{i-1})\), and those initial trits are independent of the unconditioned tail.

For a real \(u\), let \(R(H)=E(e^{iu f}\mid H)\). Since \(B_i\) is known from \(H\) and the first \(i\) trits, the conditional expectation of \(e^{iu f(t)}\) given this information equals \(e^{iu B_i}R(H_i)\). Its mean squared modulus is independent of \(i\). As the information increases to all trits the mean squared modulus tends to one. Hence \(e^{iu f}\) is \(H\)-measurable. Apply this to \(u=1/k\) for all positive integers \(k\), then recover \(f\).

Write \(Z=Z(H)\) and \(dR=Z\,dQ\), now using \(R\) for a probability. For \(a=1,2\) consider the trit \(\tau_a\) selecting the first child at seed \(a\). On that event
\[
                    H=(a,H_1)
\]
by the absence of a preceding site. For any Borel set of histories \(E\), write \(aE\) for prepending \(a\). By (2), on that event \(Z(H)=q\mu_H([\tau_a])Z(H_1)\). Consequently
\[
 \begin{aligned}
 R(aE)&\ge E_Q[{\bf1}_{aE} Z(H){\bf1}_{\{\mu_H([\tau_a])>0\}}]\\
      &=q E[{\bf1}_{\{t_0=\tau_a\}}{\bf1}_{\{H_1\in E\}} Z(H_1)]
        =\tfrac12 R(E).
 \end{aligned}
\]
For the middle equality, a history with positive conditional probability for that trit has \(H_1\) equal to the dropped history on that branch. With \(E\) the full space, the two inequalities are equalities. Applying them also to complements proves equality on all Borel sets. Iteration on cylinders gives \(R=P\). Thus \(P\) and \(Q\) are equivalent, proving regularity and identifying \(Z\). The argument allows missing branches at the outset.

Conversely in the regular case let \(M=\lim M_i\), so \(dQ=M\,dP\) and the laws are equivalent. On the observed trit sequence,
\[
  \alpha(t)=\lim_k\frac{L_{k-1}(St)}{L_k(t)}
                   =\frac{M(H_1)}{q M(H)}
\]
by the offset formula. Hence \(Z=1/M\) works and has mean one. Uniqueness follows by shift ergodicity applied to a ratio of solutions.

## Full support and the limit

In the regular case all admissible positions at any given finite stage have positive limiting probability. Fix a stage \(i\) and condition first on any finite oriented type to that point under **fair** bits. At each of its finitely many letters the future entering colors are fair by the triangular permutation. The normalized descendant length therefore converges to a positive number, simultaneously for every position. This probability-one conclusion transfers to \(Q\). Taking ratios to the full length as in [equation (2)](ray_offsets.md) gives the claim. Thus \(q^{-i}E_Q N_i=E_P M_i^2\), which is nondecreasing. On the other branch the left side tends to infinity by the preceding subsequence argument. The right side dominates it because \(N_i\le L_i\). This proves (1).

## What a finite history can already tell us

There are useful bounds without any regularity assumption. Let \(\mu^{(i)}\) and \(\mu_k^{(i)}\) be the conditional probabilities of the first \(i\) trits given all bits and just the first \(k\) bits respectively, \(k\ge i\). Define \(I_m=E_P M_m\log M_m\), with \(I_0=0\), and \(a_m=I_{m+1}-I_m\). By the [finite offset formula](ray_offsets.md) the conditional entropy with \(k\) bits observed is \(E\log L_k-E\log L_{k-i}\). With all bits observed it is \(i\chi\), by (3). Taking their difference gives the exact mean relative entropy
\[
 E D(\mu^{(i)}\Vert\mu_k^{(i)})
       =\sum_{m=k-i}^{k-1}(a_m-J)
       \le i(a_{k-i}-J).                                         \tag{4}
\]
Indeed \(a_m\downarrow J\). The increment is the physical average of a convex function of the digit sign mean, the even part of \(g\log g\) with \(g=1+U_m/3\), so nested averaging gives monotonicity. With \(A_m\) the physical second moment of \(U_m\),
\[
    a_m\le(49/864)A_m,\qquad a_{120}<8.46\cdot10^{-10}
\]
by [the power series bound](regularity.md) and the [height-28 estimate](phase_tail.md) at step 120. Thus, even for \(i=10^6\), observing the first \(i+120\) bits in place of the infinite future costs **less than 0.0206 in mean total variation**, by Pinsker and Cauchy–Schwarz. The mean mass under the finite prediction of positions eliminated by the entire future is less than \(0.000846\), by the relative entropy bound on the surviving set and \(-\log(1-x)\ge x\). These are averages over the history. They do not control the smallest positive conditional mass.

**Theorem 2.** Given that the seed is 2, the probability that the infinite history determines the first child position exactly is **less than \(9\cdot10^{-6}\)**. No limit assumption is needed. In the regular case this probability is zero.

Use \(k=121,\ i=1\). When the seed is 2, let \(T\) be the lesser of the two finite conditional probabilities. If one position is eventually assigned zero probability, the relative entropy of that history is at least \(-\log(1-T)\ge T\). Thus for \(\theta>0\) the *joint* probability of seed 2 and elimination is at most
\[
 \frac{8.46\cdot10^{-10}}{\theta}
              + E_Q {\bf1}_{\{\text{seed}=2\}}(1-T/\theta)_+.       \tag{5}
\]
Here is a short bound on the correction for unequal tile lengths.

The [affine bounds](phase_tail.md) give \(L_{121}(2)/q^{121}\le b=2.07\). For \(31\le h\le120\) the seed-2 length on any branch divided by \(q^h\) is at least 0.98 times that on its first 31 levels. For the upper bound iterate the upper affine map from the seed-2 maximum at 31. For the relative lower bound divide the lower affine map by the length on the initial segment, using the minimum at 31 for its additive term. Write \(Y=0.98 L_{31}(2)/q^{31}\) on fair colors, and \(d=\log2/\log q\). The [seed moment table](data/seed_moments.csv) and Hölder give \(E Y^{-d}<0.94\).

For the two child lengths \(X_1,X_2\) at height 120 one has \(T=\min(X_1,X_2)/L_{121}\). Under fair histories with seed 2, each \(X_i\) has the fair-seed length law, by the permutation of the later phases. Change measure in the correction in (5) and bound the positive part of the maximum by a sum. The factor two cancels the fair seed probability. Thus the correction is at most
\[
     b E_P(1-L_{120}/(q^{121} b\theta))_+
     \le b\left(2^{-90}+
          E\sum_{j\ge1}2^{-j}(1-Yq^{-j}/(b\theta))_+\right).
\]
Indeed the first 2 after \(j-1\) singleton delays has probability \(2^{-j}\), and at \(j\le90\) there are at least 31 steps left from that 2. The sum can be bounded by extending it to all integer \(j\). Let \(z=Yq^{-j}/(b\theta)\) at the first index with this quantity at most one. The geometric sums now give
\[
             (b\theta/Y)^d z^d(2-qz)\le 0.55(b\theta/Y)^d ,
\]
using the maximum at \(2d/(q(d+1))\). Taking \(\theta=1/4500\), (5) is less than \(6\cdot10^{-6}\). Divide by the seed-2 probability \(2/3\).

[verify_posterior.py](verify_posterior.py) checks these constants with rational intervals. The comparison in (4) concerns likelihoods on a single forward family. It does not infer an infinite-support conclusion from the finite measurements.
