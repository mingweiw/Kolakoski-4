# A variational formula on the three position choices

16 December 2026 · Proposed proof for review

A trit tells us to follow the only child of a 1, the first child of a 2, or the second child of a 2. The infinite trit list \(T\) determines an integration history \(\pi(T)\) consisting of a seed and all subsequent entering colors. A finite version of this map sends \(n\) trits to the first \(n\) bits of history, written \(\pi_n\). The fiber over \(z\) has size \(L_n(z)\), the length after \(n\) integrations. All logarithms here are natural.

We give a variational formula involving **only stationary processes on three symbols**. It separates entropy carried by the colors from entropy left in the choice of positions. As one application it gives exact dimensions at the *fastest possible* integration speed. This includes the dimension of the position sets over a family of maximizing histories.

## 1. The formula

For a stationary trit law \(\mu\), use a two-sided stationary extension and let
\[
 \begin{aligned}
 h(\mu)&=H_\mu(T_0\mid T_{<0}),\\
 c(\mu)&=H_\mu(T_0\mid T_{<0},\pi(T_{\ge0})).
 \end{aligned}
\]
Here \(H_\mu\) denotes Shannon entropy or conditional entropy. In particular \(0\le c\le h\le\log3\). Write
\[
 P_n(t)=\frac1n\log\sum_{z\in\{1,2\}^n} L_n(z)^t,\qquad
 P(t)=\lim_n P_n(t)=\log 2+\Psi(t),\qquad t\ge0 .
\]
The limit follows from the [composition inequalities](length_pressure.md). For nonnegative powers it has the same exponent as with seed 2 alone, since the expansion from 1 is a prefix of the expansion from 2 at the same colors. As usual \(\Psi(1)=\log(3/2)\).

**Theorem 1.** For every \(t\ge0\),
\[
 \boxed{\displaystyle P(t)=\sup_{\mu\ {\rm stationary,\ ergodic}}
                           \{h(\mu)+(t-1)c(\mu)\}.}                  \tag{1}
\]
The same supremum results if arbitrary stationary processes are allowed. For \(t\ge1\) it is attained by an ergodic law. For \(0\le t<1\) we give an explicit sequence of processes approaching it. The proof uses different directions of the entropy comparison on the two sides of 1.

**Theorem 2.** Suppose \(t>1\) and \(x\) is either one-sided derivative of \(P\) at \(t\). The following conclusions apply also to \(x=\chi=P'_+(1)\), the speed from [uniform trits](ray_offsets.md), and to
\[
                 x=R=\lim_n n^{-1}\log\max_z L_n(z) .
\]
Define
\[
               H(x)=\inf_{p\ge0}\{P(p)-px\}.
\]
There is a stationary ergodic trit law with
\[
  c=x,\qquad h=H(x)+x,\qquad
         \lim_n\frac{\log L_n(\pi(T))}{n}=x\quad\text{almost surely}.
\]
At these speeds we obtain the following dimensions.

| Set or measure | Dimension |
|---|---:|
| Histories with limiting speed \(x\), in the bit metric | \(H(x)/\log2\) |
| Trit lists mapping to histories of that speed, in the ternary metric | \((H(x)+x)/\log3\) |
| All trit lists over one history, for almost every history under the constructed image law | \(x/\log3\) |

The first two rows give both Hausdorff and packing dimensions. In the third the box dimensions agree too. The set of histories in the first row can be restricted to those satisfying the third row without lowering the Hausdorff dimension. A zero value in the first row does not imply that there are only countably many such histories.

At \(R\) the formula uses the residual value
\[
                     H(R)=\lim_{p\to\infty}\{P(p)-pR\}.
\]
This is a nonnegative limit. There is no differentiability assumption at the endpoint, and no claim that \(R>\chi\). The [other variational formula](variational.md) uses empirical word laws as states. Here the only underlying system in (1) is the full ternary shift.

## 2. Entropy of the bits and of the positions

Use \(T_{i:j}\) for the trits at indices \(i,\ldots,j-1\), and \(S\) for the left shift. Knowing \(T_{0:i}\) and \(\pi_n(T)\) is equivalent to knowing \(T_{0:i}\) and \(\pi_{n-i}(S^i T)\) for \(0\le i\le n\). Indeed the first \(i\) trits give the first \(i\) history bits and the selected site in that output. The seed at the selected site is the next color, possibly complemented according to the site's parity. Further colors there are obtained by reading the preceding letters through the decoders, a bijection on lists of any finite length. Thus either set of bits recovers the other. The assertion holds also for infinite histories. See [the explicit trit recursion](ray_offsets.md#the-finite-map).

The chain rule gives
\[
 H_\mu(T_{0:n}\mid\pi_n)=
   \sum_{i=0}^{n-1} H_\mu(T_0\mid T_{-i:0},\,\pi_{n-i}(T_{\ge0})).
                                                                    \tag{2}
\]
For fixed \(m\), away from the first and last \(m\) terms, each summand lies between \(c\) and
\[
                    c_m=H_\mu(T_0\mid T_{-m:0},\pi_m(T_{\ge0})).
\]
By martingale convergence \(c_m\downarrow c\). Thus the left side of (2) divided by \(n\) tends to \(c\), and the entropy of \(\pi_n\) divided by \(n\) tends to \(h-c\). The same limit \(c\) holds if the entire history is used in (2).

Both \(h,c\) are upper semicontinuous on stationary laws, by taking infima of continuous finite-alphabet entropies. They average over ergodic components. Indeed the full past identifies the component almost surely by the ergodic theorem on all past cylinder averages, so conditioning on the component adds no information to either conditioning field. Conditional expectations with these fields can then be computed within each component. One may verify this by integration against the countable generating cylinders of the past and the given bits, and against component events.

### Pointwise versions

For an ergodic law we claim that, almost surely, the negative log probability of the observed \(T_{0:n}\), divided by \(n\), tends to \(c\) under either conditional law, given \(\pi_n\) or given \(\pi\). Here and below a conditional probability of the observed word means the value taken at that word.

First use the full history. By the chain rule, the information is the sum over \(i<n\) of \(f_i\circ S^i\), where
\[
         f_i=-\log \mu(T_0\mid T_{-i:0},\pi(T_{\ge0})).
\]
The functions converge almost surely to \(f\) with \(E f=c\), and their supremum is integrable. For the latter assertion fix a possible trit and take the first \(i\) for which its predicted probability is below \(e^{-y}\). The event that this time is finite and that the trit occurs has probability at most \(e^{-y}\) by conditioning at the first crossing. Sum over three trits. To justify averaging, bound the errors after index \(m\) by the translates of \(\sup_{i\ge m}|f_i-f|\). Apply the ergodic theorem, then dominated convergence as \(m\to\infty\).

Next compare with conditioning on just \(\pi_n\). For two probability vectors \(p,b\) with the observation drawn from \(p\), the ratio of the observed \(b\) to the observed \(p\) has expectation at most one. With \(p\) the posterior given \(\pi\) and \(b\) the one given \(\pi_n\), Markov and Borel–Cantelli give the lower bound \(c\) for the finite-history information rate.

For the upper bound make a predictor given \(\pi_n\). In the middle of the word use the true one-step probabilities from \(c_m\), shifted to each site. They are available from \(\pi_n\) and earlier trits by the bit equivalence. Use uniform trits on the two end pieces, and on impossible contexts. These sequential probabilities give a normalized probability vector for each fixed \(\pi_n\). On actual observations their information rate tends to \(c_m\) by the ergodic theorem. The same ratio inequality, with \(p\) now the conditional law given \(\pi_n\) and \(b\) the predictor, gives the upper bound \(c_m\). Send \(m\to\infty\). This argument avoids a convergence assertion for an array of nonnested conditioning fields.

By Shannon–McMillan–Breiman the unconditioned trit information rate is \(h\), so the observed bit information rate is \(h-c\). In particular the trit measure, its image and almost all its conditional measures given \(\pi\) are exact dimensional in their respective metrics. Their dimensions are \(h/\log3,(h-c)/\log2,c/\log3\). We will also need
\[
            \liminf_n n^{-1}\log L_n(\pi(T))\ge c
                             \qquad\mu\text{-almost surely}.        \tag{3}
\]
Use the uniform law on the \(L_n\) possible prefixes as predictor \(b\) given \(\pi_n\) and compare again by the ratio inequality.

## 3. Proof of (1)

For every stationary law and every \(t\ge0\), finite entropy gives
\[
 \begin{aligned}
    H(T_{0:n})+(t-1)H(T_{0:n}\mid\pi_n)
       &=H(\pi_n)+t H(T_{0:n}\mid\pi_n)\\
       &\le H(\pi_n)+t E\log L_n
        \le nP_n(t).
 \end{aligned}                                                     \tag{4}
\]
The last inequality compares the history distribution with probabilities proportional to \(L_n^t\). Equation (2) proves the upper bound.

For the reverse direction fix \(k\). Give a block of \(k\) trits probability
\[
            b_{k,t}(\xi)=e^{-kP_k(t)}L_k(\pi_k(\xi))^{t-1}.        \tag{5}
\]
Each history has \(L_k\) such blocks, equiprobable conditionally on that history. Put \(v_k=E_{b_{k,t}}\log L_k/k=P'_k(t)\). The trit entropy divided by \(k\) and the conditional trit entropy divided by \(k\) in one block are respectively
\[
                      P_k(t)+(1-t)v_k,\qquad v_k .
\]

Concatenate independent such blocks in both directions and randomize the offset uniformly among the \(k\) possible values. The result \(\mu_k\) is stationary and ergodic. Indeed the shift permutes the offsets cyclically and its \(k\)-th power is ergodic within each offset. The entropy rate \(h_k=P_k(t)+(1-t)v_k\) is unchanged by randomizing the offset, at a cost of at most \(\log k\) on any window and at most two partial blocks.

We have \(c(\mu_k)\le v_k\). In (2) first include the offset in the description at cost at most \(\log k\). For each whole block the earlier trits and the known history recover the local history of the block by the equivalence in §2. Dropping other conditioning information gives the upper bound \(kv_k\) per block. The end pieces have bounded length for fixed \(k\). Now take \(n\to\infty\). If \(0\le t<1\) this proves (1), with the quantitative estimate
\[
        0\le v_k-c(\mu_k)\le \frac{P(t)-P_k(t)}{1-t}.               \tag{6}
\]
At \(t=1\) uniform independent trits work.

Suppose \(t>1\). Take a subsequence with \(v_k\to v\) and \(\mu_k\to\mu\) weakly. By upper semicontinuity, \(h(\mu)\ge P(t)+(1-t)v\). We claim \(c(\mu)\ge v\). Indeed \(c_m(\mu_k)\) is at least its version conditioned also on the offset. At all but at most \(2m\) offset positions the observations entering this latter entropy fit within one block. At each such position the entropy is at least the corresponding summand of the one-block chain rule for \(H_{b_{k,t}}(T_{0:k}\mid\pi_k)\), by dropping the earlier trits and the later bits outside the local window, as in (2). Consequently
\[
                  c_m(\mu_k)\ge v_k-2m\log(3)/k.
\]
Pass first to the weak limit, then send \(m\to\infty\). Now (4) forces equality for both \(h(\mu)\) and \(c(\mu)\). Since both average over components, almost every ergodic component maximizes (1).

## 4. Exposed slopes and maximum speed

For a maximizing law at \(t>1\), (1) gives \(c\in\partial P(t)\). At a differentiability point this specifies \(c\). To realize the right derivative, take differentiability points decreasing to \(t\) and maximizing laws there. Their \(c\)'s tend to \(P'_+(t)\) by convexity. Any weak limit has \(h,c\) at least the respective limits, so (4) gives equality and maximization at \(t\). Since the desired \(c\) is the upper endpoint of the admissible interval and the component average equals it, almost every ergodic component gives that endpoint. The same argument from below gives \(P'_-(t)\).

For these ergodic laws (3) gives the lower bound \(x=c\) on the limiting speed. The number of trit prefixes with \(\log L_n\ge n(x+\epsilon)\) is at most
\[
                \exp\{n[P_n(t)-(t-1)(x+\epsilon)]\}.
\]
The exponent per site tends to \(h-(t-1)\epsilon\). Restrict to prefixes with probability at most \(e^{-n(h-(t-1)\epsilon/2)}\), which almost surely contain the sample eventually. The probabilities of the restricted exceptions are summable. This proves the upper bound. For \(\chi\) use independent uniform trits and [their posterior entropy](ray_offsets.md).

At the largest speed, \(c\le R\) for every stationary process by (2) and the maximum length. The function \(P(p)-pR\) is nonincreasing and nonnegative by the bound on lengths and the contribution from a maximum. In particular the one-sided derivatives at infinity tend to \(R\). Take maximizing laws at differentiability points tending to infinity. Their \(c\)'s tend to \(R\), and
\[
                    h=P(p)-(p-1)c\ge P(p)-(p-1)R.
\]
A weak limit has \(c=R\) and \(h\ge H(R)+R\), necessarily equality by (1). Almost every ergodic component still has both values. The limiting speed is \(R\) by (3) and the deterministic maximum.

Finally, the pointwise entropy formulas give the dimension lower bounds, including the conditional one on almost every individual position tree. The latter also has at most \(L_n\) cylinders at depth \(n\), giving its upper bound. For the first two rows of the table, count histories with speed within \(\epsilon\) of \(x\) at level \(n\). For each \(p\ge0\) there are at most \(\exp(n[P_n(p)-p(x-\epsilon)])\) such histories, and at most \(e^{n(x+\epsilon)}\) times this many trit prefixes. Cover the set of limiting speed \(x\) according to the first depth from which the tolerance holds forever. These countably many upper box bounds give the packing upper bounds on sending \(\epsilon\) to zero and taking the infimum. This proves Theorem 2.

[The interval result](trit_spectrum.md) treats limiting speeds between \(P'_+(0)\) and \(P'_-(1)\), and oscillation between speeds, using independent blocks with changing parameters. [The finite checks](verify_trit_pressure.py) test the counting, conditional and block identities without making any assumption about differentiability.
