# When many integrations must give the same physical return distance

16 December 2026 · Proposed proof for review

A return in the list of tiles has two distances. One is how many driver letters we advance. The other is how many **physical sites** those letters produce after integration. This note compares the two in a single experiment in which the entire driver stays fixed while the entering colors vary.

**Prediction under nonergodicity.** Fix almost any top row \(y\) for the canonical horizontal law \(\rho\). If \(\rho\) is not ergodic, at every sufficiently large height \(h\) there must be an entering list and a return within the first \(2^{0.40001h}\) positive driver lags such that

* at least \(2^{0.59999h}\) entering lists give a return at that **same driver lag**,
* at least \(2^{0.01497h}\) entering lists give a return at that **same physical distance**.

Both statements refer to the same return, with the same top row \(y\). The other lists in the two statements may differ. In the second test the other lists can use different driver lags within the same budget. In fact the first return itself must have both properties for almost every list under a specified probability, eventually at all heights. There must also be exponentially many such returns for the sampled list. This is a refinement of the [lag estimate](return_bands.md).

An immediate sufficient condition for ergodicity is the following bound on finite permutations. For a word \(v\) let \(g_v\) be the permutation obtained by reading it through \(h\) run decoders. If along an unbounded sequence of \(h\), for all \(d\le2^{0.40001h}\) and all length-\(d\) words \(v\) with \(v v_0\) smooth,
\[
                   |\operatorname{Fix}_h(g_v)|\le h^{O(1)}d^{1.4999},
                                                                   \tag{1}
\]
then \(\rho\) is ergodic. The polynomial and its constant must be uniform. This is because \(0.40001\cdot1.4999<0.59999\). It is enough to rule out the predictions for a positive mass of top rows, allowing a different unbounded sequence of heights at each such row. No asymptotic fixed-point bound like (1) is proved by the numerical examples.

## 1. The two counts

For a word \(w\) and a list \(\theta\in\{1,2\}^h\) in order from the driver down, let \(L_h(w,\theta)\) be the final length and \(\theta\cdot g_w\) the outgoing colors. Each integration writes the successive runs of lengths given by its input, beginning with its prescribed color. A return at driver lag \(d>0\) means
\[
     y_d=y_0,\qquad \theta\cdot g_{y[0:d]}=\theta.
\]
Its distance in sites, at any common tile offset, is
\[
                      s_h(d,\theta)=L_h(y[0:d],\theta).
\]
This is strictly increasing in \(d\) with \(\theta\) fixed. We count at a budget \(B\).

* \(F_h(d)\) counts lists giving a return at \(d\).
* \(G_h(s)\) counts lists giving at least one return of distance \(s\) with \(1\le d\le B\).

The second count is also a count of pairs \((d,\theta)\) because the physical distances in one list are strictly increasing. Thus
\[
               \sum_{d=1}^B F_h(d)=\sum_{s\ge1}G_h(s).
\]
Throughout, both functions use a fixed \(y\). They require only its first \(B+1\) digits. They are unchanged by flipping the final entering color in each trial, since this complements the output, keeps its length and preserves equality of entering and leaving colors.

## 2. One top row and one infinite path of colors

Use base-two logarithms in exponents in this note. Write \(p\) for the split probability and \(J\) for the excess log growth in **natural** units as in [the dimension calculation](../background/985.md). Put \(q=3/2,\ j=J/\log 2\), and \(v=\log_2 r_+\) where \(r_+\) is the upper exponential rate for the maximum length from seed 2. Use \(B_h=\lfloor2^{a h}\rfloor\) for any fixed \(a>1-p\).

First choose \(y\) with law \((y_0/q)\rho\), equivalent to \(\rho\). Given \(y\), choose an infinite path \(\theta\) with the following cylinder probabilities, depending only on \(b=y_0\).
\[
           Q_b[\theta_0\ldots\theta_{h-1}]
                    =\frac{L_{h+1}(b,\theta)}{b\,3^h}.             \tag{2}
\]
The right side is independent of the unrecorded final color. It adds consistently over the last recorded bit because complementary words have sums adding to three times their common length. At depth zero the probability is one. This is the [size-weighted path law](fair_speed.md) conditioned on its first seed.

At each height, for any event depending on \(y\) and the first \(h-1\) colors, this experiment has exactly the law at a uniform physical mark of the canonical row with the containing \(h\)-tile observed. Indeed at an \(h\)-cut the driver law is \(\rho\) and the \(h\) colors are independent fair bits. Weighting by \(L_h/q^h\) chooses a physical site. Summing out the last color gives (2) at depth \(h-1\) times \(b/q\). This proves the claim and applies in particular to the **entire set of returning lags**, with their physical distances, at that height. The cross-height coupling is different. The current experiment keeps the driver fixed as the list extends.

Assume from now on that \(\rho\) is nonergodic. Almost surely in this experiment, for every sufficiently large \(h\),

1. the first return is at most \(B_h\),
2. for any fixed \(0<\gamma<a-(1-p)\) there are at least \(2^{\gamma h}\) returning lags between 1 and \(B_h\).

To justify the second assertion in this coupling, choose \(\tilde a<a,\ \tilde\gamma>\gamma\) with \(\tilde a-\tilde\gamma>1-p\). Apply the [summable band theorem](return_bands.md) at integer grid heights \(\lceil(1+\epsilon)^i\rceil\) with exponents \(\tilde a\log2,\tilde\gamma\log2\). There are only boundedly many grid heights per doubling band, so the single-height failure probabilities sum also under (2). Use Borel–Cantelli. For any large intervening \(h\) take the next grid height \(H\). For sufficiently small \(\epsilon>0\), the lag bound there is at most \(B_h\). A lag returning at \(H\) returns at \(h\) by truncation, since the driver is the same. Removing the initial occurrence and allowing rounding leaves the stated number by the strict slack in \(\tilde\gamma\). The first assertion follows as well.

## 3. Two large multiplicities at once

**Theorem.** For any \(0<\gamma<a-(1-p)\), \(c_1<p-j\) and \(c_2<p-j-v\), the following holds almost surely under the experiment of §2, at every sufficiently large height. At least \(2^{\gamma h}\) returning lags \(1\le d\le B_h\) have
\[
                    F_h(d)\ge2^{c_1 h},\qquad
                    G_h(s_h(d,\theta))\ge2^{c_2 h}.                \tag{3}
\]
The first returning lag has both properties too. Negative exponents simply impose no restriction.

For a proof, first take a slightly smaller exponent \(a_0\in(1-p,a)\). For a fixed \(y\), over all \(h\)-bit lists at that driver, the number of pairs \((d,\theta)\) returning at \(d\le 2^{a_0 h}\) with the first bound in (3) failing is at most \(2^{(a_0+c_1)h}\). For the second, every such physical distance is at most \(2^{(a_0+v+o(1))h}\), by summing individual tile widths and using the maximum from seed 2, which also bounds seed 1. The corresponding number of pairs is at most \(2^{(a_0+v+c_2+o(1))h}\). Here we can use \(G\) computed with the full budget \(B_h\).

By the [size-weighted path theorem](fair_speed.md), almost surely
\[
              Q_b[\theta_0\ldots\theta_{h-1}]=2^{-(1-j+o(1))h}.    \tag{4}
\]
Indeed the growth speed in (2) is \(\log q+J\). On cylinders of probability at most \(2^{-(1-j-\epsilon)h}\) multiply the two pair counts by this cap. This bounds the expected number of failing lags from each cause on those cylinders, uniformly over \(y\). The cap holds eventually almost surely. For \(a_0\) sufficiently close to \(1-p\) and \(\epsilon\) sufficiently small, both expectations are summable because \(c_1<p-j\) and \(c_2<p-j-v\). Almost surely there are eventually no failures through the smaller budget. The first return lies in that budget by §2.

For the assertion about many returns use \(a_0=a\) in the same pair count. The two exponents for the capped expectations are at most
\[
       a+\max(c_1,c_2+v)-1+j+\epsilon+o(1)<a-(1-p).
\]
Choose \(\gamma'\) strictly between the larger of \(\gamma\) and this limiting upper bound, and \(a-(1-p)\). Markov's inequality and Borel–Cantelli give fewer than \(2^{\gamma'h}\) failures eventually, allowing (4). Apply §2 with a still larger exponent below \(a-(1-p)\) to get (3). This proves the theorem.

The conclusion holds for \(\rho\)-almost every fixed \(y\) and \(Q_{y_0}\)-almost every path, by disintegration and equivalence of the top marginal to \(\rho\). At such a \(y\), the set of paths satisfying the conclusion has Hausdorff dimension at least \(1-j\) in the binary metric, by (4) and the mass distribution principle. In particular the witnesses can be chosen with consistent nested initial lists as \(h\) increases. No absolute continuity with respect to independent fair choices of all the colors is assumed.

## 4. Constants

The height-28 [smooth interval bound](smooth_bound.md) gives \(|m(e)/q-1|\le\epsilon=1/24576\) for the mean of every stationary probability \(e\). By the [sibling estimate](../background/15.md), \(p\ge(3-\epsilon)/(5-\epsilon)>0.5999967\) on the nonergodic branch. Also \(j\le\epsilon^2/\log 2\), since for \(g=m(e)/q\) the component average under \(\sigma\) satisfies \(E_\sigma g=1\), \(J=E_\sigma g\log g\le E_\sigma(g-1)^2\). Finally \(r_+\le1.5+1/16384<1.500063\) by the smooth bound applied successively to expanding seed-2 words. Thus \(v<0.585024\). The constants at the start follow with \(a=0.40001,\ \gamma=0.000006\). The small margins are intentional.

The [finite distance census](distance_fibres.md) tests these two different counts. Even a proof of canonical ergodicity would require a transfer to the distinguished word for its ordinary frequency, for example the global tightness condition of the [half-depth theorem](../entropy/Half_Depth.md).
