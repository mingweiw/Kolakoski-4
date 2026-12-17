# A limit along a fixed number of integrations

16 December 2026 · Proposed proof for review

For \(W=221121\ldots\), let \(S(n)=\sum_{i<n}W_i\) and let \(P_W(n)\) count its length-\(n\) factors. We show that either of two hypotheses,
\[
  \text{(i) }\liminf P_W(n)/n<\infty,\qquad
  \text{(ii) }W\text{ or }K=1W\text{ is morphic},
\]
would imply the following **without assuming existence of digit frequencies**.

* There are an integer \(t\ge1\) and a real algebraic integer \(r\in(1,2)\), with all conjugates of modulus at most \(r\), such that
\[
                       S^t(n)/n\longrightarrow r^t.                \tag{1}
\]
* The two long-chain rates \(R_-,R_+\) of [the prefix eigenmeasure theorem](eigenlaws.md) coincide at \(r\). In particular
\[
    \sup_{n\ge1}\left|\frac1h\log\frac{S^h(n)}n-\log r\right|
                        \longrightarrow0.                        \tag{2}
\]
* In case (ii), \(r\) is multiplicatively dependent with the dominant growth of a morphic presentation. If the ordinary digit mean exists under either hypothesis it is \(r\), hence irrational.

The distinction between one step and \(t\) steps in (1) is essential for the argument. Means can vary around a cycle while their product stays fixed.

## 1. Only finitely many ergodic probabilities are needed

Let \(X_W\) consist of bilateral rows all of whose finite words occur in \(W\). Its invariant probabilities are for the horizontal shift. Adding the initial 1 makes no change to this bilateral space, since any finite word in a bilateral row must extend arbitrarily far to the left. All these rows are smooth, with the same [bound excluding fifteenth powers](macro_repeats.md) as \(W\).

**Case (i).** Choose any finite number \(b\) of distinct ergodic probabilities. Separate them by a finite collection of cylinder probabilities with disjoint small neighborhoods of the resulting vectors. In a generic row for each law, every length-\(n\) window starting between 0 and \(n-1\) has internal frequencies in that neighborhood for all sufficiently large \(n\). Indeed the prefix errors through \(2n\) are uniformly \(o(n)\) by the ergodic theorem, and there are bounded endpoint errors. Each group contains at least \(n/15\) different words since occurrences of a single \(n\)-word have spacing greater than \(n/14\). The groups have no word in common. Hence \(b\le15\liminf P_W(n)/n\). This proves finiteness.

**Case (ii).** We include details to avoid any primitivity or recurrence assumption. Write the given output as \(\tau(\sigma^\infty(A))\) and take a power as in [the growth argument, §5](macro_repeats.md). Each accessible letter \(x\) is growing, meaning \(l_j(x)=|\tau\sigma^j(x)|\to\infty\), or bounded. Bounded letters have only bounded descendants. Their tuple of output words \(\tau\sigma^j(x)\) is eventually periodic in \(j\) by finiteness. Every growing letter has at least one growing child.

We first claim that in the partition of the output by the words \(\tau\sigma^j(x)\) for the successive letters of \(\sigma^\infty(A)\), the total length of any gap between successive growing blocks is bounded by one constant **independent of \(j\)**. Here a growing block is the image of a growing letter. The same power bound holds with a fixed larger constant for \(K\), since deleting its first digit loses at most one whole copy.

To prove the claim, work in a finite prefix \(\sigma^n(A)\) containing the gap. Trace the two growing letters to their last common ancestor. At their split the intervening word \(u\) contains only bounded letters, and has length bounded by the maximum substitution image length. Thereafter the left boundary follows the last growing child and the right boundary follows the first growing child. At each step the left side adds the bounded-letter suffix after that last child, and the right side the bounded-letter prefix before that first child. These suffixes and prefixes belong to finite lists and are eventually periodic along their respective descendant paths, uniformly over the finitely many split types.

More precisely, after \(d\) steps beyond the split, on the left in order from the center **outward** the added words are the images of the successive suffixes \(v_i\) under \(\tau\sigma^{j+d-1-i}\), \(0\le i<d\), with the order of the blocks reversed when read from left to right. On the right the same formula holds with prefixes in forward order. In the middle is \(\tau\sigma^{j+d}(u)\). All individual terms are bounded in length. Outside a bounded number of terms at either end, the lists of output blocks are periodic in \(i\), with a common bounded period, because both \(v_i\) and the tuple for bounded letters are eventually periodic. Reversing the order of the blocks preserves periodicity. If a complete period has nonempty concatenation, too many consecutive periods would give a forbidden power. Otherwise complete periods add no length. This proves the claim. The first block comes from the growing letter \(A\). There are infinitely many growing letters in the fixed word since \(\sigma(A)=A v\) with the iterates of \(v\) supplying exponential output growth, as in the cited growth argument.

For each growing letter choose, on one common subsequence \(j\to\infty\), a weak limit of the empirical row laws of \(\tau\sigma^j(x)\), using periodic boundary conditions. Each is a shift-invariant probability on \(X_W\), since these blocks occur and grow without bound. Every invariant probability is in their convex hull. In fact, first consider a generic row of an ergodic probability and copy an arbitrarily long segment into the output. At fixed \(j\) discard the two partial end blocks and assign all the weight of the remaining growing blocks in proportion to their lengths. For each fixed cylinder of width \(a\) the error, after the segment length tends to infinity, is
\[
      O\big((a+1+\text{gap bound})/\min_{x\ {\rm growing}}l_j(x)\big)
\]
from joins and bounded gaps. Let \(j\) tend to infinity on the common subsequence, taking cluster weights in the finite simplex. This gives the claim for each ergodic law and hence for all invariant laws. Since an ergodic probability is extreme it must be one of the finitely many limits.

## 2. Differentiation permutes the ergodic laws

Write \(A_*\) for the linear operator called \(A\) in [the eigenmeasure proof](eigenlaws.md). It counts a row of run lengths only at a run start, with no normalization. It preserves the cone of invariant measures on \(X_W\), since an internal block of runs of \(W\) has its lengths in \(W\). For a probability \(e\) put \(\lambda(e)=\int x_0\,de\). For ergodic \(e\) we have
\[
             A_*e=\frac{D(e)}{\lambda(D(e))},                    \tag{3}
\]
where \(D(e)\) is again ergodic. This is the induced transformation on run starts followed by the map to lengths. An invariant event for the induced map lifts to an invariant event by filling its runs, proving ergodicity. Counting all sites of the runs gives the factor in (3).

This map of the finite set of ergodic laws is onto. To see this, take a long generic segment for a target ergodic law \(e\), find a copy at \([p,q)\) in \(W\), and use the actual interval \([S(p),S(q))\) downstairs. A subsequential empirical limit \(\eta\) of the latter is stationary and satisfies \(A_*\eta=e/\lambda(e)\) by counting complete runs, with vanishing boundary errors. Decompose \(\eta\) into ergodic laws. By extremality of \(e\) and (3), each law occurring with positive weight maps to \(e\). Thus \(D\) is a permutation.

For each cycle \(E\) let
\[
                  r_E=\left(\prod_{e\in E}\lambda(e)\right)^{1/|E|}.
\]
If \(t\) is any common multiple of the cycle lengths, then \(A_*^t e=r_E^{-t}e\) for \(e\in E\). In particular every stationary probability solving \(A_*\mu=\mu/s\) has \(s=r_E\) for at least one cycle, by uniqueness of ergodic decomposition.

## 3. All cycles visible in prefix limits have the same speed

Set \(a_h=\liminf S^h(n)/n\), \(b_h=\limsup S^h(n)/n\), with \(n\to\infty\). The [prefix eigenmeasure theorem, §3](eigenlaws.md) realizes **every** value in \([R_-,R_+]\), where \(R_-=\lim_h a_h^{1/h}\) and \(R_+=\lim_h b_h^{1/h}\), by a stationary eigenmeasure in the closed convex hull of prefix limits. All these laws are supported on \(X_W\). Section 2 leaves only finitely many possibilities, so the interval is a singleton \(r\), proving (2).

Take any subsequential empirical limit \(\mu=\sum_e p_e e\) from prefixes of lengths \(n_i\to\infty\), and write \(r_e\) for its cycle's speed. For \(h=tj\) the start count gives
\[
             1/b_h\le\|A_*^h\mu\|=\sum_e p_e r_e^{-h}\le1/a_h.
\]
On taking \(h\)-th roots this says that the **smallest** contributing \(r_e\) equals \(r\). To control the largest one, take prefixes of lengths \(S^h(n_i)\) instead, fixing \(h\) as \(i\to\infty\). Pass to a subsequence with empirical limit \(\eta_h\) and length ratio \(c_h=\lim S^h(n_i)/n_i\). Reading the complete \(h\)-tiles gives \(A_*^h\eta_h=\mu/c_h\). The diagonal action in §2 and total mass one now give
\[
                        a_h\le c_h=\sum_e p_e r_e^h\le b_h.
\]
Taking roots proves the upper constraint as well. Hence **every** \(e\) with \(p_e>0\) has speed \(r\). This argument is needed because ergodic components of a prefix limit need not themselves be prefix limits.

For any convergent subsequence of \(S^t(n)/n\) we can also extract the two empirical limits just used. Its limiting value must be \(r^t\), proving (1). The absence of triples puts all means strictly between 1 and 2.

## 4. Arithmetic conclusion

In case (i) apply [the finite list of return lengths](displacement_rank.md) to (1). In case (ii) apply [the geometric repetition argument](macro_repeats.md), which gives \(r^{tj}=\alpha^i\) for positive integers \(i,j\) and a dominant component Perron root \(\alpha\). That root bounds the moduli of all its conjugates by the spectral radius property of its integer matrix. In either case integrality and the bound on conjugates pass to the positive root \(r\). If \(S(n)/n\) converges, iterating the limit gives \(r\) as its value.

These implications do not require that all ergodic laws of \(X_W\) occur with positive weight in prefix limits. [Integer-base automatic presentations](automatic.md) have additional uniformity.

## 5. Additional structure

The [complementary-pair criterion](complement_criterion.md) now gives a finite substitution following the actual runs under either hypothesis of this note. In case (i), [the gap argument](linear_complexity.md) upgrades (1) to a power saving uniform in the starting point of the interval. Under both hypotheses there is a finite window deciding the parity of each position. Thus every ergodic law above has a period-two factor, and none can have its complement on the same hull.

Under finiteness of the set of ergodic laws alone the [ergodic lift formula](law_cycles.md) gives both exponents for the factors of the word. For at most countably many laws [the atom estimate](law_atoms.md) gives a gap between the growth bounds in the proper and full cases.
