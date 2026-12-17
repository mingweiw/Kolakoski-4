# Recovering the walk from its endpoint law

17 December 2026 · Proposed proof for review

Let \(S(i)\) be the start of the run made from the digit at site \(i\) in a smooth row and \(P(i)=S(i)-1\). Here a smooth row is a bilateral string of ones and twos whose successive rows of run lengths use only these digits. At each integration a boundary walk moves to \(S(i)\) or \(P(i)\) with equal probabilities, independently of its other moves. The integration colors and the initial row may be fixed, or sampled before the moves. Let \(\mathcal C\) consist of all weak limits of laws of **forward rays at the endpoint** as the duration tends to infinity. We allow a different initial experiment at each duration and may take subsequences.

A ray records no times, starting colors, choices of sides or initial row. Nevertheless the endpoint **law** determines how to sample the entire past of the walk. The randomness left after observing a particular ray has an explicit rule. This gives two descriptions of the same compact convex set.

## 1. Two descriptions

Use \(g_i(c v)=(3-c)g_c^i v\) for the permutation of a color list when reading digit \(i\). A list at a site gives the colors at the successive ordinary cuts, always following \(S\). An **entrance law** here is a sequence of probabilities \(a_n\) on lists of length \(n\), starting with unit mass on the empty list, such that
\[
 a_n(v)=\frac12\sum_{c=1,2}\{a_{n+1}(c v)+a_{n+1}(c\,g_{3-c}v)\}.
                                                                    \tag{1}
\]
This describes the lists at times \(-n\), observed up to time zero. One step from \(c v\) leaves \(v\) or \(g_{3-c}^{-1}v\). The second alternative undoes the digit immediately before a run of color \(c\). Ordinary prefix consistency of the \(a_n\) is a separate condition.

For the second description, take the [greedy trits](walk_law.md) nearest first. The depth-\(n\) address \(A_n\) gives the containing shifted tile \([P^n(p),P^n(p+1))\), specified by its top digit and its color list, and the offset of the mark. Call a ray admissible here when both arms of these nested tiles grow to infinity and \(0202\) occurs arbitrarily high in the trit string. Such a ray determines its entire bilateral row. Translating the mark by any fixed integer preserves admissibility since the two sites are eventually in the same tile and have the same higher trits.

Let \(T\) advance the mark one step to the right. For an integer \(j\) choose a common containing tile for the mark and its translate. Read higher trits through a complete \(0202\) above that tile, ending at depth \(h\). Use the [six-state law](walk_law.md) \(\nu\) to put
\[
 D_j(x)=\frac{\nu[A_h(T^j x)]}{\nu[A_h(x)]}.
\]
The bracket denotes a cylinder. The [reset calculation](walk_shift.md) makes this quotient independent of the choice.

**Theorem 1.** The following convex sets correspond by affine bijections.

1. The entrance laws (1).
2. The endpoint laws \(\mathcal C\).
3. The probabilities on admissible rays satisfying
\[
                   \eta(T^j B)=\int_B D_j\,d\eta                    \tag{2}
\]
for all integers \(j\) and Borel sets \(B\).

The last two sets are equal. On the first two, with coordinatewise and weak convergence respectively, the bijection is a homeomorphism. An entrance law is extreme exactly when the corresponding endpoint law is horizontally ergodic in the nonsingular sense. The uniform entrance corresponds to \(\nu\).

In particular the [operator criterion](walk_tail.md) asks whether the uniform entrance is **extreme**. Uniform convergence to \(\nu\) over all starting columns asks whether it is the **only** entrance. These are different tests. The proof leaves both open.

## 2. Constructing the endpoint

Sample a list \(f\) with law \(a_n\), and \(n\) independent fair sides, independent of \(f\). At each step record the leading color \(c\) and the chosen side \(b\), with \(b=0\) at \(S\). Update the list as above. These \(n\) pairs are equivalent to the list and sides, since the update in reverse is \(v\mapsto c\,g_{3-c}^b v\). By (1), deleting the earliest pair gives just the experiment of length \(n-1\). There is a unique probability on pairs at times \(t<0\) with these final blocks.

Each pair acts on a ray by
\[
                        x\longmapsto (3-c)^b I_c x ,
\]
where \(I_c\) expands the lengths into alternating runs starting at \(c\). The superscript means repetition. Under the same pair two rays agreeing in \(l\) places agree in at least \(l+1\) places afterwards, even at \(l=0\). Thus the last \(k\) pairs determine the first \(k\) letters at time zero. This proves continuity and gives an endpoint in \(\mathcal C\), using any fixed smooth starting row for each finite experiment. Conversely take a convergent subsequence of endpoint laws. Pass to a further subsequence on which all remaining lists \(k\) steps from the end converge in distribution, for each fixed \(k\). They satisfy (1) and give the specified limit by the same finite-prefix argument. This also works in the one-sided word \(W=22112122\ldots\) from any positive starting site, since \(P(1)=1\).

All such limits satisfy (2) and are carried by admissible rays, by the [fixed-column theorem](walk_fixed.md). In particular the probability of no reset in any \(l\) consecutive trits is bounded above by
\[
                         (1-5/16384)^{\lfloor l/14\rfloor} .         \tag{3}
\]
This step uses the finite enumeration in that theorem.

## 3. A common conditional law given the ray

Fix an admissible ray \(x\). Read through any reset ending at \(h\). Count all paths of length \(h\) from the greedy ancestor \(p_h\) to the mark, in the actual integrated column. Their number \(m_h(x)\) is positive. The [path identity](walk_fixed.md#1-counting-paths-with-the-same-six-matrices) gives
\[
     eM_{w_h}=m_h(x)e,\qquad
             \nu[A_h(x)]=m_h(x)/(2\cdot4^h),                       \tag{4}
\]
where \(w_h\) is the trit string and \(e\) selects the first state. All paths to the mark from that height must start at \(p_h\). Every intermediate mark lies between the left shifted boundary of the corresponding subtile from \(p_h\) and the greedy ancestor of the final mark. Hence the list of the paths with their colors is determined by \(A_h(x)\).

Give these paths equal weights. For \(k\le h\) take their last \(k\) pairs. A higher reset gives the same distribution, since every path from it must pass through \(p_h\), and every lead-in to \(p_h\) permits all the same continuations. Thus we have a measurable probability kernel \(U_x\) on entire pasts. To sample a last block it suffices to stop at the first reset ending at or after the required depth.

For the process constructed in §2 this is the conditional law given the terminal ray. Indeed for any fixed \(h\) the earlier pairs determine the starting ray. Jointly with that past and the ordinary \(h\)-list, all \(2^h\) side sequences have equal probabilities. This follows first for a finite earlier block by conditioning on the longer list and the earlier sides, then by passing to the past field. On observing a terminal ray with a reset ending at \(h\), every possible endpoint that gives this ray has the same \(A_h\), and the starting site is forced to be its greedy top site. From that site the entire list of compatible last paths is the one in (4). All give the same endpoint and hence the same continuation of the ray. This argument only requires the starting ray to the right of the starting site, since the extra letter for a left move is forced. Partition by the first suitable reset. This proves the assertion and recovers each \(a_k\) from the law of \(x\). In particular the map is injective. It is now a continuous bijection from a closed subset of a product of finite simplices to a Hausdorff space, proving the topological assertion.

## 4. Sufficiency of the horizontal rule

Suppose only that \(\eta\) is supported on admissible rays and satisfies (2). Sample \(x\) from \(\eta\) and its past from \(U_x\). We will show that the last \(k\) sides are uniform given the ordinary \(k\)-list, for every \(k\).

Fix \(n>k\). Condition on the depth-\(n\) tile key and the full higher trit tail. These data specify the hierarchy above the tile and allow only finitely many offsets. Let \(h\) be the first end of a reset entirely above \(n\). All offsets have this same \(h\). For almost every such condition, the probabilities of the offsets are proportional to \(m_h(x)\). Indeed substituting offset \(o'\) for \(o\) translates by \(o'-o\), leaves the conditioning data unchanged, and has by (2) and (4) exactly the ratio of the corresponding counts. One can apply (2) on any measurable set of the conditioning data restricted to a fixed pair of valid offsets, then disintegrate. The countably many choices suffice.

Decorate each offset with the sampled last \(h\) pairs. Each individual decorated path has the **same** conditional weight. Work first on the event that all replacements of the last \(k\) sides, keeping their starting site and column fixed, end inside this same \(n\)-tile. Here replacements also update the visited colors. The event is unchanged by the replacements, and the resulting paths are still on the list from \(p_h\). They retain the ordinary \(k\)-list and run through each side string exactly once per fixed lead-in. Thus the desired uniformity holds on this event as an equality of unnormalized probabilities. Its probability tends to one as \(n\to\infty\), since the spread after \(k\) steps is at most \(2^k-1\) and the two tile arms tend to infinity. This proves the uniformity without conditioning on a tile.

The marginal laws of the recovered lists now satisfy (1) by deletion. Their endpoint is \(x\) by the finite-prefix rule. This proves all of the equivalences.

Finally, any nontrivial invariant event splits a probability satisfying (2) into two such probabilities by conditioning. Conversely in a convex splitting into solutions of (2) each summand has an invariant density relative to the original law, since the two shift ratios cancel. Ergodicity forces both densities to be constant. This proves the extremality assertion.

## 5. Consequences for the prescribed word

For any sequence of finite columns with durations tending to infinity, **convergence of the endpoint rays in law is equivalent to convergence in law of the remaining lists \(k\) steps from the end, for every fixed \(k\)**. In one direction use the finite-prefix rule. In the other use compactness and injectivity on every subsequential limit. The limit is \(\nu\) exactly when those lists become uniform.

For a fixed \(k\), the possible output distributions after \(n\) steps on lists of length \(n+k\) form nested compact convex polytopes, permitting mixtures of starting lists. Their intersection is exactly the \(k\)-th projection of the entrance laws by diagonal extraction. Consequently singleton intersections at every \(k\) are equivalent to uniform convergence for every fixed finite test over all starting lists. Equivalently
\[
 \lim_{n\to\infty}\max_f\left|Q^n u(f)-\int u\,d\lambda\right|=0
\]
for each finite-list function \(u\), with the [phase operator](walk_tail.md) and fair law \(\lambda\). This uniform version would imply that every smooth word occurs with bounded gaps in every smooth row. The [language argument](walk_language.md) gives the exact reachability condition and a weaker sufficient test for occurrence somewhere in \(W\). The ordinary density of twos requires further work even if occurrence is established.
