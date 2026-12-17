# When two different endpoints have the same phases

17 December 2026 · Proposed proof with finite counts for review

At a site of a smooth row, list the colors at the successive ordinary run starts through \(m\) further integrations. Compare these lists at different endpoints of an \(n\)-step [boundary walk](cut_walk.md) in one column. Coincidence at a single site gives a large automatic contribution. We remove it to ask what information survives **between sites**.

**Path experiment.** Choose \(n+m\) entering colors independently and fairly at the ordinary cuts from one site \(i\). Run two walks from \(i\) with independent fair sides in that same column. Each goes from its current site \(j\) to \(S(j)\) or \(P(j)=S(j)-1\), the start of the indicated run or the preceding site. Count a success when they reach **different** sites with the same remaining \(m\) colors. Let \(D_{n,m}\) be its probability.

**Site experiment.** Use the same colors, and also choose the seed digit at \(i\) fairly. In the shifted tile \([P^n(i),P^n(i+1))\) count the ordered pairs of **distinct** sites with equal remaining colors. Let \(U_{n,m}\) be the expected count divided by \(q^{2n}\), where \(q=3/2\). The divisor is the square of the mean width. This statistic need not be a conditional probability. Neither test requires equal digits at the two sites.

**Theorem 1.** If the canonical horizontal law \(\rho\) is nonergodic, then
\[
       \liminf_n U_{n,n}^{1/n}>0.75785,\qquad
       \liminf_n D_{n,n}^{1/n}>0.7002 .                             \tag{1}
\]
If the [random walk law](walk_law.md) \(\nu\) is horizontally nonergodic, then
\[
                         \liminf_n D_{n,n}^{1/n}\ge 2^{-2/5}
                                  >0.75785 .                        \tag{2}
\]
Thus an infinite sequence of finite experiments could prove horizontal ergodicity of either law or both. For example a subsequential upper bound \(0.70\) on \(D_{n,n}^{1/n}\) would prove both. We have no proof of such an asymptotic bound. Canonical ergodicity together with [tightness of global match counts](stopping_test.md) would give all ordinary canonical frequencies in the classical word, including half-density.

## 1. What is removed

The reachable sites are exactly \([P^n(i),S^n(i)]\) with both ends included. Their weights and all digits except possibly the last one are [independent of the starting row](walk_information.md) given the colors. They contain the shifted tile, since at every depth a point in the tile has a greedy path from \(i\). Consecutive remaining lists advance by \(g_a\) for the intervening digit \(a\), where
\[
                        g_a(c v)=(3-c)\,g_c^a v .
\]
Consequently all equalities of lists can be tested without the unknown last digit. This also explains why \(D_{n,m}\) does not require a choice of seed.

With \(R_{n,m}\) from the [information test](walk_tail.md),
\[
                 R_{n,m}= D_{n,m}+B_n(2),\qquad B_n(2)=a_n/8^n ,
\]
where the [coincidence numerator](walk_pressure.md) starts at \(1,4,20\) and satisfies
\[
                    a_{n+3}=9a_{n+2}-21a_{n+1}+12a_n .
\]
The exponential factor of \(B_n(2)\) is less than \(0.709\). Hence (3) of the information test gives (2) on subtracting \(B_n(2)\). For the smaller threshold on \(D\) in (1), keeping this automatic contribution would make the proposed test impossible.

## 2. A mark chosen by the canonical law

Use \(N=n+m\) with \(n/m\to t>0\). Under \(\rho\) the shifted address \(A_N\), consisting of a digit and \(N\) greedy trits, is uniform among \(2\cdot3^N\) possibilities. It gives the seed digit, \(N\) ordinary entering colors and one offset in the resulting shifted tile \(J_N\). Across all these columns each offset occurs once, by the [forward address bijection](stopping_test.md). In particular a column here has weight proportional to its width. The tile \(J_N\) is divided into shifted \(m\)-tiles indexed by the sites \(z\) in the intermediate shifted \(n\)-tile. Let \(L_m(z)\) be the width of the one containing the mark, and let \(G(z)\) count the sites of the intermediate tile with the same digit and \(m\) remaining colors as \(z\). These sites form a group.

Each member of this group has the same width \(L_m(z)\) and contributes exactly one occurrence of \(A_m\) at its specified offset. The other groups contribute none. Thus \(G(z)\) counts copies of \(A_m\) in \(J_N\), including the marked one.

Suppose now that \(\rho\) is nonergodic. Use its [component parameters](speed.md), with \(p\) the split probability under the stationary tilted distribution, \(J\) the tilt entropy, \(\chi=\log q+J\) and \(r=p\log2-J\) the backward component entropy. Write \(\alpha=(1-p)\log 2\). The [sibling bound and height estimate](stopping_test.md#3-the-numerical-margin-in-the-half-depth-argument) give \(p>0.59999\).

For a uniform address, with probability tending to one,
\[
 \begin{aligned}
      \log |J_N|&=\chi N+o(m),& \log L_m(z)&=\chi m+o(m),\\
      \log G(z)&\ge \log |J_N|-m\log3+rm-o(m)
                       =\chi n-\alpha m-o(m).                      \tag{3}
 \end{aligned}
\]
Here and below an \(o(m)\) tolerance in a probability statement may be chosen deterministically by taking fixed positive tolerances first and then decreasing them sufficiently slowly.

To verify the first line, ordinary tiles at a canonical mark have log width per height converging to \(\chi\) by the [length theorem](speed.md). The ordinary and shifted partitions at any one height meet with bounded overlap in both directions. Indeed \(S^h(j-3)\le P^h(j)\le S^h(j)\) by separation of sites three apart, so each tile meets at most four of the other kind. At a stationary mark the probability of the width of one exceeding \(B\) times the other is at most \(4/B\) in each direction. Inside any larger tile sum the lengths of the shorter pieces meeting it and satisfying the inequality. The mark is uniform inside the tile conditional on the hierarchy rooted at its left edge. This follows by translating between offsets within that tile and using horizontal stationarity. This proves the required transfer with \(B=e^{\epsilon m}\).

For the second line use the [all-interval repetition bound](summable_bands.md) for the ordinary \(m\)-address. The interval \(J_N\) contains the mark and has length at most \(2^N\). For every \(\theta<r\) close enough to \(r\), with probability tending to one the ordinary count in it is at least \(|J_N|e^{\theta m}/(2\cdot3^m)\). To replace it by the shifted count, condition as above at the left edge of \(J_N\). On these same sites each ordinary address allows at most [five shifted addresses](stopping_test.md). The proportion with ordinary count larger than \(B\) times shifted count is at most \(5/B\), by summing over each ordinary cell. Take \(B=e^{\epsilon m}\) and send \(\epsilon\) down to zero. This proves (3).

## 3. Counting the partners

Assume \(t\chi>\alpha\). For \(D\) we need the path count of each intermediate site as well. The \(n\) older trits of \(A_N\) are the greedy trits of \(z\) within the intermediate tile. They are uniform, so its path count \(w(z)\) from \(i\) obeys
\[
                            \log w(z)\ge n\ell-o(m)
\]
with probability tending to one by the [canonical path bound](walk_typical.md). No independence between this estimate and (3) is required.

Keep only groups satisfying (3) in which at least half the members pass the path bound. Discarding the others loses \(o(1)\) of the slot mass, since the \(m\)-tile widths are equal within a group. Within those retained groups keep the passing members. Together these still carry \(1-o(1)\) of all slots. A retained site represents at most \(\exp(\chi m+o(m))\) slots. Across the \(2^{N+1}\) choices of seed and colors we have therefore retained at least
\[
                    2\cdot 3^N\exp(-\chi m-o(m))
\]
intermediate sites, counting the column as part of the specification. Each has at least \(\exp(\chi n-\alpha m-o(m))\) **other** passing partners, because (3) grows exponentially here. Equal group keys imply equal remaining phases.

Divide the resulting ordered count by \(2^{N+1} q^{2n}\) for the site experiment. For the path experiment multiply each pair's count by at least \(\exp(2n\ell-o(m))\) and divide by \(2^{N+1}4^n\). Including both seeds in this denominator allows for the same path pair to be counted twice. This yields the more general estimates
\[
 \begin{aligned}
       \liminf \frac1m\log U_{n,m}&\ge (t-1)J-\alpha,\\
       \liminf \frac1m\log D_{n,m}&\ge (t-1)J-\alpha-2td,\qquad
                                     d=\log(4/3)-\ell .
 \end{aligned}                                                       \tag{4}
\]
In particular \(t=1\) is allowed since \(\chi\ge\log(3/2)>0.40001\log 2\). The tilt term cancels. The two factors are bounded below respectively by \(2^{-0.40001}\) and
\[
                2^{-0.40001+2(0.35797)}\,\frac9{16}.
\]
The [integer checks](verify_walk_typical.py) put these above \(0.75785\) and \(0.7002\). This proves (1).

## 4. The diagonal experiment

The [enumeration](walk_matches.cpp) uses the profile of path counts on the reachable interval and the widths of the two shifted tiles for seeds 1 and 2. Choose the colors at the **left shifted cuts** at each of the first \(n\) levels. Changing from the ordinary cuts is a triangular bijection decided by the earlier levels. The same applies to prescribing the final \(m\) colors at the left endpoint instead of the right, by the permutation of colors along the intervening segment. Thus the enumeration weights are unchanged. Each seed tile is a prefix of the reachable interval. At the first integration seed 1 gives its first site, seed 2 the first two sites, and the prefix relation persists through integration.

Scan the interval from the left with a bucket for each remaining phase. At the new site add its path count times the accumulated count of paths in its bucket. For each seed whose tile still contains the site, add the number of earlier sites in that bucket. This counts each unordered pair once. Double for ordered pairs. The first computation paired lists differing in the last bit, since its flip commutes with every digit move. The current program omits the last two bits when available. Flipping the penultimate color complements the penultimate output without changing its length, so the last outgoing color is unaffected as well. Each orbit therefore gives the same equality pattern. See also the [reachability calculation](walk_language.md).

| Steps and colors | Same site | Different sites \(D\) | Site statistic \(U\) | \(D^{1/n}\) | \(U^{1/n}\) |
|---:|---:|---:|---:|---:|---:|
| 7 | 0.0513954 | 0.0030461 | 0.0025641 | 0.43705 | 0.42643 |
| 9 | 0.0257822 | 0.0014520 | 0.0016009 | 0.48380 | 0.48907 |
| 11 | 0.0129443 | 0.0004527 | 0.0005377 | 0.49658 | 0.50440 |
| 12 | 0.0091726 | 0.0002316 | 0.0002760 | 0.49780 | 0.50514 |
| 13 | 0.0064999 | 0.0001157 | 0.0001380 | 0.49794 | 0.50475 |
| 14 | 0.0046060 | 0.0000584 | 0.0000696 | 0.49844 | 0.50470 |

At 14 steps the [raw table](data/walk_matches.csv) counts \(4\,209\,563\,966\,704\) ordered path pairs with distinct sites and equal phases out of \(2^{56}\) equally likely experiments. No group of equal phases among reachable sites exceeds six. The [second calculation](verify_walk_matches.py) integrates literal rows from ordinary colors, independently evolves the probability distribution on the phase lists, and checks both types of pairs through seven steps. The small roots in the table have not been bounded away from the thresholds for unbounded depths.
