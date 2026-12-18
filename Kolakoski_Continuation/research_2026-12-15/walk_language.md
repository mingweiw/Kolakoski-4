# Which words must occur in every long interval?

17 December 2026 · Proposed proof and exhaustive finite results for review

An interval of **501,940 digits in any smooth row contains all 3,434 smooth words of length 58**. This includes the usual Kolakoski sequence \(K\) and its tail \(W=22112122\ldots\). The length bound is sufficient. We have not optimized it.

The [exact gap calculation](recurrence.md) now gives optimal thresholds through 133. The [three-move test](walk_padded.md) gives all words through length 88 in the same interval, and all words through length 133 in 1,694,146 digits. The results below concern the two sides of the starting boundary.

The test here is different from measuring [the first appearance of each word](appearance.md) in a particular prefix. We ask for a bound independent of both the row and where the interval begins. The long-term question is minimality of the whole smooth shift. We give an equivalent finite reachability test at each depth, and a weaker sufficient condition for every word to occur in \(W\). Neither infinite condition is verified here.

## 1. The tests

A smooth row is a bilateral sequence of ones and twos whose rows of run lengths continue to have this property. A finite smooth word is a factor of such a row. Equivalently one can test by [trimming the exposed singleton runs](complexity.md) when differentiating a finite word. Every smooth word extends to a row. Thus a result about every interval in every row applies to every finite smooth word of at least the indicated length.

Let \(S(i)\) be the start of the run produced by site \(i\) of the parent row under integration. Write
\[
 P(i)=S(i)-1,\qquad R(i)=S(i)+1 .
\]
In compositions the maps refer to successive levels. The **ordinary colors** at a site are the letters at \(S(i), S^2(i),\ldots\) as the integrations proceed. Any prescribed list can be realized, choosing the orientation at each integration. At a step on a list starting with \(c\), a [boundary walk](walk_tail.md) takes one of the following two moves, corresponding to \(S,P\) respectively.
\[
             c v\mapsto v,\qquad c v\mapsto g_{3-c}^{-1}v,\qquad
                   g_a(i u)=(3-i)g_i^a u .
\]
The empty list is fixed by both \(g_a\). When discussing probabilities, choose the two moves fairly and independently. Denote this transition by \(Q\).

* The **color test** at \((k,n)\) asks if every list of length \(n+k\) gives all \(2^k\) possible lists after exactly \(n\) moves.
* The **key test** at \((k,n)\), \(n\ge1\), asks if every list of length \(n+k-1\) gives all \(2^k\) combinations of the letter at the endpoint and the \(k-1\) remaining colors. The last step from \(c v\) gives \((c,v)\) or \((3-c,g_{3-c}^{-1}v)\).

Success persists on increasing \(n\), by taking an arbitrary first step. The key test at \((k+1,n)\) implies the color test at \((k,n)\) by forgetting the letter. Conversely, for a given key \((d,v)\) there are **two** lists before the final step giving that key,
\[
                         d v,\qquad (3-d)g_d v .                     \tag{1}
\]
Consequently even if every input misses at most one target in the color test at \((k,n)\), we have the full key test at \((k,n+1)\).

**Theorem 1.** The following are equivalent.

1. Every smooth word occurs in every sufficiently long smooth word. Equivalently the full bilateral smooth shift is minimal.
2. For each \(k\) the color test succeeds at some \(n\).
3. For each \(k\) the key test succeeds at some \(n\).
4. For every [entrance law](walk_entrance.md), the probability assigned to each list of each finite length is positive.
5. Every limit of endpoint laws as in that paper has full support on the space of smooth rays.

We first prove the quantitative part of \(3\Rightarrow1\).

## 2. From keys to intervals

For an interval \([u,v)\) in a row, its **padded expansion** is \([P(u),R(v))\). This puts one site on each side of the ordinary expansion. The word in it depends only on the original word and the color at \(S(u)\). The rule includes the empty word at \(u=v\), giving \(12\) or \(21\). Every further padded step increases the length by at least two.

Let \(m_i\) be the shortest result of \(i\) padded steps from the empty word, with \(m_0=0\). Let \(M_i\) be the longest result of \(i\) padded steps from a single digit, allowing 1 and 2. For \(k\ge1\) set \(L_k=m_{k-1}+1\).

**Interval bound.** If the key test succeeds at \((k,n)\), every interval of length
\[
                              M_{n+k-1}-1                            \tag{2}
\]
contains all smooth words through length \(L_k\).

To see which words are needed, take an arbitrary smooth row and go up \(k-1\) run derivatives. To each site \(j\) there corresponds the interval
\[
                   [P^{k-1}(j),R^{k-1}(j+1))
\]
back in the original row. This is a padded expansion of a single letter. It is determined by its key, since the orientation at the padded left edge follows by correcting the ordinary color by the distance to that edge. This distance is known from previous levels by [the interval recursion](walk_information.md). The overlap with the next interval has length at least \(m_{k-1}\), being the padded expansion of the empty word at \(j+1\). Taking the last left edge at or before a prescribed start now covers \(L_k\) letters from that start. Thus the \(2^k\) possible keys suffice to exhibit every required word.

For the uniform placement, set \(h=n+k-1\). In a possibly different smooth row take any bottom start \(x\) and go up \(h\) derivatives. Choose \(p\) with
\[
                      P^h(p-1)<x\le P^h(p).
\]
Starting at \(p\), the successful test gives a site \(j\) for each desired key \(k-1\) steps above the bottom. All these sites lie between \(P^n(p)\) and \(S^n(p)\) inclusive. Since \(n\ge1\), also \(j+1\le R^n(p)\). By monotonicity, all the corresponding padded intervals are contained in \([P^h(p),R^h(p))\). Finally
\[
                  R^h(p)-x\le R^h(p)-P^h(p-1)-1\le M_h-1,
\]
as the larger padded interval starts from just the one digit at \(p-1\). This proves (2). The lengths \(L_k\) tend to infinity.

## 3. Necessity and limiting probabilities

Suppose 1 holds. For a fixed \(k\) every color list is forced at a marked \(k\)-fold ordinary cut by some finite smooth word in the bottom row. To construct such a word, integrate a smooth row with a marked site and the desired colors. At its image under \(S^k\) read enough letters on both sides to recognize the successive run starts back to that site. This requires only a finite window. Each single derivative can recover a specified finite group of complete runs with one exterior letter at each end, and we repeat this finitely often. The marked cut and its orientations are then valid at every occurrence of the word.

In any experiment on \(n+k\) colors, the sites reachable at time \(n\) form the interval \([P^n(i),S^n(i)]\). Neighboring run starts are separated by one or two, so the assertion follows by induction. There are at least \(n+1\) sites. Their ordinary \(k\)-fold image, taking the complete runs, is at least as long. By 1 it contains all the forcing words when \(n\) is sufficiently large. Every corresponding marked cut comes from a reachable site, proving 2. Equation (1) proves \(2\Rightarrow3\).

For an entrance law, the length-\(k\) distribution is obtained from the length-\((n+k)\) distribution by \(n\) fair steps. Thus success in 2 gives a uniform lower bound \(2^{-n}\) on every entry. If instead a test fails at every time for some \(k\), there is a fixed target missed at arbitrarily large times. Choose those starting lists. Extend each experiment to consume all its colors, and take a diagonal limit of the remaining-list distributions at every fixed time before the end. This gives an entrance law with a zero entry. Hence 2 and 4 are equivalent.

Minimality implies 5 by the [positive shift ratios](walk_fixed.md). A specified word must appear among a bounded set of forward shifts, so the cylinder at zero cannot have zero measure. If 1 fails, compactness gives a bilateral smooth row avoiding some smooth word everywhere. Use its successive higher derivatives as starting rows, integrating back to this row for every duration. Every endpoint ray avoids the word, so the same holds in any subsequential limit. This proves the remaining equivalence.

## 4. A weaker test for the classical word

Use the compact set of one-sided infinite lists. A **stationary list law** is a probability \(\alpha\) with \(\alpha Q=\alpha\). Its prefix distributions give an entrance law. Here time stationarity concerns steps between rows. It imposes no invariance under horizontal shifts of the endpoint.

If every stationary list law has full support, then **every smooth word occurs infinitely often in \(W\)**. In particular uniqueness of the stationary list law would suffice, since the independent fair law is stationary. To see this, fix \(b\ge1\) and take the closure of all infinite ordinary lists at sites \(i\ge b\) of \(W\), with \(W\) itself on every level. Both moves preserve this closed set since \(P(i)\ge i\) for \(i\ge1\). It supports a stationary probability by taking a subsequential weak limit of Cesàro means of the transition iterates. The two moves are continuous. Thus the closure must be the full list space. For any prescribed smooth word choose colors \(c\) so that expanding 2 with these colors contains it, by [the forcing lemma](growth_support.md#2-any-prescribed-word-can-be-forced-somewhere). An ordinary list beginning with \(2c\) supplies that expansion starting at a site at least \(b\). Let \(b\) increase.

In fact full support of all stationary list laws is equivalent to absence of any proper nonempty closed set preserved by both moves. In the reverse direction use that the support of a stationary law is forward invariant since both alternatives have strictly positive probability. The analogous test for all entrance laws in Theorem 1 addresses recurrence uniformly in the row. None of these statements alone estimates the ordinary frequency of twos in \(W\).

## 5. Exhaustive tests

The second and third columns give the first successful time in each test. The last column is an interval length sufficient for every smooth word in the fourth column. The formula uses the key time and the maximum at height \(h=n+k-1\).

| \(k\) | Colors | Keys | \(L_k\) | Words at \(L_k\) | \(h\) | Interval |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 2 | 1 | 3 |
| 2 | 4 | 3 | 3 | 6 | 4 | 23 |
| 3 | 7 | 6 | 6 | 18 | 8 | 142 |
| 4 | 9 | 9 | 10 | 50 | 12 | 754 |
| 5 | 13 | 13 | 16 | 142 | 17 | 5,789 |
| 6 | 16 | 16 | 25 | 410 | 21 | 29,353 |
| 7 | 19 | 18 | 38 | 1,166 | 24 | 99,117 |
| 8 | 21 | 21 | 58 | 3,434 | 28 | 501,940 |
| 9 | 23 | 23 | 88 | 10,174 | 31 | 1,694,146 |

At \(k=8\), 20 moves leave 56 of the \(2^{28}\) initial lists each missing one color list. The other inputs are already complete. By (1) every key is possible one step later. With only 20 moves the key test itself fails on 40 of the \(2^{27}\) initial lists. At \(k=9\) the last unsuccessful step leaves 40 omitted input-output pairs for colors and 64 for keys. Step 23 covers all \(2^{32}\) inputs for colors and \(2^{31}\) inputs for keys, with 512 possible targets in either test.

**Computation.** For a fixed set of targets store the omitted set \(B_n(f)\) at each starting list. For the color test start at time zero, omitting every target except the input itself. For keys start at time one with the two exceptions from §1. In either case
\[
                    B_{n+1}(cv)=B_n(v)\cap B_n(g_{3-c}^{-1}v).       \tag{3}
\]
The [program](walk_reach.cpp) uses fourfold symmetry whenever two colors remain. Toggling either of the last two bits commutes with \(g_a\). For the penultimate bit, the resulting action on the last bit is independent of the changed color, since either digit action toggles that bit. The assertion propagates to longer lists by the recursion. Thus we need only inputs ending in two zero bits, with the four variants of the output bits in separate mask words. As soon as few nonempty masks remain, store a sorted list of those inputs and try only their two extensions at the front. An empty first set on the right of (3) can never give an omission.

For \(k=9\) split the targets into eight groups of 64. Each group includes all four final orientations for each of 16 consecutive low parts. Common toggles preserve each group. Counts of missing **pairs** add over the groups. Counts of failing inputs might overlap and are not added. The first successful time is the maximum of the eight individual times. See the [color groups](data/walk_parts9.csv) and [key groups](data/walk_key_parts9.csv).

The [unpartitioned color](data/walk_reach.csv) and [key](data/walk_keys.csv) tables cover \(k\le8\), starting at 3 for keys. The [independent check](verify_walk_reach.py) also tests the small key cases by direct expansion. It reconstructs the reachable interval, integrates all the remaining levels at ordinary cuts and compares actual letters, without using \(g_a\). It checks the reported witness in each row and all inputs through \(k=4\). It also builds the padded words, counts their distinct subwords and checks the totals against the [literal derivative test](verify_complexity.py). The bounds use the [shortest empty expansions](data/strong_levels.csv) with generation zero starting at length two, and the [longest singleton expansions](data/single_levels.csv) with [generation 31](data/single31.csv) stored separately. See the [commands](REPRODUCE.md#which-lists-and-words-are-reached).
