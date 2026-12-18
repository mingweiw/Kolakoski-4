# Covering an interval by using both ends of a run

17 December 2026 · Proposed proof with exhaustive checks for review

The [subsequent gap calculation](recurrence.md) gives exact thresholds, including 1,104,098 digits for length 133. This paper develops the covering method that supplies the starting bounds.

**Every interval of 1,694,146 digits in a smooth row contains all 30,266 smooth words of length 133.** Every interval of 501,940 digits contains all 10,174 words of length 88. Both conclusions hold for the classical word \(K=122112122\ldots\). These are sufficient interval sizes. We have no claim that they are the least possible.

The [original test](walk_language.md) uses both sides of a run's starting boundary. There is unused room near the right edge of its covering interval. Here we can take a third move, one site to the **right** of the start, until the very last step. No probability model is needed.

## 1. Filling the padded interval

For a site \(i\) in an arbitrary smooth row let \(S(i)\) be the first position of the run it produces. Write \(P(i)=S(i)-1,\ R(i)=S(i)+1\). On expanding the row \(n\) times, understand iterates to use the corresponding map at each step. In terms of ordinary run colors the three possible moves are
\[
         c v\longmapsto g_{3-c}^{-1}v,\quad v,\quad g_c v,\qquad
                         g_a(c v)=(3-c)g_c^a v .                    \tag{1}
\]
For the third move, the letter passed at the run start is \(c\), regardless of the run's length. On the last step keep just \(P,S\), recording also the letter landed on, respectively \(3-c,c\).

All sites in the **half-open** interval
\[
                         [P^n(i),R^n(i))
\]
are obtainable, with no others. Indeed, before the last move the analogous interval with its right endpoint included is filled, by induction from the singleton. Consecutive run starts are at distance at most two. The final move still covers without gaps and ends at \(S(R^{n-1}(i))=R^n(i)-1\). The rightmost site is available even if the last run has length one.

At \((k,n)\) test whether for **every** ordinary list of length \(n+k-1\) the interval thus reached contains every key of a digit and \(k-1\) remaining colors. Let \(m_j\) be the shortest length after \(j\) padded integrations from the empty interval. In one padded step, take all runs made by the input interval and add a site to either side. Put \(L_k=m_{k-1}+1\), and let \(M_h\) be the corresponding maximum length from a single digit. Success of the test implies that every interval of length
\[
                       M_h-1,\qquad h=n+k-1,                         \tag{2}
\]
contains every smooth word of length \(L_k\).

Here is the containment argument. In an arbitrary hierarchy the padded expansions of neighboring singletons through \(k-1\) steps overlap by at least \(m_{k-1}\) digits, since the overlap is the expansion from their common cut. Each such expansion is determined by its key. Thus these \(2^k\) possible blocks cover the smooth language at length \(L_k\), taking the latest left edge before or at the start of the desired word. Given an interval starting at \(x\) in the row to be tested, go up \(h\) derivatives and choose \(p\) with \(P^h(p-1)<x\le P^h(p)\). For every key there is a site \(j\) with
\[
                    P^n(p)\le j,\qquad j+1\le R^n(p).
\]
Therefore every required expansion \([P^{k-1}(j),R^{k-1}(j+1))\) lies in \([P^h(p),R^h(p))\). Its right edge exceeds \(x\) by at most \(R^h(p)-P^h(p-1)-1\le M_h-1\). This proves (2). As in the [two-move proof](walk_language.md#1-the-tests), every finite smooth word can be extended to a row, so no left extension assumption is needed for a particular interval of \(K\).

Consequently minimality of the smooth shift is equivalent to success of this test at some \(n\) for each \(k\). Indeed minimality implies success even with only the two original moves, and the \(L_k\) diverge. The assertion for arbitrary \(k\) remains open.

## 2. Results

The two step columns are the first successes for the original key test and for (1). Failure at the preceding time suffices to show minimality of the time, since success persists by allowing an arbitrary initial step. The interval uses the shorter test.

| \(k\) | Two moves | Three moves | \(L_k\) | Words | \(h\) | Interval |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 2 | 1 | 3 |
| 2 | 3 | 2 | 3 | 6 | 3 | 13 |
| 3 | 6 | 4 | 6 | 18 | 6 | 59 |
| 4 | 9 | 7 | 10 | 50 | 10 | 330 |
| 5 | 13 | 10 | 16 | 142 | 14 | 1,708 |
| 6 | 16 | 13 | 25 | 410 | 18 | 8,686 |
| 7 | 18 | 16 | 38 | 1,166 | 22 | 44,040 |
| 8 | 21 | 18 | 58 | 3,434 | 25 | 148,697 |
| 9 | 23 | 20 | 88 | 10,174 | 28 | 501,940 |
| 10 | 25 | 22 | 133 | 30,266 | 31 | 1,694,146 |

For the [original key test at ten](data/walk_key_parts10.csv), even 24 steps leave 24 missing ordered pairs of an input and a target. All \(2^{34}\) inputs succeed at 25. The [length search](padded_extrema.md) gives an interval bound of 5,718,307 digits with these moves. With the third move, 21 steps leave 6,624 missing pairs. At 22 steps all \(2^{31}\) inputs permit every one of the 1,024 targets. The [interval table](data/walk_padded.csv) also shows 2,640 missing pairs for nine bits at step 19 and none at 20.

To count the words at length 133 one may form all 1,024 padded singletons of height nine and take the union of their factors of this length. The minimum overlap is 132. As a check let \(b_s\) count padded expansions of the empty word at length \(s\), including the empty word itself. By the [second difference rule](complexity.md), the complexity at \(L\) is
\[
                        1+L+\sum_{s<L-1}(L-1-s)b_s .
\]
The same literal integrations through height nine give every term needed. Both counts give 30,266.

## 3. Eight input lists at once

Encode digits and colors minus one as bits, earliest first, starting with the least significant bit. Apply the following permutation to the **last three** bits only, with addition modulo two,
\[
              C_{abc}(x,y,z)=(x+a,y+b,z+c+ay).                     \tag{3}
\]
On three bits \(g_d\) adds \(1,d,d(1+x)\) respectively to \(x,y,z\). This follows directly by recursion, with \(d\) the actual digit. Commutation with (3) follows since either order gives the same cross term \(ad\). On longer lists the effect on the three final bits is a product of such actions determined by the earlier bits. The eight maps form the dihedral group of order eight and act freely. They are the [full finite centralizer](symmetry.md#permutations-commuting-with-the-full-finite-group), as proved also in the [stabilized shift calculation](stabilized.md).

In particular every move in (1) commutes with the change of the last three bits provided three colors remain. The group sends \(000\) to all eight patterns. For \(k\ge6\) the [program](walk_eight.cpp) uses groups of 64 targets. Each includes eight consecutive low values and all eight choices of the high three bits. A mask uses one byte for each high pattern. Only input lists with high bits zero need to be kept, with a byte permutation giving each of their seven companions. The [map table](walk_inverse.hpp) uses the same reduction in both directions.

Initially the missing set \(B_1(c v)\) excludes the two keys \((c,v)\), \((3-c,g_{3-c}^{-1}v)\). At each subsequent time intersect
\[
                  B_n(v),\quad B_n(g_{3-c}^{-1}v),\quad B_n(g_c v)
\]
to get \(B_{n+1}(c v)\), omitting the last set for the original test. A missing set can only be nonempty if the first one is nonempty. The code switches from arrays to a sorted list of the nonempty masks. Multiplying counts by eight restores the full input range. Missing **pair** counts add over the target groups. The numbers of unsuccessful inputs need not add since one input may miss targets from different groups.

The [independent replay](verify_walk_eight.py) integrates the actual letters, following the offset of the original cut and then all observed sites through the remaining integrations. It uses no phase permutations. It tests the small cases, recovers witnesses in the larger tables and checks the number of words against the second difference calculation. See the [commands](REPRODUCE.md) for full enumerations and repeat tests.

## 4. Partial counts for the next tests

For the [ten-color test](data/walk_colors10_partial.csv), 11 of 16 target groups are complete. Within these groups, 24 input and target pairs remain missing at step 24, and none at step 25. For the [eleven-bit padded test](data/walk_padded11_partial.csv), 15 of 32 groups are complete. In this part of the search, 4,456 pairs remain missing at step 23, and none at step 24. The [witness check](verify_partial_walk.py) covers only the saved groups. These counts give lower bounds on the number of steps needed for the full tests. The remaining groups could require more steps.
