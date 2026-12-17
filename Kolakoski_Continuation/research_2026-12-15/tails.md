# All finite changes between two-sided smooth words

16 December 2026 · Proposed classification for review

Let \(X\) be the full Kolakoski shift on the digits \(1,2\). A bilateral row lies in \(X\) if it can be differentiated indefinitely by replacing the successive runs with their lengths, always obtaining rows on these two digits. We use the full shift of **smooth** rows in the sense of [Mitchell, Walton and Whittaker, arXiv:2611.06878v2, §2](https://arxiv.org/abs/2611.06878v2). We do not assume every smooth word occurs in the classical sequence.

**Finite-change theorem.** Up to simultaneous translation and exchange of the rows, there are exactly **128** pairs of different smooth rows that agree outside a finite interval. For any such pair,

* the smallest interval containing the differences has length at most **25**,
* at most **nine** digits change, and
* exactly **four** pairs change a single digit.

Both maxima are sharp, attained by different pairs. For example, the following two words occupy the 25 sites of [pair 189](data/tail_pairs.csv). The infinite left and right continuations are identical between rows.

~~~text
1221211212211211212212211
2212112212211211212212112
~~~

We prove a general result allowing **different relative shifts at the two ends**. Work up to translation of each row separately, that is, with shift orbits. Two orbits are left asymptotic if representatives agree sufficiently far to the left, and right asymptotic is defined analogously. Each relation, and their intersection, is an equivalence relation. For a pair related on both sides, the absolute difference between the two relative shifts is called the lag. An eventually periodic ray is impossible. Indeed differentiation of a periodic tail of least period \(n\) gives a tail of period at most the number of runs per period, strictly smaller unless all runs are singletons, which gives a constant tail. A constant tail is impossible. Thus each relative shift is unique, and lag zero corresponds exactly to the finite-change problem.

**Classification.** There are **272 unordered pairs** of distinct orbits related on both sides. They form **248 classes of size two and eight classes of size three**. There are no larger classes. The nonzero lags are \(1,2,4,5,7\).

| Lag | 0 | 1 | 2 | 4 | 5 | 7 |
|---|---:|---:|---:|---:|---:|---:|
| Pairs | 128 | 128 | 4 | 4 | 4 | 4 |

The [orbit characterization](classical_orbit.md) uses these classes to distinguish the classical row and its complement intrinsically inside \(X\). The first part of the proof also gives an upper bound of three for agreement on **just one** tail, with no requirement at the other end.

## 1. One common tail

Take a finite collection of distinct orbits agreeing on the left and translate them to a common alignment. For a pair, the cut just before the first difference is its left cut. Differentiation preserves left-asymptoticity and distinctness. Indeed the common tail fixes the matching of runs sufficiently far left. If the differentiated orbits were equal, their integrations would either be translates or complementary translates. The latter possibility would give an eventually periodic left tail by applying the complementary shift twice.

Write \(I_i(u)\) for integration beginning with color \(i\), and \(\bar i=3-i\). On integrating a matched pair with a common choice of orientation, its left cut moves to **one site after** the start of the run for the first differing digit. The digits there have run lengths 1 and 2, so the first child agrees and the next children differ. For a right match the cut just after the final difference moves to one site **before** the corresponding run start. On differentiation and reintegration the common orientation is forced by the shared tail. All cut rules are translation invariant.

Consider two left cuts on a single row, each for a match to one of the other rows. Their order is preserved under integration. The distance between them becomes the sum of the digits between them since both move by the same extra site. Following the collection through successive differentiations, a positive such distance decreases weakly and eventually stabilizes. Stabilization requires every intervening digit to be a 1 throughout those high levels. Two consecutive such digits cannot persist since their integration uses opposite colors. So far enough back each pair of distinct cuts on any row has distance one, with digit 1 between.

At the earliest split of the whole collection on such a high level, divide the rows according to the two differing digits. In the group starting with 2 there cannot be a later split, since distance one would require digit 1 at the earliest split on that row. In the group starting with 1 the only later split is immediately after it. Thus there are **at most three orbits**. Applying this to every finite subcollection proves the general bound, and reversal gives the same result on the right.

### The triple at the classical word

In a triple at every sufficiently high level, the single digit between the two cuts is 1. If the orientation at the earlier cut is \(i\), then after integration the new intervening digit is \(\bar i\), since the two cuts move one site into their new runs. Hence throughout these high levels \(i=2\).

Let \(W=221121\ldots\) be the fixed run word starting at 2, and \(Q=W[1:]\) in zero-based indices. Write \(Q^R\) for its reversal to a left-infinite ray. The common left ray at the earlier cut is \(Q^R\). Indeed on integration with color 2 its reversal \(q\), read outwards from the cut, is updated by
\[
                              q\longmapsto 2 I_1(q).
\]
This adds at least one determined letter at each step, so an infinite ancestry gives the unique fixed ray. It is \(Q\) since \(W=2Q=22I_1(Q)\).

The three actual rows sharing that ray are
\[
            Q^R\,212\,Q,\qquad Q^R\,11221\,Q,\qquad Q^R\,12211\,Q. \tag{1}
\]
To check existence, integrate with color 2 at the central start, taking the first and last new central digits into the shared rays. Both rays become the same as before by \(Q=2I_1(Q)\). The three centers become \(212,12211,11221\), respectively. Thus these rows differentiate indefinitely. They are distinct orbits, since at the unique common left alignment they differ. By the upper bound they exhaust this left-asymptotic class. This proves that every triple sharing a left tail differentiates to (1) after finitely many steps.

## 2. Two common tails

Now take two orbits related on both sides. On each row let the central interval run from the left cut to the right cut. Its length \(l\) is signed, negative when the matching portions overlap. For example if the two shifts coincide and the rows differ at a single digit, both lengths are one. In general the absolute difference between the two signed lengths is the lag.

On integration with both tails matched, the new length is the signed digit sum between the cuts minus two, by the two one-site rules. Differentiation can be iterated on the pair indefinitely, with both matches retained. At each step the unique alignment on each side determines which cuts to use. A nonpositive length has successor at most \(l-2\). A length \(l\ge9\) has successor at least \(l+1\) by absence of triples. Thus sufficiently far in the ancestry both lengths lie between 1 and 8, since otherwise a fixed original length would be arbitrarily negative or positive.

When both lengths are positive, write \(u,v\) for the two central words. Their first digits differ and their last digits differ. To integrate the pair preserving both agreements, the choice of first color \(i\) must be common and the two lengths must have the same parity. These conditions suffice. The right continuation starts in the same color on both rows precisely by the parity condition. The new centers are
\[
                  I_i(u)[1:-1],\qquad I_i(v)[1:-1],               \tag{2}
\]
deleting one digit at each end. The new common rays include the deleted digits. If a center integrates to just one digit, that digit belongs to both rays on that row. The signed length is then \(-1\). The two rows still differ immediately beyond each maximal match by the cut rules. In the calculation a nonpositive length is reached only in pairs with odd lag, so no further common integration is possible.

### All possible remote ancestors

Form a directed graph on unordered pairs \(u,v\) of lengths 1 through 8 without triples, with opposite digits at each end and the same length parity. Follow (2) with either color if the result is another such vertex. Discard vertices without an incoming edge repeatedly, then vertices without an outgoing edge repeatedly. The initial 2,003 vertices give just the following five. These are the only arrows between them.

| Name | Centers | Color | Next |
|---|---|---:|---|
| A | \(122,221\) | 1 | A |
| B | \(212,11221\) | 2 | C |
| C | \(212,12211\) | 2 | B |
| D | \(11212,21211\) | 1 | E |
| E | \(12112,21121\) | 2 | D |

An infinite backward path must stay in this remaining graph sufficiently far back. The finite removal steps cannot delete any vertex sufficiently far from the finite end of the path. The table is small enough to check also from the [single-word cycles](junctions.md#3-the-persistent-central-words) by matching colors and requiring opposite first and last digits. The [paired verifier](tail_classes.py) constructs the pair graph independently.

Each of the five vertices specifies exactly one unordered pair of orbits with this periodic ancestry. The successive common flanks are determined to lengths growing by at least one per step. For B and C the common rays are \(Q^R,Q\) as in (1). A is the other pair of (1) with the two shared digits taken into the flanks, so its rays are \((1Q)^R,1Q\). For D and E let the right rays \(P_1,P_2\) be specified by
\[
                     P_1=1 I_2(P_2),\qquad P_2=2 I_1(P_1).
\]
These determine unique infinite words by successively longer prefixes. D uses \(P_2^R,P_2\) and E uses \(P_1^R,P_1\). Since both centers at each of these vertices have odd length, the last run color equals the first. Thus the same equations work for the reversed left rays. Applying (2) verifies the two-cycle and supplies all ancestors. This proves existence and uniqueness without assuming that a single given smooth row contains all the words.

### Leaving the five vertices

Keep one copy of each of the five pairs. From each take the other color, then both colors whenever the lengths have the same parity. Stop a branch on unequal parity. No path that has left the five vertices returns to one. The counts by number of steps since the last visit are

| Steps | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| All pairs | 5 | 5 | 10 | 20 | 24 | 16 | 32 | 32 | 32 | 64 | 32 |
| Equal shifts | 3 | 3 | 6 | 12 | 8 | 16 | 16 | 16 | 32 | 16 | 0 |

All branches stop by step ten. This is a finite enumeration with just the two operations in (2) and the parity test. Every choice is realized by integrating actual bilateral rows. The choices are recoverable from the final pair by differentiation and the last common left digit at each step. There is also a direct duplicate check using the two tightened cuts and 40 digits of context on each side. The central words alone would merge distinct pairs.

## 3. Which pairs belong to triples?

By §1 a triple must differentiate to (1). To preserve both matches on all three rows, all three current lengths must have like parity. Choose color 1 to leave (1), since color 2 just interchanges two rows. The complete list of results is as follows, with \(\epsilon\) the empty word.

| Integration colors | Short center | Two longer centers | Lag to the short center |
|---|---|---|---:|
| None | 212 | 11221, 12211 | 2 |
| 1 | 121 | 21122, 22112 | 2 |
| 11 | 22 | 121221, 122121 | 4 |
| 12 | 11 | 212112, 211212 | 4 |
| 111 | 12 | 2212211, 2211211 | 5 |
| 112 | 21 | 1121122, 1122122 | 5 |
| 121 | \(\epsilon\) | 1211212, 1212212 | 7 |
| 122 | \(\epsilon\) | 2122121, 2121121 | 7 |

There are eight triples. The [computed table](data/tail_triples.csv) also checks all 24 unordered pairs in these triples against the full list after independently finding the two pairwise cuts. The remaining \(272-24=248\) pairs form two-element classes. In every triple the two longer centers are the finite-change pair. Thus there are no three different rows agreeing off a common finite interval.

## 4. Reproducing and inspecting the examples

~~~sh
python3 -B tail_classes.py --literal --radius 2048
python3 -B tail_classes.py --pair 189 --radius 60
python3 -B tail_classes.py --pair 153
~~~

The [272-row table](data/tail_pairs.csv) includes the initial vertex and all integration colors for regenerating the pair to any radius. A tilde and a digit indicate the one-site overlap and an empty field is the empty center. The Hamming count is given when the shifts agree. Pair 153 attains nine changes and pair 189 attains the greatest span. Pairs 21–24 give the single-site changes.

The verifier separately integrates full centered windows, checks maximal matching flanks, rejects duplicate aligned contexts and, with the literal option, tests the trimmed derivatives of both windows in every pair. With radius 2,048 the literal test covers more than four thousand digits per row. The proof for infinite rows comes from the periodic ancestors and integrations, independent of this finite window size.
