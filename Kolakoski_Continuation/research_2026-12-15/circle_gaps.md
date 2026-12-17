# Two samples of equal length with disjoint omissions

17 December 2026 · Finite calculation

Compare all factors of the periodic repetition of the [odd circle](odd_circles.md) at round 23 with all factors fully contained in the first \(816\,408\,865\,818\,153\) digits of \(K\). This is one period of the circle. In both cases every smooth word through derivative height 27 occurs. Both samples miss some words at height 28. **No smooth word at that height is missing from both.**

| Occurrence of a height-28 word | Number of words |
|---|---:|
| Both samples | 5,190,910,248,749,894,849 |
| Only in the classical prefix | 59,086,596,982 |
| Only on the circle | 134,381,406,141 |
| Neither | 0 |
| All | 5,190,910,442,217,897,972 |

These are counts of different strings. A string seen at many sites counts once. On the circle we include factors crossing the seam. On \(K\) we use an ordinary prefix without wrap-around. The samples first disagree at digit index 331,473,184.

## 1. Checking the two sets

The [forward traversal](tree_incidence.cpp) of the circle starts with \(2^{14}\) copies of \(w_9\), pairs its halves and computes the counts of all keys at height 28, then projects down. The [reverse traversal](tree_missing.cpp) walks the copies in the opposite direction with an inverse permutation. It counts the keys of forward tiles using the phase recovered at their left boundaries. The full unpaired traversal gives the same first two census lines, including the first maximizing and minimizing keys and the sums of squares. At height 27 the least count is 18. At height 28 exactly 536,870,904 of the 536,870,912 keys appear. The [eight absent keys](data/tree_lost23.csv) split into the two [symmetry orbits](circle_axes.md)
\[
 \begin{aligned}
 &68\,074\,697,\ 96\,902\,373,\ 470\,727\,881,\ 499\,555\,557,\\
 &130\,211\,770,\ 213\,761\,314,\ 347\,979\,042,\ 532\,864\,954 .
 \end{aligned}
\]
Here bit zero is the seed minus one. The other bits are the successive entering colors minus one.

For the classical prefix use the [first-arrival computation](appearance.md) on the reference length \(2\cdot3^{30}=411\,782\,264\,189\,298\). All codes missing from its interior were retained, including any with boundary copies. Every other code is already present in full. Among the retained keys, exactly fourteen have their first cut with ordinal at least three beyond the new comparison length. The first of those cuts in \(W\) lies at \(820\,201\,943\,899\,265\). The [maximum length](data/height_counts.csv) of a height-28 word is 501,941. Every retained hit on the near side fits even the largest possible margin at the right end. On the far side even the largest left margin cannot bring a word into the comparison. The [boundary table](data/coverage_edges.csv) rules out the first three cuts for every key in question. The classical coverage through height 27 follows from the [height table](height_coverage.md).

The [list of omissions](data/circle_gaps.csv) includes all fourteen keys. It records for each missing family, on either side, the first cut in \(W\) and the first starts of its shortest and longest words in the infinite \(K\). For the eight absent from the circle, a [separate search](span_scan.cpp) through 9,650,000,000 driver letters finds all eight by ordinal 981,272,811. The [verification](verify_circle_gaps.py) recovers their physical coordinates from the sums, then can read the longest word of each of the 22 families literally from the [digit index](word_index.md). Each starting position is numbered from zero.

## 2. From keys to words

At height 28 every nonempty terminal fixes one key. An empty terminal fixes an entering list and accepts either seed. The [anchoring rule](tree_windows.md) is exact on a circle. In the classical prefix the cut and boundary checks above make each family wholly present or wholly absent. Neither set of missing keys contains two keys differing just at the seed. Thus there are no absent empty-terminal families. The two lists are disjoint.

For each missing single-seed key let \(m,M\) be the lengths of the shortest and longest words, and \(g,G\) the corresponding left margins before the anchor. The [rectangle description](coverage.md) gives every word in its family exactly once by adding between 0 and \(A=G-g\) sites on the left and between 0 and \(B=M-m-A\) sites on the right. This contributes \((A+1)(B+1)\) distinct strings. For the key 470727881, for instance, \(m=216\,869\), \(M=461\,947\), \(g=70\,600\), \(A=141\,086\) and \(B=103\,992\). It accounts for 14,672,060,391 strings in the classical prefix alone.

The table follows by summing these integers and using the full smooth count. It distinguishes two kinds of finite omission. Every word absent from this classical prefix does occur later in \(K\), by the same first-arrival calculation. No deduction about the asymptotic digit density uses the numerical size of the overlap.
