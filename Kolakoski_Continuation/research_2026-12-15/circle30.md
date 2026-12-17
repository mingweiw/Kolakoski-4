# How much do an odd circle and a classical prefix miss together?

17 December 2026 · Exact finite calculation

Take the [odd circle](odd_circles.md) \(w_{24}=I^{48}(1^{2^{24}})\) of length
\(L=3{,}673{,}839{,}902{,}589{,}915\), where \(I\) reads run lengths beginning with digit 1. Compare it with the first \(L\) digits of \(K=122112122\ldots\) or \(W=22112122\ldots\), with \(K=1W\). Windows on the circle can cross the seam. Windows in a prefix must lie completely inside it. A smooth word is counted once regardless of its number of occurrences.

The [previous comparison](circle_gaps.md) found no common omissions at height 28 and round 23. At round 24 both samples contain all smooth words of heights at most 29. At height 30 the result changes.

| Occurrence of a height-30 word | Distinct words |
|---|---:|
| Both samples | 105,091,992,717,349,395,955 |
| Only the classical prefix | 11,941,318,957,929,476 |
| Only the circle | 12,001,171,001,071,705 |
| Neither | 1,247,799,764,850 |
| Total | 105,115,936,455,108,161,986 |

There are just **34 families** missing from both. The [shortest missing word](data/missing_464421.txt.gz) has length **464,421**. It first occurs at zero-based position 3,781,220,765,311,765 of \(W\), one later in \(K\). Extending the classical prefix to \(D_{32}=2\cdot 3^{32}=3{,}706{,}040{,}377{,}703{,}682\) leaves all 34 families absent from the union.

## 1. Which families are missing?

Use the [cut lemma](coverage.md) for a word whose first empty or singleton derivative is at height \(h\). Its code consists of an even phase \(\phi\), encoding the successive entering colors, and a terminal \(s\in\{0,1,2\}\), with 0 for empty. At a driver position \(t\), write \(S(t)=\sum_{i<t}W_i\). The key stores the digit minus one in bit 0 and the colors minus one at \(t,S(t),\ldots,S^{h-1}(t)\) in bits 1 through \(h\). A singleton needs key \(\phi+s-1\). An empty terminal accepts either of the keys \(\phi,\phi+1\). Use the analogous keys around the circle. It has enough complete cyclic run readings for this test by the [circle argument](tree_windows.md).

For the classical prefix of length \(M\) let \(u\) be the greatest ordinal with \(S^{30}(u)<M\). The [joint scan](two_prefixes.cpp) takes the interior
\[
                                3\le t<u-4.
\]
At both lengths this leaves at least three complete driver letters on each side of the terminal with room to shift the right endpoint by one for \(K\). Indeed \(t+4\le u-1\). Any later possible occurrence uses one of the remaining five keys up to and including \(u\). An empty terminal also needs a site to the right of its anchor. The extra initial digit of \(K\) is removed on the first differentiation of any nonsingleton word that begins there, so the anchoring cut remains nonnegative. The scan tests that **every** reserved key occurs elsewhere in the interior.

| Prefix length | Exclusive upper limit \(u-4\) | Absent keys | Phases lacking both keys |
|---:|---:|---:|---:|
| \(L\) | 19,159,418,768 | 286,712 | 23 |
| \(D_{32}\) | 19,327,348,979 | 264,824 | 19 |

The [circle survey](data/tree_lost24.csv.gz) has 286,180 missing keys with 20 phases lacking both. The [height census](data/tree_incidence.csv) has minimum multiplicity four at height 29 on the circle. The corresponding [classical threshold](height_coverage.md) lies below \(L\). These facts settle all lower heights. Every height above 30 requires at least 667,954 letters by the padded length bound.

## 2. Counting without expanding the families

At a compatible interior cut the entire family occurs. For its shortest word let \(m\) be its length, \(g\) the distance from the start to the anchor. Let \(A,B\) be the largest extra margins at left and right. Each pair of additions \(0\le a\le A,\ 0\le b\le B\) gives a different word of length \(m+a+b\). Its start is \(S^{30}(t)-g-a\) in \(W\), one later in \(K\). The [rectangle calculation](range_sets.cpp) collects the 572,901 families absent from at least one of the samples. In the [compressed table](data/circle30_ranges.csv.gz) the contributions 1, 2 and 4 in the mask mean absence from the circle, the equal prefix and the larger prefix respectively. For an empty terminal intersect the two single-key masks bit by bit.

Summing \((A+1)(B+1)\) by mask gives the [subtotals](data/circle30_summary.csv). The joint families all have mask 7 and all have singleton terminals. For example, the first of the [34 records](data/circle30_shared.csv) has phase 1,380,366,542, terminal 2, \(g=47{,}113\), \(A=307{,}711\), \(B=283{,}235\). It represents 87,155,116,032 strings. Its first cut has ordinal 19,719,423,084. The shortest word reaches its end at prefix length 3,781,220,765,776,186 in \(W\).

An [independent moving-window check](verify_ranges.cpp) reconstructs all rectangle sizes. The [overlap checker](verify_circle30.py) compares masks to the original omission lists, tests the extreme members of the common families by inverse differentiation and can read their literal copies from the [digit index](word_index.md). The [supplement calculation](circle_supplement.md) asks for the least classical contribution needed when the circle is already available.
