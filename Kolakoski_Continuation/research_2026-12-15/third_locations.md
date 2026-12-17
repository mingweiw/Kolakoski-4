# First appearances of the four-thirds powers

17 December 2026 · Proposed proof with finite computation

The [enumeration](four_thirds.md) gives 347 displacements \(p\) for which a match of length \(n\ge p/3\) is possible in a smooth word in the stated range. Fix the **largest** \(n\) at each such displacement. An optimal word includes the whole period and the matched continuation, so it has length \(p+n\).

**Result.** All 1,422 period and word pairs attaining these optima occur in \(W=221121\ldots\) and in \(K=1W\). The following prefix lengths are exact.

| Required content | Length in \(W\) | Length in \(K\) | Last displacement to qualify |
|---|---:|---:|---:|
| At least one optimal word for each period | 345,189,141,983,836 | 345,189,141,983,837 | 592,645 |
| Every optimal word for every period | 827,294,727,163,257 | 827,294,727,163,258 | 592,669 |

The first row includes a match of length 202,676 at displacement 592,645. The second waits for the third of four words in lexicographic order for the final period. Their starts, counted from zero in \(W\), are shown below.

| Lexicographic index | First start | Matched length |
|---:|---:|---:|
| 1 | 127,086,875,839,769 | 202,631 |
| 2 | 534,017,095,882,702 | 202,631 |
| 3 | 827,294,726,367,957 | 202,631 |
| 4 | 6,426,788,697,113 | 202,631 |

The [period table](data/four_thirds.csv) includes the earliest start for each of the two sequences, and the latest **first** start in \(W\). There are 11 periods with two optimal words, 324 with four, 11 with eight and one with sixteen. The last case occurs at period 36. A word is counted at each specified period it realizes. No claim that every period is least is needed.

## Proof and checks

In [the hit table](data/third_hits.csv), the root index orders the optimal words at that period lexicographically from 1. The letters used in the first period determine the extension. The cut code records the derivative height \(H\), successive entering colors, terminal singleton or empty cut, and the distance \(d\) from the start to the cut. At driver index \(t\) the test is compatibility with those colors and terminal, together with \(S^H(t)\ge d\), where \(S\) is the prefix digit sum on \(W\). By [the cut lemma](coverage.md) and the [left-end argument](near_squares.md) this is necessary and sufficient. The first compatible cut passing the test gives the first start \(S^H(t)-d\), since \(S\) is strictly increasing.

The [direct scanner](first_codes.cpp) handles 1,270 words with \(H\le26\). For the remaining 152, at heights 27 through 30, the [projected search](span_scan.cpp) scans in order, retaining any initial hits at \(t<3\) and the first interior one. The entering colors at a smaller height are the low bits of those at height 31. An interior match always has enough space by the margin lemma. The last driver index needed is 4,314,421,405. This is a first-hit computation. A later digit comparison alone could only certify occurrence.

The [checker](verify_third_hits.py) reconstructs the optima from the period calculation. In the full replay it verifies the cut position and colors, reads the actual driver digit when specified, and compares the **entire** target with the [index](word_index.md). It tests the first mismatch after each match and the preceding mismatch whenever the earlier site exists. The total compared length, before neighboring checks and including overlaps, is 84,426,226 digits. The 690 hits shared with the shorter-period search agree. At the 75 displacements meeting the three-halves threshold the earlier table is recovered exactly.

For \(K\), check the additional possible start at zero by direct generation. Only period 4 attains its optimum there, so all the final records simply shift by one. For each period take the minimum or the maximum of the first starts, respectively, then add the whole length \(p+n\). Maximizing these endpoints over periods gives the two rows of the result.
