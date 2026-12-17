# First matching parity lists through 50 bits

17 December 2026 · Exact finite computation

Write \(W=221121\ldots,\ S(t)=\sum_{i<t}W_i\). At a positive index \(p\) form
\[
        \theta_h(p)=(p,S(p),\ldots,S^{h-1}(p))\pmod 2 .
\]
Let \(v_h\) be the earliest positive index repeating an earlier positive list. Let \(p_h\) be the earliest index doing so with a **different next bit**. At each depth we minimize the later index, using the smaller earlier index to break ties. These tests address different questions. A repeated infinite list would eventually keep \(v_h\) constant. Such a pair never contributes to \(p_h\).

The [full results](data/phase_front.csv) give both exact minima at the first 50 heights. They also give the new lower bound
\[
               \boxed{\quad p_h\ge v_h\ge 134\,217\,728
                                \quad(h\ge51).\quad}
\]
In fact all 51-bit lists on \([0,2^{27})\), including the origin, are distinct.

| Height | \(v_h\) | \(p_h\) | Earlier partner for \(p_h\) |
|---:|---:|---:|---:|
| 43 | 7,243,362 | 11,476,312 | 174,018 |
| 44 | 7,243,362 | 10,062,741 | 516,653 |
| 45 | 7,243,362 | 10,864,985 | 4,468,075 |
| 46 | 7,243,362 | 7,243,362 | 2,978,736 |
| 47 | 17,739,709 | 26,609,321 | 18,443,389 |
| 48 | 17,739,709 | 17,739,709 | 12,295,585 |
| 49 | 46,002,674 | 46,002,674 | 10,003,374 |
| 50 | 76,494,490 | 76,494,490 | 67,717,818 |

The meanings of [the two exponents](split_rate.md) are asymptotic. In particular none of the observed values excludes a later change to faster growth.

## 1. Testing all positions once

The [base scan](phase_front.cpp) uses \(h=38\) and \(0\le p<2^{27}\). Write an entering color 2 as one bit set, color 1 as zero. This flips the parity bits but leaves equality unchanged. Position parity follows from the first color. Thus the 38 colors and \(\lfloor p/2\rfloor\) fit together in one 64-bit integer. Sort all the integers and keep every position in a group of at least two equal lists. If a longer label requires it, store the last few colors separately by position and partition equal groups once more by these colors. There is no hash-based equality test.

At a starting position of a stretch, apply \(S\) seven times to determine the first seven colors. The [height-31 directory](long_index.md) at \(S^7(p)\) determines the remaining 31 colors and \(S^{38}(p)\). To do this, take the last directory entry at or before that position and advance through the intervening driver letters. Within each stretch advance the entire phase by the run decoder, one driver letter at a time. The implementation splits an expansion at an intermediate row and processes many stretches together. It checks the entire outgoing phase, physical endpoint and driver endpoint against the next independently initialized stretch.

## 2. Continuing a list

Equal lists at height \(h+1\) must already match through \(h\). Write \(x=S^h(t),y=S^h(p)\) at a match with \(t<p\). An odd difference \(y-x\) identifies a split at this step. Keep each position that still has a partner in its own parity class. Append the newly determined bit. To obtain the new physical coordinates, advance the upper image by one application of \(S\), and look up the remaining 31 levels as before. This retains every pair within the new range.

For the stored [pairs](data/phase_pairs.csv.gz), the last row per height has zero in both position columns. Its last three entries give the exclusive scan limit, the number of pairs and the first later index, using the limit when no pair exists. The pair records keep both seeds. A match of phases does not require equality of seeds.

There are 33,889 pairs at height 38, then 16,949 at 39. At height 49 there are 16 among the full \(2^{27}\) positions. Exactly 14 split there. The two remaining later indices are 76,494,490 and 79,064,911. Both are below 111,111,717, the height-50 scan limit. Both pairs split at 50. Thus there is **no untested candidate** through \(2^{27}-1\) at 51, even though the height-51 directory projects fewer positions. For each further row we propagate the lower bound on the first possible omitted pair. It is at least the new scan limit and at least the minimum of the previous bound and the later indices of surviving pairs dropped for range. This explains the difference between the scan column and the lower-bound columns.

[The audit](verify_front.py) checks the transition of every recorded pair. For the smaller heights it merges [the earlier search](first_collisions.md) with this one. The two enumerations agree on all 1,832 pairs in their overlap. Literal short scans also test longer labels split across two arrays. A separate option checks the displayed witnesses by iterating prefix sums one step at a time.

## 3. What this says about raw words

Use [the origin correction](height_returns.md) to convert \(v_h\) to the earliest second start \(B_h\) of a repeated raw block of derivative height at least \(h\). At heights 49 and 50 the first matching phases have different seeds, so the attaining words use the cut between letters. Neither height needs an origin correction.

| Height | First start | \(B_h\) | Attaining length |
|---:|---:|---:|---:|
| 49 | 4,252,014,117,134,328 | 19,554,331,616,354,023 | 1,573,498,001 |
| 50 | 43,177,246,810,310,850 | 48,773,356,464,476,283 | 2,243,229,525 |

These are minima by height. A [separate search by length](later_pairs.md) asks when a word of a given length can first be seen twice. Its prefix cutoff can be smaller than a displayed \(B_h\).
