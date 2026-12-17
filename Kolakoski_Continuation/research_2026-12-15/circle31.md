# Adding the odd circle to the depth-33 sample

17 December 2026 · Exact finite calculation

Keep the [round-24 circle](circle30.md), but now give the classical word a prefix of
\[
                     D_{33}=11{,}118{,}121{,}133{,}111{,}046
\]
digits. At this length the classical prefix alone contains every smooth word through height 30. At height 31 exactly 26,799 families are **still missing after adding the circle**. They represent 2,531,785,504,176,061 distinct smooth words.

The [first missing word](data/missing_668429.txt.gz) has length **668,429**. It is also the unique first omission of the classical sample alone. The circle does recover most omissions at length one million.

| Length | Distinct smooth words | Absent from prefix | Restored by circle | Still absent |
|---:|---:|---:|---:|---:|
| 668,429 | 305,941,130,965,842 | 1 | 0 | 1 |
| 1,000,000 | 912,143,297,883,050 | 76,586,305,405 | 72,701,983,652 | 3,884,321,753 |
| 1,001,871 | 916,161,239,788,458 | 77,400,455,921 | 73,474,908,614 | 3,925,547,307 |

All statements apply separately to ordinary prefixes of \(K=122112122\ldots\) and \(W\), with \(K=1W\). Only the periodic sample uses wrap-around. The [shortest supplement](circle_supplement.md) gives a different comparison at each length.

## 1. Restrict the circle questions to a known list

In the [classical search](coverage.md) at height 31 every exposed key occurred in the interior. Each family missing a singleton key is omitted in full. A family with empty terminal is omitted precisely if both keys at its phase are absent. This gives 530,723 singleton and 20 empty-terminal families. They are the only possible joint omissions of this height. Test all their keys on the circle. For use in determining first arrivals also include the classical [short-code requests](appearance.md) and the keys for a separate search of the short end of the length range below.

The resulting [list](data/circle31_targets.csv.gz) covers 3,106,783 distinct keys. Among the requested keys, 168,083 have no visit. This is a selected list, so that number does not count all the keys absent from the circle. The [intersection](data/circle31_shared.csv.gz) has 13,282 families ending at digit 1 and 13,517 ending at digit 2. None ends at the empty word. For each of the first two types use the rectangle size \((A+1)(B+1)\) from [the cut lemma](coverage.md). For the counts at a specified length \(n\), use
\[
              \max(0,\min(A,n-m)-\max(0,n-m-B)+1).
\]
The [profile](data/circle31_profile.csv) also gives the omitted canonical mass. Each remaining word has mass \(1/(2\cdot 3^{31})\). No word of height above 31 has length at most 1,001,871.

The first family has phase 212,453,096 and terminal 2. The first start of its shortest word is 11,158,632,068,781,771 in \(W\) or one later in \(K\), with indices starting at zero. The [checker](verify_circle31.py) verifies the omission sets against the original classical tables and can query the literal copies in the digit index.

## 2. Odd-height traversal of the circle

Write \(I\) for alternating integration starting with digit 1. At height \(H=2r+1\) under \(w_j\), the driving circle is \(2^r\) copies of
\[
                v=I(w_{j-r-1}w_{j-r-1}),\qquad I(v)=w_{j-r}.
\]
This follows by undoing the [two-step construction](odd_circles.md). For \(j=24,\ r=15\), each copy of \(v\) has 389,866 digits and there are 12,775,129,088 driver positions. Each copy has even length. At offset \(a\) in a copy the first integration emits one or two copies of the digit \(1+(a\bmod 2)\). Their number is the current driver digit \(d\). Let \(z\) be the packed phase for the remaining 30 steps, with bit zero vacant. Before emitting these copies the requested key is
\[
                      2z+2(a\bmod2)+(d-1).
\]
Advance \(z\) through the \(d\) letters by the one-letter phase permutation.

The [compiled traversal](circle_targets.cpp) computes boundaries for the remaining even depths \(2,4,\ldots,2r\) in succession. At depth \(2t\), the previous pass gives the low \(2t-2\) phase bits of each starting boundary in the first \(2^{t-1}\) copies. Temporarily set both new bits to zero. The net change of these bits is independent of their initial values. Indeed the exit color at each level differs by the parity of the length entering that level. The final entering color cannot affect either length, and the preceding color cannot affect the length of the word it emits. Thus each new bit undergoes a fixed flip or no flip. Combine the measured changes by cumulative exclusive-or to recover the actual entering lists.

At each pass the program checks every previous boundary and that the first half changes just the two new bits, both of them. Consequently the second half has the same sequence with those two bits flipped together, and the final phase is again zero. At the last pass a bitmap on the lower key bits identifies all possible hits independently of the two missing bits. Correct the two bits at each hit using its copy number, test both halves, then record multiplicity and least driver index for each full requested key. A backwards version starts at the opposite cut and uses the inverse permutation, obtained by exchanging all entering and leaving colors under reversal.

## 3. A check at the shortest lengths

The [short representative search](short_minima.cpp) enumerates every family of minimum length at most 671,499, starting from the trimmed **interior** of the shortest possible word. The [singleton histogram](data/single_levels.csv) excludes a terminal 1 here, since its minimum is \(747{,}981+2\). For an empty terminal the first word is an opposite pair ending in the first entering color. For terminal 2 it is two copies of that color. Thus both interiors are initially empty. Keep four records, one for each choice of terminal and first color.

Use digit bits 0 and 1. Write \(u\) for the interior, \(a\) for the actual first bit before removing the endpoints, and \(g\) for the current gap between the left edge and the anchor. For the next integration let \(f\) be the bit of the first core run. The new interior has first bit \(f\), the alternating integral of \(u\) begun with \(1-f\), and a final bit equal to \(f\) flipped if \(|u|+1\) is odd. This is because either a compulsory guard or a duplicate is removed at each end. Thus it is independent of the two exterior digits. Append the color bit \(f\) flipped when \(g\) is odd to each phase. The new first bit of the full word is \(f\) flipped if \(a=0\). The new gap is
\[
           g'=\begin{cases}
                1-a,&g=0,\\
                2+\sum_{i=0}^{g-2}(1+u_i),&g>0 .
              \end{cases}
\]
In the second case the full first run plus its compulsory guard, if any, has length two. These relations track all four records on the same interior path.

For pruning, an interior of length \(l\) has its next length at least
\[
             2+\frac{(3Q-1)l-e}{2Q}.
\]
Apply both [digit bounds](smooth_bound.md) with \((Q,e)=(240,23971)\) and \((8192,25151710)\), propagating the final upper limit on \(l\) backwards. This never eliminates a qualifying path. Counting the two orientations for each new interior, the [audit](verify_minima31.py) found 1,717,584 distinct families in the [stored results](data/minima31.csv.gz). At each minimum \(m\), each terminal separately gives twice the count at \(m-2\) in row 29 of the complete strong-word histogram, as required by the [independent identity](appearance.md). The 7,552 families with \(m<668{,}429\) agree with the earlier labels including their left gaps.
