# The shortest classical supplement to a fixed circle

17 December 2026 · Exact finite calculation

Suppose the [round-24 circle](odd_circles.md) is already available. How long a prefix of the classical word must we add to exhibit every smooth word of length \(n\)? A word must lie entirely on the periodic circle or entirely within the ordinary prefix. No window is allowed to run between samples. We count only the length of the added prefix.

**Answer through 1,001,871.** For \(1\le n<445{,}686\) no supplement is needed. For larger \(n\) in the tested range, find the row of the [27-interval table](data/supplement_all.csv) containing \(n\). If the entry for the shifted word \(W\) is \(u\), the least lengths are
\[
                 C_W(n)=n+u,\qquad C_K(n)=n+u+1
                 \qquad(K=1W).
\]
For example, at length 500,000 it suffices to add 4,057,861,563,004,332 digits of \(K\). The table gives sharp lower bounds as well as constructions.

| Length interval | \(u\) for \(W\) |
|---:|---:|
| 445,686–446,512 | 704,381,275,212,667 |
| 464,421–476,492 | 3,781,220,765,311,765 |
| 495,135–510,260 | 4,057,861,562,504,331 |
| 538,147–668,246 | 5,336,585,621,910,520 |
| 668,247–668,428 | 6,641,577,264,491,295 |
| 668,429–669,479 | 11,158,632,068,781,771 |
| 669,480–669,975 | 11,486,636,466,809,773 |
| 701,481–1,001,871 | 31,518,785,095,253,056 |

These are selected rows. In the full table the two endpoints in each row are inclusive. Comparing with the [classical prefix alone](appearance.md), the circle shortens the required prefix for 254,994 lengths **within the range 445,686–1,001,871**. The largest saving is 5,358,042,530,727,725 digits for \(669{,}779\le n\le669{,}975\). On the last interval in the display there is no saving. For example at length one million the circle supplies many words [missing at a particular cutoff](circle31.md), yet the last required word still arrives at the same time. See the [comparison by interval](data/supplement_gains.csv).

## 1. Why the last first start determines the answer

Let \(F_X(v)\) be the zero-based first start of \(v\) in \(X\). When there is any missing word on the circle, \(C_X(n)-n\) is the maximum of \(F_X(v)\) over all smooth \(n\)-letter words absent there. This maximum cannot decrease. Indeed each such \(v\) has a smooth right extension of every longer length, also absent on the circle, and no such extension can start earlier. Hence the maximum may equivalently be taken over all lengths up to \(n\).

At height 30, all the keys at driver ordinals 0, 1 and 2 occur on the circle. For any absent family the first compatible driver ordinal \(t\) therefore gives room for the whole family on its left. Write \(z=S^{30}(t)\) for the physical anchor, \(m\) for the shortest length and \(g\) for the corresponding left gap. The largest first start in the family in \(W\) is \(z-g\), attained at \(m\). Adding a left extension decreases that start and adding a right extension leaves it unchanged. Each first start in \(K\) is greater by one. For an empty terminal take the earlier of the two compatible first cuts. Thus only the pairs \((m,z-g)\) can contribute a new maximum.

## 2. Reducing the number of exact position queries

The [first-cut scan](first_supplement.cpp) asks for all keys missing on the circle at height 30. In the [ordinal list](data/supplement_first.csv.gz) the sentinel 19,327,348,979 marks the 34 keys still absent from the interior at \(D_{32}\). Their first hits come from the [classical search](data/first_hits.csv.gz). The two sets of observations agree on the common earlier hits.

Of the families absent on the circle, 235,522 have \(m\le667{,}953\), and 6,364 have \(m<464{,}421\). We need physical images only for **19 candidates**. In increasing order of \(m\), keep the largest ordinal seen. Reject the current item if this running maximum is at least 204 ahead of its ordinal. For a separation \(d\ge2\) of driver cuts, each run integration gives length at least \((4d-2)/3\), since every three consecutive digits contain a 2. Iterating gives the lower bound \(2+(d-2)(4/3)^{30}\). At \(d=204\) this exceeds the largest possible gap, bounded by 1,129,408. The earlier candidate must therefore give the larger start, even after choosing the least favorable gaps. The bound also works within a tie of minimum lengths.

The [verifier](verify_supplement.py) reconstructs and differentiates the 19 shortest words and can check their [positions and digits](data/supplement_candidates.csv) in the index. Taking successive strict maxima gives the [first 17 rows](data/supplement_steps.csv) up to length 667,953. The last starts above 464,420 in this range also follow just from [the common omissions](circle30.md).

## 3. Adding one more height

For height 31 below 668,429 the [short-class search](circle31.md) gives all 7,552 candidates before testing absence. Exactly 202 families require attention. Their 210 keys avoid the first three driver ordinals. The same start rule now adds the record at 668,247 and no other. From 668,429 onward a word is missing from **both** samples at the classical reference length \(D_{33}\). Every word occurring by that cutoff, of any height and of length at least 668,429, has first start at most \(D_{33}-668{,}429\). The first word missing jointly gives a strictly larger record. All subsequent records in the range are therefore determined by the 26,799 common families alone. They give [nine more rows](data/circle31_steps.csv). The [final check](verify_supplement31.py) joins all the rows, compares to the classical table and verifies the length profiles using both diagonal counts and second differences.

## 4. If the target is an entire height

To cover the whole family the necessary prefix endpoint in \(W\) is \(z-g+m+B\), with \(B\) the largest right extension. The left extension cancels out. Maximizing over all families missed by the circle gives these exact lengths.

| All smooth words through height | Prefix of \(W\) required | Prefix of \(K\) required |
|---:|---:|---:|
| 29 | 0 | 0 |
| 30 | 5,336,585,622,706,930 | 5,336,585,622,706,931 |
| 31 | 31,518,785,096,463,760 | 31,518,785,096,463,761 |

The [height-30 maximum](data/circle30_last.csv) is attained by phase 1,421,848,636 and terminal 2. The [height-31 maximum](data/circle31_last.csv) is attained by phase 460,371,282 and terminal 2. In each case the maximum exceeds the corresponding reference cutoff, so it suffices to scan the families absent from both samples. At height 31 the answer agrees exactly with the [classical threshold](height_coverage.md).
