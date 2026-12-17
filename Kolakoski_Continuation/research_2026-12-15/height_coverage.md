# When every smooth word of a given height has appeared

17 December 2026 · Finite results and counting argument

Take \(K=122112122\ldots\), \(W=22112122\ldots\), with \(K=1W\). For a nonempty smooth word its height \(h\) is the number of trimmed run derivatives required to first reach the empty word or a single digit. In taking a derivative we remove a run of length one at either end and keep the internal lengths and any length-two end runs. A singleton has height zero.

**Result.** All **473,021,714,048,192,374,456** words of height 31 occur in the first **31,518,785,096,463,761** digits of \(K\). At the preceding prefix exactly **414,497** are still absent. This holds for words of every length at that height. The last finishing point for \(W\) is one digit earlier.

| Height | Distinct words | First complete prefix of \(K\) | Tied at last finish |
|---:|---:|---:|---:|
| 5 | 4,914 | 1,441 | 8 |
| 10 | 9,066,072 | 967,253 | 80 |
| 15 | 16,729,418,602 | 319,465,845 | 606 |
| 20 | 30,870,483,097,006 | 97,374,191,173 | 2,954 |
| 25 | 56,964,723,645,381,304 | 29,053,720,715,413 | 11,306 |
| 28 | 5,190,910,442,217,897,972 | 898,553,616,828,465 | 91,127 |
| 29 | 23,359,096,990,008,057,152 | 3,102,992,156,485,591 | 76,264 |
| 30 | 105,115,936,455,108,161,986 | 9,713,536,616,177,696 | 204,304 |
| 31 | 473,021,714,048,192,374,456 | 31,518,785,096,463,761 | 414,497 |

The [full count table](data/height_counts.csv) has one row per height. The [coverage table](data/height_coverage.csv) has two rows per positive height. All earlier heights have finished before the height-31 endpoint. This computation does not establish occurrence at every height.

## 1. What the last words look like

All the tied words end at the same position, so they are nested suffixes of the longest. At height 31 their lengths are exactly **1,210,704 through 1,625,200**. The common code has terminal 2 and phase 460,371,282 in the shifted convention of [the first-arrival computation](appearance.md). The underlying cut in \(W\) is at 31,518,785,095,396,135, from zero-based driver position 109,582,353,884. The longest word begins 557,575 sites before this cut. In \(K\) its zero-based start is 31,518,785,094,838,561. Its SHA-256 over ASCII digits with no newline is

~~~text
8b63a6c1a66b969e9d01021699edeb80bf3da7cd1f2f8883431359a0d72c8a3d
~~~

The [offline explorer](reading/explorer.html) offers the full block under **Last height-31 arrival**. To query with the [C++ reader](word_index.md) in the research directory, use

~~~sh
build/word_index --k digits 31518785094838561 1625200 | tr -d '\n' | sha256sum
~~~

The same cut gives the [last million-digit arrival](appearance.md#5-one-million-digits). The one-million-digit first complete prefix ends **210,704** sites earlier. Fixing the height and fixing the length give different stopping rules.

## 2. Counting without listing all the words

Use \(B_j,C_j\) for the two padded length trees of [the height count](height_moments.md). The histograms of their lengths suffice to count by height and length. At length \(n\), sum the hinges \((n-1-u)_+\) over each histogram, including multiplicities. Denote the results in order for \(B_{h-1},C_{h-1},B_h,C_h\) by \(u,v,w,z\), with the single empty word for \(B_0\). The numbers ending in the empty word and in a singleton are respectively
\[
                         2u-2v+w,\qquad 2u+v-4w+z .
\]
These are the [fixed-length identities](renyi.md). Increasing \(n\) by one increases each hinge sum by the corresponding cumulative histogram count. Summing the answers and independently using the second-moment identities (6) in [the height proof](height_moments.md#3-exact-unweighted-counts) gives the same two integers.

At height 31 the lengths range from 667,954 to 1,694,147. The two counts are 68,883,336,251,087,302,840 and 404,138,377,797,105,071,616. The final two columns in the count table bound
\[
                     3^{-h}\sum_{H(v)=h}\frac{2^{-e(v)}}{|v|}
\]
in units of \(10^{-24}\), where \(e(v)\) is the terminal length. At height 31 the value lies between 0.40546625741232216851 and 0.40546625741232216955. This one value gives no bound on its limiting difference from \(\log(3/2)\).

## 3. Counting missing words and ties

For each height use reference prefix length \(D_{h+2}=2\cdot 3^{h+2}\). At low heights through 12 enumerate every code. For higher heights the [interior and edge checks](coverage.md) find every code still incomplete at the reference point. In these scans there is at least one such code at every height from 13 through 31. Codes not kept because they were already complete at the reference point cannot produce the last finish. Reuse the first compatible cuts of the [appearance search](appearance.md#2-omitting-most-of-the-codes-before-searching), which includes all omitted codes as well as additional short ones. The verifier checks the two conventions separately.

Within a code let \(m\) be shortest length, \(g\) its shortest left margin and \(A,B\) its available extra margins. For a compatible cut \(z\) in \(W\), a choice \(0\le x\le A,\ 0\le y\le B\) gives the interval
\[
           [z+\sigma-g-x,\ z+\sigma-g+m+y),\qquad
                     \sigma=0\text{ in }W,\quad \sigma=1\text{ in }K.
\]
So the choices covered inside the reference prefix are unions of rectangles. Counting the complementary rectangles gives the two missing columns by terminal type. For example at height 31 the reference point in \(K\) still misses 49,964,744,461,396,107 words.

For the last finish, take the first compatible cut permitting \(x=A\). All earlier cuts together permit \(x=0,\ldots,x_0-1\) for some \(x_0\), possibly zero. At the chosen cut precisely \(A+1-x_0\) choices of \(x\) have their first admissible cut. For each of those choices the latest end is reached at \(y=B\). Other choices of \(x\) in this code already finished earlier, since their first cuts are smaller. This gives both the time and the tie count in the code. Keep the largest time over codes, sum ties at that time, and reconstruct a longest witness using both maximal margins. At height 31 a single code accounts for the full tie count.

In the table, **driver** is the number of top letters needed to encounter every seed and phase, and **driver_key** is the last such key in scan order. The remaining fields after the tie count describe the longest selected last word and its cut, including its zero-based driver ordinal, the physical cut in \(W\), and its left margin. Because a missing singleton code at high heights has no earlier occurrence and all others have an interior or early occurrence, it suffices to use the retained list there for this driver maximum as well.

## 4. Cross-checks

The [height verifier](verify_heights.py) checks 64,826 small word and marked-ancestor codes and enumerates all 6,316 smooth words through height five directly, comparing lengths, both terminal counts, both words' missing counts, last finishes and ties. The [index verifier](verify_index.py) with a compiled reader in extended mode reads all 62 selected positive-height witnesses in the actual sequences, checks their complete hashes, and tests the outer limits. The larger count uses compressed histograms and complete first-hit scans. The [replay guide](REPRODUCE.md) distinguishes rebuilding the scans from checking their tables.
