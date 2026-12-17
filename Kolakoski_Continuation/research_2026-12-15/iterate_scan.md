# Where the largest repeated-cut errors occur

16 December 2026 · Exact finite measurements

Use the word \(W=221121\ldots\) starting with a pair of twos. Let \(S(n)\) be the sum of its first \(n\) digits. For each \(1\le t\le25\) consider the integer
\[
                   E_t(n)=2^t S^t(n)-3^t n.
\]
The superscript on \(S\) means iteration. Dividing by \(3^t\) gives the discrepancy measured in **input sites**, so different heights can be compared. Dividing by \(2^t\) gives the discrepancy in output sites. At \(t=1\), \(E_t\) is the ordinary excess of twos over ones.

## 1. A common input limit

The [table](data/iterate_extrema.csv) records minima, maxima and the **first** positions attaining them, inclusive of zero and the indicated endpoint. Here are selected rows through \(n=2^{24}=16\,777\,216\), using the unscaled integer errors.

| \(t\) | Minimum | First position | Maximum | First position |
|---:|---:|---:|---:|---:|
| 1 | −452 | 15,135,800 | 155 | 2,222,193 |
| 2 | −3,118 | 15,169,590 | 607 | 1,618,997 |
| 3 | −10,392 | 15,305,832 | 1,827 | 1,619,007 |
| 8 | −4,347,118 | 15,340,334 | 324,137 | 1,079,415 |
| 9 | −13,852,006 | 15,136,226 | 832,635 | 1,079,415 |
| 12 | −406,065,090 | 15,136,226 | 17,436,253 | 64,211 |
| 18 | −305,369,128,818 | 15,136,226 | 12,201,096,917 | 64,211 |
| 25 | −665,229,856,973,542 | 15,136,226 | 25,555,883,240,871 | 64,211 |

The minimum first occurs at \(15\,136\,226\) at each height from 9 to 25. The maximum first occurs at \(64\,211\) at each height from 12 to 25. These are finite coincidences at a specified input limit. A further height, a longer prefix or another origin can change the witnesses. A tie at a later site never changes a first position.

One application of the scan is to compare [a lower bound for each fixed height](iterated_range.md) with actual excursions. A [conditional upper bound](two_iterations.md) would hold simultaneously for all heights if its two-step hypothesis were verified on **every translated interval**. Testing these prefixes alone cannot verify that hypothesis.

## 2. Simultaneous coverage

Use a driver of \(P=2^d\) digits and \(H\) levels of expansion. Each driver cut \(p\) gives the vector \(x_j=S^j(p)\), \(0\le j\le H\). The same last coordinate \(x_H\) is the image of \(x_{H-t}\) after \(t\) steps, for every \(t\). The scan covers all integer inputs
\[
               0\le n\le S^{H-t}(P),\qquad 1\le t\le H .
\]
This includes inputs strictly between consecutive driver images. The output contains a row at each power of two, each \(2\cdot3^m\) for \(m\ge0\), and the last input for that height, without duplicating coincidences. With \(H=25,\ d=24\) the last output is \(423\,628\,061\,234\) at every height.

[The C++ scanner](iterate_extrema.cpp) streams \(W\) from its first digit and tabulates the lengths at all heights of a single expanded digit, called a tile. The key contains the digit and the successive starting colors. At each step the digit becomes one or two copies of the current color. In the latter case the second copy inherits the higher colors after expansion of the first. The last color cannot affect total length and is restored in the exit state by a bit flip. This halves the number of table entries. The sum of all final lengths over the reduced keys at level \(i\) is checked against \(3^i\).

The serial version starts at even parity at every level. An optional [directory](word_index.md) supplies **only** starting phases for groups of \(2^{17}\) driver digits. Interleaving up to 32 such streams hides the delay in reading the large table. The code checks each entry phase against its predecessor's computed exit, starting with the prescribed phase at zero. After each shorter group it also checks every bit against the parity of the corresponding \(x_i\). No output position from the directory is used by the scan. Optional intermediate tables copy the current extrema before writing the final endpoint of a snapshot.

## 3. Certifying that skipped positions cannot win

Write \(D=E_1\). By telescoping, for \(a\le b\),
\[
 E_t(b)-E_t(a)=\sum_{r=0}^{t-1}2^r3^{t-1-r}
                         \bigl[D(S^r(b))-D(S^r(a))\bigr].
\]
Let \(P_i\) be the largest absolute imbalance of a complete \(i\)-tile, over every digit and every phase. It is computed from consecutive lengths as the largest \(\lvert 2l_{i+1}-3l_i\rvert\). For prefixes of one tile use \(B_0=1,\ B_{i+1}=B_i+P_i\). A prefix at height \(i+1\) has at most one full child before its last, possibly partial child, giving the bound inductively.

Fix \(j=H-t\). For a group of \(g\) driver digits starting at the input cut \(a=x_j\), the change in \(E_t\) to **any** interior or final cut is at most
\[
               \sum_{r=0}^{t-1}2^r3^{t-1-r}
                           \bigl[(g-1)P_{j+r}+B_{j+r}\bigr]
\]
in absolute value. Indeed the first \(r\) steps take the prefix to a prefix of \(g\) consecutive \((j+r)\)-tiles. Skip a group if its entire possible range lies in the already observed closed interval of errors and it contains no requested new checkpoint. Otherwise replay each tile with the single-tile bound. If still necessary, split it into one or two children, decrease \(j\) by one and keep \(t\) unchanged. At \(j=0\) evaluate the actual cut. This left-to-right order explains the inclusive test for ties.

There is a second test for short descents. At total height \(u=j+t\le17\) cache each tile's exact relative minimum and maximum. At \(j=0\) compare zero and the final error. For two children translate the right range by the left endpoint increment and take the extrema of the union. A one-child tile inherits its child's range. The program checks these ranges against the preceding inequalities. The cache still cannot skip a requested checkpoint.

The program requires \(H\le25,\ d\le36\) and a power-of-two group size from 64 to 1,024. It checks the 16-bit widths and signed 32-bit short ranges as it builds them. Group widths then fit in 32 unsigned bits. Absolute positions are at most \(2^{61}\), and each product in an endpoint error is less than \(2^{101}\). Errors and their bounds use signed 128-bit integers throughout.

## 4. Independent checks

At \(H=25,\ d=24\) the [Python checker](verify_iterate_extrema.py) reproduced all 1,273 endpoint images from [previously computed orbits](data/scale_orbits.csv) and checked 24 one-step ranges against the separate prefix measurements. A direct construction of the word and its cumulative sums through output \(10^7\) gave all 621 eligible records including first positions. A different decomposition at \(H=22,\ d=24\) agreed on 1,068 common records. At height 22, group sizes 64 and 128 with and without the cache gave identical tables.

The indexed replay takes a reported witness \(x\), evaluates the successive \(S(x),S^2(x),\dots\), and checks the attained value. At \(H=25,\ d=24\) it reproduced all 924 distinct pairs of height and witnessing input using 1,625 additional indexed sums. This checks attainability. Exclusion of earlier or more extreme sites outside direct replay relies on the range argument above. See [the reproduction guide](REPRODUCE.md) for commands and the smaller literal tests in the smoke suite.
