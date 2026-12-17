# Full-prefix address counts and the new local test

**Checkpoint of 14 December 2026.** For the strongest word-frequency result, start with [the half-depth theorem](Half_Depth.md) and [the aligned half-depth calculation](halfdepth/halfdepth.md). For the direct digit argument, see [the two-entropy inequality](Two_Entropies.md) and then [the simultaneous repetition theorem](Simultaneous_Repetition.md). The first gives explicit constants for a single pair of heights. The second permits different shorter heights at different sites. An independent note on [canonical return probabilities](canonical_occupancy.md) repairs a possible first-hit error in another approach. It retains a correction for the ratio of two occupancy probabilities.

## What the computation tests

Use the exact address of each site through $N$ ancestral steps, in the first $D_N=2\cdot3^N$ sites of $W=221121\ldots$. Let $n_z$ denote its count for address $z$. Write $H_m$ for the number of possible addresses occurring exactly $m$ times, including absent addresses in $H_0$. The law of multiplicity at a uniform **site** gives mass $mH_m/D_N$ to $m$. In particular the mean, including the marked occurrence itself, and mean logarithm are
$$
 \Gamma_N=\frac{\sum_m m^2 H_m}{D_N},\qquad
 g_N=\frac{\sum_{m\ge1} m H_m\log m}{D_N}.
$$
Here the address height equals the prefix parameter. The smallest global ratio at other depths was not used.

| $N$ | Sites | Different addresses | $\Gamma_N$ | $g_N$ | Largest multiplicity |
|---:|---:|---:|---:|---:|---:|
| 10 | 118,098 | 74,905 | 1.930227 | 0.556348 | 6 |
| 16 | 86,093,442 | 54,662,808 | 1.988229 | 0.568084 | 8 |
| 20 | 6,973,568,802 | 4,404,162,170 | 2.003645 | 0.574713 | 9 |
| 23 | 188,286,357,654 | 119,034,484,463 | 1.999403 | 0.573191 | 10 |
| 24 | 564,859,072,962 | 357,134,366,164 | 1.999542 | 0.573173 | 10 |
| 25 | 1,694,577,218,886 | 1,071,168,877,450 | 2.000066 | 0.573432 | 10 |
| 26 | 5,083,731,656,658 | 3,213,498,808,302 | 2.000006 | 0.573409 | 11 |
| 27 | 15,251,194,969,974 | 9,639,828,927,084 | 2.000109 | 0.573475 | 11 |

At the last height the exact sum of squared multiplicities is **30,504,050,887,130**. Thus $\Gamma_{27}=2.00010890603558$ to the displayed precision. A site belongs to a class of size one with probability about 0.367787. The fraction belonging to classes of size at least eight is about 0.00008359. All bins for all 27 heights are in global_counts.csv.

A uniform bound on $\Gamma_N$ at unbounded heights would imply tight global multiplicity by Markov's inequality, if the bound holds for every sufficiently large $N$. The observed proximity of the mean to two provides no proof of this. The second condition concerns **shorter addresses in local intervals** at heights tending to infinity. The [separate window calculation](local_notes.md) tests local counts on the same prefix at several finite heights. Even at $N=27$ the upper short height $2\lfloor N/9\rfloor$ in the theorem is just six. The largest physical position by itself can be a misleading measure of progress on the proof.

## What is counted exactly

An oriented tile has a seed and an $N$-bit entering phase. All its offsets are different addresses. Every complete copy increments the multiplicity of every offset by one, and different types have disjoint addresses. Starting at a common left boundary permits only one incomplete tile, at the right end. If that tile contributes $u$ sites and its type already occurred completely $m$ times, move $u$ offsets from $H_m$ to $H_{m+1}$. This correction includes the possibility $m=0$.

The phase is stored with the first expansion in its low bit and 1 representing color 2. A table of length and next phase is constructed recursively for each digit and phase. The original driver digits are generated using the actual alternating run lengths. At depth 27 the traversal processed 268,438,320 complete driver letters and the first 15,806 sites of the next tile. A separate ordinary enumeration that materialized each physical position at this height would be much larger.

The arithmetic checks include $\sum H_m=\sum m H_m=D_N$, explicit counter guards and an exact collision numerator. The Python code independently generates the word and parent maps, reads each site's trits, and checks every histogram bin through $N=12$. It also compares the number of complete driver letters, the end cut and the full distinct count with the 24 earlier rows of tiles.csv from the previous Bounds and Moments archive. The last three heights have arithmetic checks and the recursive counting proof. They have no independent site-by-site rerun.

## Reproducing the calculation

Use a 64-bit Linux host with a C++17 compiler and Python 3. The largest table during construction needs a little over 3 GiB including the previous table. Allow additional space for the driver and other arrays. Leave assertions on.

~~~sh
g++ -O3 -std=c++17 entropy_counts.cpp -o entropy_counts
./entropy_counts 27 > replay.csv
cmp replay.csv global_counts.csv
python3 verify_counts.py
~~~

The powers, counts, full and partial lengths and histogram columns are integers. The columns Gamma, g and geometric_mean use floating point, so a different math library can change a final displayed digit. The final column lists $H_0,H_1,\ldots,H_{\max}$ separated by spaces. The earlier tile data are included to make the comparison reproducible.

