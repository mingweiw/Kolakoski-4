# Counting twos in the first hundred quadrillion digits

17 December 2026 · Exact finite computation

The classical word is \(K=122112122\ldots\). It lists its own successive run lengths. Write \(K=1W\), so \(W\) starts with 22, and let \(S(n)\) be the sum of the first \(n\) digits of \(W\). At \(n=10^{17}\) the computation gives
\[
 \begin{aligned}
       S(n)               &=150\,000\,000\,022\,520\,653,\\
       \#_2(K[0:n])       &= 50\,000\,000\,022\,520\,652,\\
       \#_1(K[0:n])       &= 49\,999\,999\,977\,479\,348 .
 \end{aligned}
\]
The share of twos in this prefix of \(K\) is exactly \(0.50000000022520652\). This is one prefix, with no conclusion about the limit or the extrema between samples.

Here are four measurements. The excess is the number of twos minus the number of ones. The [full table](data/high_samples.csv) also includes the prefix sums in each convention and the 33 digits of \(W\) beginning with the last included digit.

| Length | Digits | Excess in \(W\) | Excess in \(K\) |
|---|---:|---:|---:|
| \(2\cdot3^{34}\) | 33,354,363,399,333,138 | 22,850,198 | 22,850,196 |
| \(2^{56}\) | 72,057,594,037,927,936 | 35,675,224 | 35,675,224 |
| \(10^{17}\) | 100,000,000,000,000,000 | 45,041,306 | 45,041,304 |
| \(2\cdot3^{35}\) | 100,063,090,197,999,414 | 45,909,292 | 45,909,290 |

The excess in \(W\) is \(2S(n)-3n\). For \(K\), replace \(S(n)\) by \(S(n)-W_{n-1}+1\). The observations at depths 34 and 35 extend the endpoint column of the [prefix census](data/prefix.csv). That census also records extrema. No new extrema are asserted here.

## 1. Four passes along the cuts

Use the [height-31 lifting rule](long_index.md). Each cut gives a driver position \(t\), its image \(x=S^{31}(t)\), and the 31 entering colors of the runs carrying it to \(x\). The next pass has the cut at \(u=S(t)\) with image \(y=S(x)\). The final pairs of positions in the four passes are

| Pass | Driver | Image |
|---:|---:|---:|
| 1 | 164,207,532,949 | 47,230,434,397,822,359 |
| 2 | 246,311,269,787 | 70,845,651,614,717,477 |
| 3 | 369,466,877,997 | 106,268,477,438,019,581 |
| 4 | 554,200,289,000 | 159,402,716,181,288,305 |

Each pass has 1,113,606 cuts. The [batched expansion](lift_lanes.cpp) computes the increments from one cut to the next with a dictionary at depth 29, checking phase agreement at every join. The prefix queries use the [four-pass directory](data/word_index_four.bin) via [the reader](word_index.cpp). The [offline explorer](reading/explorer.html) can perform the same queries locally. As a control the same computation at \(2\cdot3^{33}\) reproduced the earlier excess of \(15\,085\,592\) in \(W\).

## 2. Checking the prefixes without the packed directory

For each length \(n\) save two consecutive cuts of the first or third pass, marked by \(x<n<x'\), together with the corresponding positions on the next pass. The [four records](data/high_anchors.csv) give both endpoints. Bit \(j+1\) of the phase is \(1-(S^j(t)\bmod 2)\) for \(0\le j<31\), and bit zero is clear. The pass and step columns specify the file and zero-based position of the left cut.

A [standalone replay](high_samples.cpp) reads just these four lines and their header. It shares the absolute cuts with the lifted computation. It does not assume any stored driver digits or use the packed directory.

1. Build a table for \(h\) integrations. For one digit and one entering phase list, store the output length, digit sum and exiting list. At height zero the output is the digit. To add a height, emit the initial color once or twice, and concatenate the shorter-height outputs, using the first exiting list to enter the second when necessary.
2. Generate \(W\) from its run equation starting with 22. Use the table to expand that much shorter initial string of \(W\) with all entering colors 2. The output is again \(W\). Scan blocks until all four driver intervals \([t,t')\) are reached, retaining their digits. Track the total digit sum and check \(S(t)=u\) and \(S(t')=u'\) at both ends of every interval.
3. Integrate each retained segment literally through \(31-h\) levels with the given colors. Finish the remaining \(h\) levels by the table. Starting from \(x,y\), add the lengths and sums and verify \(x',y'\) as well as every exiting color. Inside each block meeting \([n-1,n+32)\) expand the block literally. Compare the window and the exact sum through \(n\), then check the adjustment for \(K\).

The two replays with \(h=20,21\) agree. In the \(10^{17}\) example the driver goes from \(347\,672\,975\,978\) up to \(347\,673\,086\,543\) exclusive. Its 31-fold image has \(31\,805\,363\,260\) digits. The mark is \(29\,859\,885\,609\) positions from the left cut. Only the few blocks meeting the requested window need their final digits written out in the last step.

The [Python check](verify_high_samples.py) compares the retained cuts with the raw passes when available. It also supports a separate check of all four queries in both index conventions. The [replay instructions](REPRODUCE.md#four-prefixes-near-the-end-of-the-new-passes) separate the short arithmetic and local replays from the much longer computation of the absolute cuts.
