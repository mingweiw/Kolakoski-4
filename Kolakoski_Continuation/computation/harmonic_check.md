# A finite check of length-weighted address credit

For the classical word beginning 221121, the calculation covers all aligned blocks at every height through 20 in the first **6,973,568,802 sites**. At height 14 and each higher tested height, every block receives full credit. This is finite evidence only. The apparent growth of the harmonic sum cannot by itself prove divergence.

Let \(D_H=2\cdot3^H\). Each aligned block \(B\) of that size has address counts \(n_z\), where \(z\) records the digit and \(H\) successive ancestral trits. Write \(L_H(z)\) for the full length of the containing tile, including any portion outside the block. The two block statistics are
\[
 C_H(B)=D_H^{-1}\sum_z\min\{n_z, H\sqrt{(3/2)^H/L_H(z)}\},
 \qquad b_H(B)=D_H^{-1}\sum_{i\in B}(2W_i-3)/3.
\]
The cap is real and receives no rounding. For each \(1\le N\le20\) the site statistic in the first \(D_N\) positions is \(\sum_{H=1}^{N}C_H(B_H(x))/H\), with the block containing the sampled site used at each height.

| N | Minimum | 1st percentile | Median | Mean | Maximum |
|---:|---:|---:|---:|---:|---:|
| 10 | 2.338434 | 2.366212 | 2.677216 | 2.675456 | 2.839652 |
| 16 | 2.776115 | 2.817973 | 3.128977 | 3.127796 | 3.291413 |
| 18 | 2.888968 | 2.932352 | 3.243356 | 3.242200 | 3.405792 |
| 19 | 2.941600 | 2.984983 | 3.295988 | 3.294828 | 3.458423 |
| 20 | 2.991545 | 3.034983 | 3.345988 | 3.344831 | 3.508423 |

In harmonic_sites.csv the percentile is the smallest value whose cumulative site mass reaches the indicated fraction. The last column gives \(\sum_{H\le N} E[C_Hb_H^2]/H\), which is 0.0027086854267702 for \(N=20\). The separate table harmonic_heights.csv gives the minimum and mean credit, bias moments and credit-weighted bias moments for each of the 210 pairs \((N,H)\). All blocks at one height have equal length, so the site and block averages there coincide.

## Computation and checks

Run the following from the directory containing the sources. The program writes both CSVs in that directory. The largest run used about 1.72 GiB of memory. A smaller argument from 3 through 20 reduces the prefix size, and the verification argument should not exceed that maximum.

~~~sh
g++ -O3 -march=native -fopenmp -std=c++17 coverage.cpp -o coverage
./coverage 20
python3 verify.py 12
~~~

The C++ calculation generates the literal word in a bit array. At heights 1 to 3 it expands driver digits with the actual phases, keeps each leaf's trits and enclosing lengths, and caches repeated inputs to the 54-site calculation. At higher levels it enumerates tile types by seed and entering phases. Each type and offset corresponds to a unique address. Multiplicity from complete copies of one type is constant over all its offsets. A clipped first or last copy increments the counts only on its own suffix or prefix. When the two ends have the same type and overlap in offset space, the intersection receives both increments. The signed sum on each clipped segment comes directly from the packed word. The site distribution is computed by grouping the repeated lower blocks with equal contributions from their larger enclosing blocks.

The independent Python calculation generates the run starts \(S(i)\) and the actual parent of every site, reads the trits upward, and finds the full tile lengths from \(S^{\circ H}(j+1)-S^{\circ H}(j)\) at the ancestor \(j\). It counts addresses separately in each block. Through \(N=12\) all 870 scalar checks of both tables agreed within \(5\cdot10^{-14}\). At every tested pair through \(N=20\) the mean signed bias recovers the earlier integer prefix discrepancy from the Bounds and Moments tile calculation. That last comparison tests the signed sums independently of the address caps. Counts and tile boundaries are integer calculations. Square roots, weights and final summaries use floating point.
