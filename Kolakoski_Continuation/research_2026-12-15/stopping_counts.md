# Counting repeated stopping prefixes at the same site

18 December 2026 · Exact finite computations

Take \(W=221121\ldots\), \(D_N=2\cdot3^N\) and use the [two forward observations](stopping_test.md) at sites \(0\le x<D_N\). The strings used for comparison can continue past the cutoff. Throughout this note the code \(V\) at depth \(N\) means \(V_{N+1}\). The three observations are

| Rule | Information used |
|---|---|
| \(U\) | The digit and the first \(N\) ancestral run positions |
| \(C\) | The shortest prefix of height \(N\) ending with a single terminal letter |
| \(V\) | The shortest prefix of height \(N+1\) |

The \(U\) figures in [the earlier census](censuses.md) count addresses. Here the global counts for \(C,V\) use only equality of strings with their lengths determined by the stopping rule. We also measure global and half-depth repetitions **jointly** for each rule.

## 1. Global results

At depth 28 the sample has 45,753,584,909,922 starts. Multiplicity always includes the mark itself. The mean at a uniform site is \(\sum_w n_w^2/D_N\), with \(n_w\) the count of the word.

| Depth | Rule | Distinct words seen | Starts with no other copy | Mean | Maximum |
|---:|---|---:|---:|---:|---:|
| 24 | C | 357,116,872,966 | 207,872,341,728 | 1.999595699 | 10 |
| 24 | V | 435,059,989,158 | 328,404,805,612 | 1.555141911 | 9 |
| 25 | C | 1,071,176,772,724 | 623,460,908,118 | 2.000024447 | 10 |
| 25 | V | 1,304,902,470,949 | 984,799,524,167 | 1.555641135 | 9 |
| 26 | C | 3,213,517,139,983 | 1,870,154,931,852 | 1.999993374 | 11 |
| 26 | V | 3,914,746,733,976 | 2,954,335,529,812 | 1.555563880 | 10 |
| 27 | C | 9,639,919,503,059 | 5,609,203,341,443 | 2.000064818 | 11 |
| 27 | V | 11,743,114,285,827 | 8,860,663,675,165 | 1.555698122 | 10 |
| 28 | C | 28,923,346,231,877 | 16,833,682,657,706 | 1.999831733 | 11 |
| 28 | V | 35,233,776,992,202 | 26,589,944,555,628 | 1.555467596 | 9 |

For comparison, in \(D_N\) **independent** draws from the canonical distribution, the expected mean multiplicity is \(1+(1-1/D_N)\) for \(C\) and \(1+(5/9)(1-1/D_N)\) for \(V\). Each \(C\) cell of mass \(1/D_N\) gives two \(V\) cells in the ratio \(1:2\). The comparisons follow by summing the squared probabilities. The empirical means in the table are close to those expectations. Overlapping strings, long forced extensions and the deterministic choice of \(W\) give no independence justification for turning this into a limiting estimate.

The [global table](data/stopping_counts.csv) gives the full histogram for each depth starting at zero. Kind 2 is \(C\). Kinds 0 and 1 are disjoint classes of \(V\), according as the last pair before the final differentiation is equal or different. Their histograms must be **added** to give the \(V\) counts. Each histogram counts words starting with bin zero. The column "pairs" includes the diagonal. These histograms also give an [exact log-loss comparison](split_information.md) with independent draws.

## 2. A simultaneous observation

Use the same \(x\) for the full-prefix count \(g\) at depth \(N\) and the count \(m\) at depth \(k=\lfloor N/2\rfloor\) within the aligned \(D_k\)-block containing \(x\). The [joint table](data/joint_stops.csv) counts **sites** in each nonempty \((g,m)\) cell. Here are results at \(N=20\), \(k=10\), with 6,973,568,802 starts. Both the original and relaxed thresholds give \(m\le3\) here.

| Rule | \(m\le3\) | \(g=1,\ m\le3\) | \(g=m=1\) |
|---|---:|---:|---:|
| U | 6,414,385,090 | 2,357,053,971 | 942,684,483 |
| C | 6,412,962,539 | 2,355,325,838 | 941,546,955 |
| V | 6,822,461,889 | 3,953,659,488 | 2,348,374,271 |

At \(N=23,k=11\) the original threshold is 3 and the relaxed one is 4. Among \(188,286,357,654\) starts, the difference is measurable even when requiring a unique global occurrence in every case.

| Rule | \(g=1,\ m\le3\) | \(g=1,\ m\le4\) | \(g=m=1\) |
|---|---:|---:|---:|
| U | 63,707,634,504 | 67,954,296,545 | 25,475,310,181 |
| C | 63,698,579,852 | 67,949,546,825 | 25,470,558,415 |
| V | 107,124,172,820 | 109,130,269,983 | 63,633,161,158 |

At \(N=27,k=13\), the thresholds become 4 and 5. The [joint table](data/joint_stops.csv) includes all \(15,251,194,969,974\) starts for each rule at this depth.

| Rule | \(g=1,\ m\le4\) | \(g=1,\ m\le5\) | \(g=m=1\) |
|---|---:|---:|---:|
| U | 5,503,007,055,597 | 5,588,743,616,911 | 2,064,029,917,272 |
| C | 5,502,853,756,007 | 5,588,710,320,838 | 2,063,771,299,773 |
| V | 8,830,917,914,241 | 8,856,868,351,113 | 5,150,357,500,182 |

For the ergodicity part of [the test](stopping_test.md), the column for a unique global occurrence and the allowed local count is especially useful. Even a positive upper limit of its fraction would suffice. A bound at the final measured depth alone does not imply this. The transfer to the prescribed word then also requires control of the global upper tail.

## 3. The two counting algorithms

For \(C,V\) follow the shifted cuts \(P(i)=S(i)-1\), \(S(i)=\sum_{j<i}W_j\). A shifted tile of level one starting at \(P(i)\) consists of the opposite of the run color at \(S(i)\), then \(W_i-1\) copies of the run color. Thus one can tabulate small expansions as in an ordinary tile table, changing only the first child. An input key at \(i\) contains the digit minus one in its lowest bit, then the entering colors minus one at \(i,P(i),\ldots,P^{N-1}(i)\). These colors determine the ordinary colors and conversely by the [change of cut](shifted_clocks.md#4-exact-invariance-under-one-site-changes-of-cut). At a fixed offset the shifted key specifies \(C\) bijectively. Add whether \(W_{i+1}\) differs from \(W_i\) for \(V\), by the [address proof](height_address.md).

The [global scanner](stopping_counts.cpp) counts complete shifted tiles of each key by the two next-letter possibilities. Each copy contributes to every offset. At the origin \(P^N(1)=1\). Start the traversal there with all entering colors 1. The preceding shifted tile contributes its **last offset only**, for the unique seed-2 key with outgoing phase zero. Its next digit is 2. A final partial tile contributes an initial segment of offsets. This cannot intersect a last-offset correction for that same key. The scanner can take a smaller table height and process several upper integrations separately. The [checker](verify_stopping_counts.py) reconstructs the initial colors via the forced left strip and can verify the final positions via the [prefix sum index](long_index.md).

The [joint scanner](joint_stops.cpp) implements a second decoder, with a table for each of the upper and lower parts of the expansion. The initial shifted key uses the forced left strip. In the first pass count complete global copies. During the second pass a global count is already known within each global tile except for the initial and final corrections. The cut at level \(N\) is also a cut at level \(k\), so the local tokens in this pass are consecutive \(k\)-tiles. Inside each block count its complete local tiles and record at most two clipped fragments, a suffix and a prefix. These fragments increase the local count of another token only at the offsets they cover and only for its own key. Split at both fragments' endpoints to account for overlap. Splitting a token because its **global** multiplicity changes does not count an extra local copy. This procedure never needs to store \(D_N\) individual observations.

The [joint checker](verify_joint_stops.py) sums the rows in both directions, comparing with the separately generated global counts for all three rules and with the earlier aligned counts for \(U\). In extended mode it reconstructs every joint cell through depth 9 from the literal digits. It recognizes \(C,V\) with the streaming predictor and finds \(U\) by binary searches among ordinary run boundaries. The check uses the physical block grid, including the prefix origin. The [replay guide](REPRODUCE.md#joint-counts-of-stopping-prefixes) gives the commands.
