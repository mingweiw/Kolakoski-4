# Counts in the fixed word and the canonical address space

15–16 December 2026

Use \(W=221121\ldots\), the two-start fixed word. All site and driver indices start at zero. A prefix endpoint \(n\) counts sites in \([0,n)\), so its value is also the positive length used for a discrepancy or a balanced prefix. The one-start word is \(K=1W\). Put \(D_N=2\cdot3^N\) and \(k=\lfloor N/2\rfloor\).

## Three experiments

The first two experiments extend [the global count](../entropy/README.md) and [the half-depth scan](../entropy/halfdepth/halfdepth.md). The third compares the two sampling laws in [the tile recurrence test](../background/recurrences.md). For each \(N\), take all \(D_N\) possible full marked addresses once. Such an address is the raw letter and \(N\) trits, or equivalently the oriented \(N\)-tile type and a marked offset in its expansion. The marked addresses have uniform probability \(1/D_N\) under the canonical stationary law. The row of data associated with \(N\) also uses exactly \(D_N\) sites of the prescribed word.

* [Global](data/global.csv). Let \(g(z)\) be the number of occurrences of the address \(z\) in the prefix. The histogram at index \(j\), starting at zero, counts addresses with \(g=j\). The corresponding number of **sites** is \(j\) times that entry. The mean multiplicity at a uniform site is \(\Gamma_N=D_N^{-1}\sum_z g(z)^2\). The mean at a uniform address is always one.
* [Aligned](data/aligned.csv). Split the prefix from zero into blocks of \(D_k\) sites. For a uniform physical site the multiplicity is now the count of its \(k\)-address in its own block. The histogram counts **sites** starting at multiplicity one. Each bin is divisible by the multiplicity. The passing cutoff is \(\lfloor(9/8)^k\rfloor\), exactly the one in the archive. Both clipped ends of a block matter.
* [Nested](data/nested.csv). For a full marked address \(z\), let \(l(z)\) count matches of its \(k\)-address within its own **complete** \(N\)-tile, including the mark itself. These matches are exactly the occurrences of the same oriented \(k\)-tile at the same offset. This definition also applies to a missing full address, or a final partial tile. Each \((g,l)\) entry records the number of full addresses and the corresponding number of physical sites. Marginalizing over \(l\) gives the entire global histogram. The physical and canonical \(l\)-distributions can therefore be compared without assuming they coincide.

The [combined summary](data/summary.csv) divides the integer columns only at the end. A blank is an uncomputed experiment. The pass and uniqueness columns following the aligned statistics all refer to the **nested** experiment. Uniqueness means \(l=1\). The two score columns count, as a fraction of all full addresses, the distinct **present** addresses with \(l=1\) and \(l\le\lfloor(9/8)^k\rfloor\), respectively.

## An implication for the nested experiment

For any integer threshold \(R\ge1\), let
\[
       B_N(R)=\frac1{D_N}\sum_{x<D_N}
           \frac{\mathbf1_{\{l(z_N(x))\le R\}}}{g(z_N(x))}.
\]
This is precisely the present-address score with cutoff \(R\), because the copies of each present address contribute a total of one. In particular it is no larger than the probability of the corresponding event at a canonical mark. Thus
\[
       \limsup_N B_N\big(\lfloor(9/8)^k\rfloor\big)>0
         \quad\Longrightarrow\quad
             \text{canonical horizontal ergodicity}.
\]
Indeed at a canonical mark in the nonergodic alternative, the [recurrence theorem](../background/recurrences.md) makes the probability of fewer than \(2^{0.18495k}\) matches in its height-\(2k\) tile tend to zero. For \(N=2k+1\) the larger tile contains that \(2k\)-tile. Also \(\log_2(9/8)<0.18495\). This implication uses no global tightness.

For transfer to every ordinary prefix of \(W\), one sufficient extra hypothesis is tightness of \(g\) at a random physical site, as in [the global test in the archive](../entropy/Half_Depth.md). This makes every limiting prefix law absolutely continuous relative to the canonical law, by the [counting argument](speed.md). Ergodicity then gives all canonical word frequencies. A bound on the means \(\Gamma_N\) would suffice for tightness. None of these asymptotic conclusions follows from the table alone.

The largest nested multiplicity \(l\) at all three heights below is five. At \(N=31\) the threshold is five and at \(N=32,33\) it is six. Every full address passes the nested test in these three finite experiments. Uniqueness gives different numbers depending on whether all possible addresses, the distinct addresses present, or the physical sites are counted.

| \(N\) | Possible addresses with \(l=1\) | Of these, present | Sites with \(l=1\) |
|---:|---:|---:|---:|
| 31 | 1,219,915,765,865,970 | 771,139,777,757,067 | 1,219,916,155,812,788 |
| 32 | 3,682,997,945,103,618 | 2,328,075,836,129,524 | 3,682,998,100,748,371 |
| 33 | 11,013,563,144,306,610 | 6,961,856,247,837,272 | 11,013,564,022,734,063 |

The measured \(B_{33}(1)\) is \(6{,}961{,}856{,}247{,}837{,}272/11{,}118{,}121{,}133{,}111{,}046\), about \(0.626172\). At the threshold six the score is the full distinct-address fraction, about \(0.632117\).

## The aligned test at \(N=32\)

The new sample has \(43,046,721\) aligned blocks with \(86,093,442\) sites each. The threshold now rises to six. The passing fraction is
\[
      \frac{3,703,844,208,880,078}{3,706,040,377,703,682}
                     =0.999407408285
\]
rounded to twelve decimal places. The lowest passing count in any block is \(85,857,443\). The minimum distinct count is \(52,637,067\), first attained at block \(35,840,280\) counting from zero. The maximum multiplicity is 15 and its bin contains \(48,495\) sites.

The [job records](data/aligned_jobs32.csv) retain all twenty parts. Every part owns the blocks whose **starting sites** fall in its range. The [join](join_aligned.py) checks consecutive block numbers and the individual histograms before merging. A scan for 33 can take this entire row as its initial segment, since the block length and threshold agree. The [continuation records](data/aligned_jobs33.csv) start at the first block beyond the level-32 sample.

## The aligned test at \(N=31\)

Here the prefix splits into \(43,046,721\) aligned blocks of \(28,697,814\) sites each. The exact passing count is
\[
       \frac{1,230,837,719,788,917}{1,235,346,792,567,894}
                       =0.996349953870\ldots
\]
to twelve decimal places. The minimum over blocks is \(28,333,725/28,697,814\), about \(98.7313\%\). The smallest number of distinct local addresses in a block is \(16,925,231\), first attained at block \(13,336,425\). The two minima optimize different counts. A total of \(9,555\) sites have the largest aligned multiplicity 15. It is possible to exceed the nested maximum of five because the aligned block can cross many enclosing tiles.

For comparison the original even-height calculation stopped at \(N=24\). Its passing threshold was four. The fractions at different thresholds need not increase with the prefix length. At the same threshold five, the passing fractions for \(N=28,29,30,31\) are all between \(0.99634\) and \(0.99636\).

## Finite occupancy comparisons

[occupancy.py](occupancy.py) compares the three distributions below with a Poisson law of mean one. This is a descriptive reference distribution. The tiles share offsets and a deterministic driver, so independent trials are not assumed.

1. The full marked-address histogram.
2. The aggregate aligned histogram over cells consisting of a block and a possible address. Divide each site bin by its multiplicity and restore the missing cells at zero.
3. The [oriented unmarked types](data/types.csv) at complete cuts. A whole tile counts once, irrespective of its length, and the terminal partial tile is omitted. Here even the sample mean need not equal one.

For a count law \(p_j\) with mean \(m\), the size-biased version is \(j p_j/m\). Its comparison law is \(1+\operatorname{Poisson}(1)\). In the unmarked experiment the bias gives a random complete tile, while in the full and aligned experiments it gives a random physical site. The [occupancy table](data/occupancy.csv) records total variation distances and factorial moments through order four, rounded upward at scale \(10^{12}\). The sum of positive differences gives total variation, so the unbounded Poisson tail requires no cutoff approximation. Consecutive alternating partial sums bound \(e^{-1}\). The last column on full rows separately compares the two nested \(l\)-distributions against one another.

For example the full-address TV at \(N=31\) is at most \(0.000007268947\). The corresponding bounds at \(N=32,33\) are \(0.000011820760\) and \(0.000007343182\). The nested TV at \(N=31\) is at most \(0.000000317341\). At \(N=33\) the nested TV is at most \(0.000000079883\). The deviations fluctuate with \(N\). A [separate random-driver result](random_census.md) explains when the Poisson law can occur for independent input digits.

If the full address histograms converged at each fixed \(j\) to this Poisson law, global tightness at sites would follow. Indeed for any \(B\) the fraction of sites above \(B\) is \(1-\sum_{j=1}^B j p_j\). Take \(N\to\infty\) and then \(B\to\infty\), using the reference mean one. This works for any limiting law with mean one. A limiting law of smaller mean could lose positive mass after size biasing. There is no proof of convergence to any proposed law here.

## How the counts are obtained

For type keys the least significant bit is the seed minus one. The entering colors minus one follow it from the top of the hierarchy to the physical row in successively higher positions. The color that produces the actual run at driver index \(i\) is \(2-(i\bmod 2)\). At the next level use \(S(i)=\sum_{j<i}W_j\) as the index, then repeat. The last color bit flips the entire expanded word and leaves all lengths unchanged.

[global.cpp](global.cpp) records the number of complete copies per key in one byte, checking range before addition. Each key of count \(c\) and length \(L\) contributes \(L\) addresses to bin \(c\). If the last tile is clipped at width \(w\), move its first \(w\) addresses from bin \(c\) to bin \(c+1\). [long_scan.cpp](long_scan.cpp) obtains the histogram incrementally. At a new copy it adds the included length to the appropriate tail count of the histogram, then differences adjacent tails. Each type uses four bits with a sparse overflow table. A length dictionary several levels shorter than the target is sufficient. The procedure visits tiles and never allocates a byte for every physical site.

[type_profile.py](type_profile.py) gives the [maximizing types](data/witnesses.csv), listing every key which attains the maximum on at least one offset, and the first excluded offset. [locate.cpp](locate.cpp) finds their [occurrences](data/positions.csv) on the actual word, using sparse checkpoints from the larger scan. There are 997 occurrence records across \(N=2,\ldots,33\). The maximum is twelve at each of the last three heights.

| \(N\) | Types attaining the maximum | Addresses attaining it | Tile occurrences located |
|---:|---:|---:|---:|
| 31 | 4 | 1,159,575 | 48 |
| 32 | 7 | 3,993,334 | 84 |
| 33 | 14 | 8,573,942 | 168 |

The [position check](verify_observations.py) checks copy numbers, retained offsets, lengths and both orders of positions against the maximum-type tables through 33. An independent raw-word reconstruction checks the actual keys and starts through 14.

[aligned.cpp](aligned.cpp) updates block counts by key, handling offsets at the ends separately. [parallel_aligned.cpp](parallel_aligned.cpp) works from sparse higher cuts, partitions the block range across workers, and can do adjacent values \(2k\) and \(2k+1\) together. The sum of the site bins is the physical mass. The records include the worst individual block as well as total pass counts. A maximal block mean of multiplicities is obtained by dividing the largest collision numerator by \(D_k\).

[nested.cpp](nested.cpp) enumerates *possible* enclosing types with the last flip paired. Each expansion gives a list of \(k\)-tile keys. Count repeats in that list and add their lengths to the joint histogram using the complete-copy counts for both terminal orientations. The single clipped occurrence adjusts \(g\) on only the visible offsets. Its \(l\) still uses the whole enclosing type. [verify.py](verify.py) independently builds the actual row and direct expansions at small sizes and matches the archive tables on their common ranges.

## Positive, negative and balanced prefixes

The [sign census](data/signs.csv) counts each positive prefix length once. Its sign is that of the number of twos minus the number of ones. The two rows at \(N\) end at \(D_N\) for \(W\) and \(D_N+1\) for \(K\), so the ends correspond after prepending the initial 1.

| Word | End | Positive | Balanced | Negative | Last balanced |
|---|---:|---:|---:|---:|---:|
| \(W\) | 11,118,121,133,111,046 | 6,457,234,115,436,763 | 866,030,487 | 4,660,886,151,643,796 | 6,714,000,758,941,110 |
| \(K\) | 11,118,121,133,111,047 | 6,457,233,249,159,155 | 866,277,608 | 4,660,887,017,674,284 | 6,714,000,758,941,144 |

At these endpoints both prefixes contain exactly 5,559,060,574,098,319 twos. For \(W\) the excess is \(15,085,592\). Its preceding endpoint at \(D_{32}\) has excess \(-482,268\). The last strictly positive stretches are the longest observed, lasting 4,404,120,374,169,936 and 4,404,120,374,169,903 prefix lengths, respectively. The counts do not settle whether either word returns to balance infinitely often.

[sign_census.cpp](sign_census.cpp) keeps the exact minimum and maximum of the running discrepancy relative to the start of a tile. A complete interval can be processed at once if the entire translated range lies above 1 or below 0, with a separate test for the extremal discrepancies and ratios in the current band. Otherwise the program descends, down to individual letters if needed. This treats the two signs together since \(D_K(n+1)=D_W(n)-1\). As a consequence the positive count in \(W\) is the sum of the positive and balanced counts in \(K\). The [independent checks](verify_observations.py) also use the parity of zeroes and compare literal prefixes at smaller sizes.

The [extrema table](data/prefix.csv) is by **band**, unlike the cumulative sign counts. For \(N\ge1\) the endpoints \(D_{N-1},D_N\) are both included. At \(N=0\) only lengths 1 and 2 are used. The other traversal of these extrema uses the larger scan's sparse phase checkpoints, with the same output required for every entry including first attainment. See [the departure calculation](departures.md) for the different issue of all future prefix lengths.
