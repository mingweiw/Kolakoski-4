# How often the two counts repeat

17 December 2026 · Finite calculation

Both [the two forward counts](two_blocks.md) and [the tile test](two_samples.md) use \(D_N=2\cdot3^N\) starts of \(W=221121\ldots\), \(q=3/2\) and \(k=\lfloor N/3\rfloor\). They ask for control of distributions as \(N\) increases. Here are finite measurements of sufficient **means**. None supplies the missing infinite bound.

## 1. Forward strings

Use the cap \(\lfloor6q^h\rfloor\) at both depths. The following are site means and maxima, including self-matches. The local distinct fraction counts distinct strings separately within each aligned block of \(D_k\) starts, then divides their total by \(D_N\).

| \(N\) | \(k\) | Global mean | Local mean | Local distinct | Global max | Local max |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 1.333333 | 1.296296 | 0.851852 | 2 | 2 |
| 4 | 1 | 1.592593 | 1.308642 | 0.845679 | 3 | 2 |
| 5 | 1 | 1.460905 | 1.341564 | 0.829218 | 4 | 2 |
| 6 | 2 | 1.600823 | 1.308642 | 0.845679 | 3 | 2 |
| 7 | 2 | 1.993141 | 1.310471 | 0.844765 | 5 | 2 |
| 8 | 2 | 2.392318 | 1.321140 | 0.839430 | 7 | 2 |
| 9 | 3 | 1.992125 | 1.488188 | 0.765559 | 6 | 3 |
| 10 | 3 | 1.915951 | 1.489187 | 0.764992 | 6 | 3 |
| 11 | 3 | 1.986452 | 1.493223 | 0.763185 | 5 | 3 |
| 12 | 4 | 1.972185 | 1.581971 | 0.737509 | 7 | 4 |
| 13 | 4 | 1.982875 | 1.581827 | 0.737516 | 8 | 4 |
| 14 | 4 | 1.991126 | 1.582441 | 0.737290 | 8 | 4 |
| 15 | 5 | 1.996291 | 1.672511 | 0.704490 | 8 | 4 |
| 16 | 5 | 1.987924 | 1.672860 | 0.704296 | 8 | 4 |
| 17 | 5 | 2.000190 | 1.673503 | 0.704070 | 9 | 4 |
| 18 | 6 | 1.998169 | 1.835630 | 0.664411 | 9 | 6 |
| 19 | 6 | 2.004345 | 1.835650 | 0.664398 | 9 | 6 |
| 20 | 6 | 2.003917 | 1.835665 | 0.664396 | 9 | 6 |
| 21 | 7 | 2.000934 | 1.936573 | 0.643810 | 9 | 9 |
| 22 | 7 | 2.000043 | 1.936569 | 0.643816 | 10 | 9 |
| 23 | 7 | 1.999398 | 1.936624 | 0.643802 | 10 | 9 |
| 24 | 8 | 1.999596 | 1.983658 | 0.634934 | 10 | 10 |
| 25 | 8 | 2.000024 | 1.983668 | 0.634932 | 10 | 10 |
| 26 | 8 | 1.999993 | 1.983651 | 0.634936 | 11 | 10 |
| 27 | 9 | 2.000065 | 1.999579 | 0.632158 | 11 | 13 |

The last row uses 15,251,194,969,974 sites in 387,420,489 blocks. The sum of mean counts there is 3.999644. Although the mean depends on block size, it changes little across the last available samples sharing the same \(k\). Increasing \(k\) changes both the word read and the block size. These rows are highly dependent since they reuse the same word.

The [global counts](data/capped_words.csv) use the [six-cap scan](capped_words.md). The [local histograms](data/block_stops.csv) were obtained separately. At every local depth used here even the longest possible uncapped string fits the cap, as checked by enumerating all shifted types with their guards. There is thus one string per shifted slot. With \(s_j\) denoting the number of **sites** of multiplicity \(j\), the distinct count and ordered pair count are precisely
\[
             \sum_j s_j/j,\qquad \sum_j j s_j .
\]
Dividing the second sum by \(D_N\) gives the site mean. The column of space-separated counts begins at \(s_1\).

The [scanner](block_stops.cpp) reads the top digits and carries entering colors across block boundaries. It maintains the number of slots seen at least \(j\) times in their block, summed over blocks. Adding the \(j\)-th complete copy of a type contributes its length to that threshold. The incoming suffix and departing prefix need separate updates. When they share a type and an offset, the second partial copy increases the threshold one step further on the overlap. Site zero starts as the very last offset of the incoming tile. Its type is obtained from seed 2 by solving backwards for the color list which exits into the first positive tile. Indeed a left extension ending with that seed has a last child of the same color as the entering run at that seed, which is 2 before the next run of color 1 at every level.

The [check](verify_block_stops.py) recomputes the forward words by literal derivatives for small samples through \(N=10\), compares every available joint row with the [separate pair census](stopped_measurements.md), and compares single-block cases with the global scan. It checks injectivity of the slot encoding and that each guarded word first reaches the singleton at its last digit.

## 2. Ordinary tile counts

Here \(M\) is the multiplicity of the ordinary complete \(N\)-tile type at a uniform physical site. Inside a tile let \(p\) count its \(k\)-type proportions before the last \(k\) integrations. Let \(R=2^{k+1}\sum p(v)^2\) and \(C\) be the mean over \(0\le i<k\) of
\[
              C_i=\frac{E_p L_i^2}{(E_p L_i)^2}.
\]
The proof uses \(C\log R\). For measurement we use the upper bound \(F'=C(R-1)\), computable by rational arithmetic. Set all scores to zero on the discarded incomplete tile. In particular the mean of \(C\) may be below one at small \(N\).

| \(N\) | \(k\) | Mean \(M\) | Mean \(R\) | Mean \(C\) | Mean \(F'\) | Max \(F'\) |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | 1.333333 | 1.777778 | 1.000000 | 0.777778 | 3 |
| 4 | 1 | 1.592593 | 1.349794 | 0.975309 | 0.374486 | 3 |
| 5 | 1 | 1.557613 | 1.204724 | 0.989712 | 0.215012 | 3 |
| 6 | 2 | 1.588477 | 1.838746 | 1.051092 | 0.874843 | 7 |
| 7 | 2 | 2.014861 | 1.449979 | 1.052187 | 0.472747 | 7 |
| 8 | 2 | 2.390565 | 1.242907 | 1.053405 | 0.256185 | 7 |
| 9 | 3 | 2.001651 | 1.728541 | 1.112727 | 0.807350 | 15 |
| 10 | 3 | 1.929897 | 1.432269 | 1.114131 | 0.480295 | 15 |
| 11 | 3 | 1.992797 | 1.259413 | 1.114636 | 0.288684 | 15 |
| 12 | 4 | 1.974103 | 1.801919 | 1.151159 | 0.921355 | 31 |
| 13 | 4 | 1.982087 | 1.492443 | 1.151549 | 0.566626 | 31 |
| 14 | 4 | 1.990415 | 1.304952 | 1.151698 | 0.351077 | 31 |
| 15 | 5 | 1.996856 | 1.770106 | 1.175394 | 0.904636 | 63 |
| 16 | 5 | 1.988228 | 1.501011 | 1.175521 | 0.588727 | 63 |
| 17 | 5 | 1.999415 | 1.330134 | 1.175579 | 0.388024 | 63 |
| 18 | 6 | 1.998411 | 1.823436 | 1.192335 | 0.981658 | 127 |
| 19 | 6 | 2.004650 | 1.549912 | 1.192367 | 0.655648 | 127 |
| 20 | 6 | 2.003643 | 1.368002 | 1.192386 | 0.438787 | 127 |
| 21 | 7 | 2.000944 | 1.815224 | 1.204900 | 0.982186 | 255 |
| 22 | 7 | 1.999985 | 1.545049 | 1.204910 | 0.656703 | 255 |
| 23 | 7 | 1.999403 | 1.364193 | 1.204916 | 0.438809 | 255 |
| 24 | 8 | 1.999542 | 1.762611 | 1.214519 | 0.926178 | 511 |
| 25 | 8 | 2.000066 | 1.508821 | 1.214522 | 0.617963 | 511 |
| 26 | 8 | 2.000006 | 1.339382 | 1.214524 | 0.412184 | 511 |
| 27 | 9 | 2.000109 | 1.690695 | 1.222084 | 0.844079 | 1023 |
| 28 | 9 | 1.999832 | 1.460598 | 1.222085 | 0.562886 | 1023 |

The maximum can be large even when the mean is small. A driver with just one letter yields \(R=2^{k+1}\), \(C=1\). Keeping a one-letter word for the first \(N-k\) steps is possible by choosing the seed and intermediate orientations appropriately. The complete enumeration, including rare types, determines each reported peak. The proof concerns sampling by site, so a maximum over types would be a substantially stronger requirement.

In the [data](data/two_samples.csv), divide **G_num** by \(D_N\) for the exact mean \(M\). For **R_num** divide by \(10^9D_N\). For **C_num** and **F_num** divide by \(10^9 k D_N\), and for **peak_num** by \(10^9 k\). The latter four quantities are lower approximations with error strictly below \(10^{-9}\), before rounding for display. The [program](two_samples.cpp) rounds down separately for each contribution, using integer division. The last entering color may be grouped for the local calculation because flipping it just permutes the local types and preserves their lengths. Its two multiplicities are retained separately in the global square sum.

For a lower memory run, compile with `-DKOLA_SHORT_TABLE`. The ordinary transition table then stops at height 23, with at most \(2^{23}\) records of 8 bytes each. The remaining transitions are evaluated recursively. At a seed 2 the second child uses the phase left by the first. The local sums use blocks of eight letters. Their type lists preserve order and include repeated entries, so each collision updates the same count as in the single-letter loop. Assertions check the widths and the bounds on the integer accumulators. This option still uses a separate byte per oriented depth-\(N\) type, plus the driver and work space.

The [independent check](verify_two_samples.py) expands the actual word through \(N=10\) for the full rows. It compares the global count with the separate [ordinary census](data/global.csv) at every depth, accounting for the final partial tile. It also checks the exact pooling and product identities of the proof through depth 9 on the fair type tree. The [reproduction commands](REPRODUCE.md) give both runs.
