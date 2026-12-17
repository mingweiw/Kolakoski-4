# The largest signed count across prefixes and heights

17 December 2026 · Exact finite calculation

In \(W=221121\ldots\), put \(D_N=2\cdot3^N\) and consider the [signed score](orientation.md)
\[
  B_h(n)=\sum_z (N_{2,z}-N_{1,z})^2 .
\]
Here \(N_{d,z}\) counts sites among the first \(n\) with digit \(d\) and upward trit list \(z\) of length \(h\). Each trit gives the site's position in its run. In particular \(h=0\) gives the square of the ordinary digit discrepancy. A uniform bound on \(B_h(n)/n\) would be sufficient for all ordinary word frequencies, with quantitative estimates. We measure the worst case, including every intermediate prefix length and arbitrarily high trit lists.

## 1. The finite maximum

Through \(D_{25}=1\,694\,577\,218\,886\) the result is
\[
      \max_{\substack{h\ge0\\1\le n\le D_{25}}}\frac{B_h(n)}n
       = \frac{665\,284\,244}{230\,361\,566}
       =2.88800017968\ldots,\qquad h=4 .
\]
For comparison the same height gives \(594\,265\,944/258\,280\,326\) at the end of the band containing the maximum. The maximum cannot be read off from the values at the \(D_j\)'s.

The [records](data/orientation.csv) retain the numerator and first maximizing position at each measured height, separately for \([1,2]\) and \((D_{j-1},D_j]\). They also retain the numerator at the right endpoint. The [summary](data/orientation_maxima.csv) uses the largest measured ratio in each band as a lower bound. Its upper bound is the larger of the measured ratio and the ceiling described below. Decimal lower and upper integers are in units of \(10^{-12}\).

No bound for an infinite sequence of prefix lengths is inferred from this calculation.

## 2. Why the scan covers all heights

Fix a cutoff \(H\). Write \(C_H(n)=\sum_z(N_{1,z}+N_{2,z})^2\) at height \(H\). For every \(h\ge H\) and every \(n\),
\[
                        B_h(n)\le C_h(n)\le C_H(n).
\]
The first inequality forgets signs. The second joins boxes of nonnegative counts. Use \(H=26\). The largest value of \(C_H(n)/n\) is \(2\,823\,839\,778\,061/1\,694\,577\,182\,693<1.667\). This resolves every unmeasured height. In the CSV the flag named paired is 1 for this unsigned test and 0 for the signed test.

At any \(h\), a trit box is a pair of complementary \(h\)-tiles and an offset. Each complete tile of a given pair contributes one item to every one of its offsets. Within the pair all signs at a given offset either agree with the entering color or are its negative. If the difference of the two tile counts at a cut is \(c\), admitting another whole copy with color sign \(s\) increases the squared score at **each** offset by \(1+2sc\). For the unsigned test take \(s=1\) for every copy. A partial tile has the same increment on exactly the admitted offsets. Thus over any one tile the numerator is affine in prefix length, and the ratio to prefix length is monotone or constant. At band boundaries test both ends of the clipped interval. These rules also apply to the case \(h=0\) with length one.

## 3. Skipping groups and replaying the targets

The [scanner](orientation.cpp) has a direct mode that visits every tile cut. At low heights it can use a second table of larger groups of tiles. A group records the change to the signed count of each pair, with the final orientation supplying the sign of the whole change. At height \(h\) the square of the norm of a displacement \(v\) is \(\sum_u L_u v_u^2\), using the lengths of the pairs. This is exactly the squared Euclidean norm on the individual trit boxes.

For every group store an integer upper bound on the norm of **all its prefix displacements**, including incomplete tiles. Start with \(\lceil\sqrt{L_u}\rceil\). For a concatenation \(AB\) take the larger of the bound for \(A\) and the bound for \(B\) plus the ceiling of the norm of the full displacement of \(A\). Triangle inequality proves validity. All rounded roots are checked by integer squaring.

If the current score is \(v\) at length \(x\), and the prefix bound of the next group is \(r\), all its scores are at most \(v+2r\sqrt v+r^2\). Round \(\sqrt v\) up to a power of two by bit length and divide by \(x+1\). A group strictly within a band can be skipped when this bound does not exceed the already observed maximum. The scanner still applies the full displacement and recomputes the score at the end of the group. It retains the **first** maximizer, so equality in the skip comparison is safe. All ratio comparisons use integer cross products.

The [replay](orientation_replay.cpp) uses ordinary counts of whole **oriented** tiles at a common depth. It projects these counts down to the requested height using both children of a double, with the final partial tile handled separately. It then squares the differences at the requested endpoint. This tests values at the claimed maximizers and band ends. It does not check the absence of a larger intermediate value. In the initial test through \(D_{17}\) with \(H=18\), the direct and accelerated searches agreed on the entire record table, and the projection replay agreed at 720 requested endpoints including repetitions. For the larger test through \(D_{25}\) we use group height 15. The projection replay checked all 1,456 requested values. All overlapping signed rows agree, and the maximum of the upper bounds in the eight new bands is below \(2.341\). The [literal checker](verify_orientation.py) constructs the trits at each site directly, comparing the resulting scores and maxima in the small bands. It also tests the copied-count inequality and the physical interpretation of the signed increments.

## 4. Large single prefixes

The [two-height program](orientation_edge.cpp) uses the compressed oriented counts of complete tiles from [the address census](censuses.md). For an \((N-1)\)-tile \(x\), let \(y\) be the tile on advancing its entering colors past its seed and reading the same seed again. Then \(x\) occurs as the first child of both parent seeds. A double gives \(y\) as its second child. At fixed seed this map from \(x\) to \(y\) is a permutation. Thus each child has two first-child contributions and exactly one second-child contribution. The latter must include the orientation flip, obtained from the outgoing phase of \(x\). The partial parent contributes the first part of \(x\), and the first part of \(y\) if reached.

Group low bits of keys by entire cycles of the advancing permutation, so only part of the count file is needed in memory at once. A tree of common prefixes evaluates the lengths of \(x\) and \(xy\) from the small dictionary. The two orientations are kept separately in this operation. This permits an exact comparison at the two last heights with the same physical endpoint and no discarded sites. The [window calculation](prefix_law.md) supplies the lower heights. The signed value is twice the sum of full count squares minus the sum of trit count squares.

At the single prefix \(D_{33}=11\,118\,121\,133\,111\,046\), the largest signed score divided by prefix length among heights 0 through 33 is attained at height 16. Its numerator is 11,276,501,467,337,916, a ratio of \(1.014245242728\ldots\). At each of heights 30, 31, 32 and 33 the ratio is within \(1/10\,000\) of one. The [complete list](data/orientation_points.csv) and the [two upper levels](data/orientation_edge.csv) refer to this same endpoint. This calculation makes no assertion about the maximum at intermediate lengths in this band.

The per-site normalization in this note has a simple reference value. If independent fair signs were assigned to the visits with the trits held fixed, the expectation of the sum of squares would be \(n\). This is a scale for comparison only. These signs are determined by the sequence, and the visits to the different offsets of the same tile are linked.

## 5. Starting with the initial 1

For \(K=1W\), the first site has only singleton trits. Every later site has the same trits as the corresponding site in \(W\), since the parent index also increases by one. Let \(O_h(n)\) be the signed count in the all-singleton box of \(W\). Then
\[
          B_h^K(n+1)=B_h(n)-2 O_h(n)+1 .
\]
Thus \(|\sqrt{B_h^K(n+1)}-\sqrt{B_h(n)}|\le1\) uniformly in \(h\). The limsup of the maximum normalized score is the same for the two origins, whether finite or infinite.

The exact maximum for \(K\) is
\[
       \max_{1\le m\le1\,694\,577\,218\,887,\ h\ge0}\frac{B_h^K(m)}m
       = \frac{665\,285\,007}{230\,361\,567}=2.88800347933\ldots .
\]
It occurs at height four. To see why the calculation through \(D_{17}+1\) already settles this maximum when combined with the longer \(W\) calculation, for \(D_{17}<n\le D_{25}\) use
\[
       \sqrt{B_h^K(n+1)/(n+1)}
         \le\sqrt{2.341}+1/\sqrt{D_{17}}<1.531 .
\]
The square is below \(2.344\), well below the record. At \(n=230\,361\,566\) the signed all-singleton count in \(W\) is \(-381\). The [classical records](data/orientation_k.csv) and [classical summary](data/orientation_k_maxima.csv) use endpoints \(D_j+1\), including \(m=1\) in the first band.

The extra site is a whole one-site tile with zero key at every height. Start the signed counter there at −1 and the unsigned counter at 1. Initialize the length and score at one. This leaves every subsequent tile update and the pruning argument unchanged. The projection replay instead adds one copy at its upper depth and projects the whole vector. Both direct and grouped scans agreed through \(D_{17}+1\), with the projection replay verifying all 720 requested values. The literal checker independently forms the run parents for both rows and verifies the shift of the trits.

The [direct results for K](data/orientation_k.csv) now extend through \(D_{25}+1\) at every signed height from 0 through 26. For this scan the group height is 18. The unsigned test at 26 gives a maximum of \(2\,823\,839\,778\,062/1\,694\,577\,182\,694<1.667\). Thus the [band maxima](data/orientation_k_maxima.csv) verify the same overall answer directly, in addition to the argument with the one-site correction.
