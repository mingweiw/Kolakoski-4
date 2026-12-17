# The odd circles and their first disagreement with the classical word

17 December 2026 · Proposed proof and finite calculations

Write \(I_c\) for reading a list of positive run lengths in alternating colors, starting with \(c\in\{1,2\}\). Put \(I=I_1\). Consider the circles with a marked seam from [the palindrome argument](orbit_palindromes.md#1-a-short-proof-of-the-positive-odd-expansion-conjecture),
\[
                    w_0=1,\qquad w_{j+1}=I^2(w_j w_j).
\]
For example \(w_1=122\). These circles have odd lengths. They are different from the [canonical samples](circular.md) constructed to have exact counts of specified windows. Here we investigate what an odd circle can tell us about the classical word \(K=122112122\ldots\).

## 1. Length and discrepancy

For a word \(v\) let \(A(v)\) be the sum of its digits and \(\Delta(v)=2A(v)-3|v|\) its excess of twos. Set \(n_j=|w_j|\), \(a_j=A(w_j)\), \(d_j=\Delta(w_j)\). Then
\[
\begin{aligned}
 w_j&=I^{2j}(1^{2^j}),& n_{j+1}&=3a_j,\\
 d_{j+1}&=\sum_{\substack{p<n_j\\(w_j)_p=1}}(-1)^{\#_2(w_j[0:p])}
           =\sum_{p<n_j}(-1)^{\#_2(w_j[0:p])},&
 d_{j+1}&\equiv 2n_j-a_j\pmod4.                       \tag{1}
\end{aligned}
\]
The initial values are \(n_0=a_0=1,\ d_0=-1\). Every \(w_j\) is a 1 followed by an even palindrome, and both \(a_j,n_j\) are odd.

For the first line and the palindrome assertion see the cited proof. At every intermediate step before the final output the input length is even, so the next integration is valid on a circle. There is no merger of the extreme runs. Every \(w_j\) has **least period \(n_j\)** as a circle. Indeed if it were \(k\) copies of a shorter circle, \(k\) would be odd and every successive complete cyclic run reading would again consist of \(k\) copies. Hence \(k\) divides \(2^j\), giving \(k=1\).

For the second line put \(z=I(w_j)\). Then \(I(w_jw_j)=z\bar z\) because \(n_j\) is odd. Since \(|z|=a_j\) is odd, integrating once more gives excess
\[
                  \sum_{i<|z|}(-1)^i(3-2z_i).
\]
In this alternating sum the two sites of a double run cancel. A singleton run indexed by \(p\) contributes \((-1)^{p+A(w_j[0:p])}\), the sign in (1). The even number of twos in \(w_j\) have alternating signs, so adding them into the sum makes no change. The initial 1 has positive sign. Reflected ones in the remaining palindrome have equal signs, since the total number of twos is even. Thus the sum over ones is congruent to their count modulo four. This proves (1).

Equivalently the next excess is **the difference between the counts of the two root labels** in the [rotation experiment](rotation_trees.md). In particular the larger count is \((n_j+|d_{j+1}|)/2\). This gives a cross-check between calculations that use different data structures.

## 2. Where the prefix ends

Consider \(K=I(K)\) and \(S_K(n)=A(K[0:n])\), with sites numbered from zero. For \(t\ge0\), write \(m_t\) for the number of common initial digits of \(K\) and \(I^t(111\ldots)\). Then
\[
                    m_0=1,\qquad m_{t+1}=S_K(m_t)+1.               \tag{2}
\]
Indeed at the first disagreement the two lengths are 1 and 2. Their output runs still share one digit. The next digit is changed in exactly one word. Thus (2) gives the **exact** match length, even if it crosses the chosen seam. For \(t=2j\) the competing word is the periodic repetition of \(w_j\). In particular \(m_2=4\) although \(n_1=3\).

The fraction \(m_{2j}/n_j\) tends to zero exponentially. For \(j\ge1\), \(w_j\) has no circular triple, whence \(n_{j+1}\ge4n_j\). Also \(S_K(m)\le(5m+2)/3\) by the same triple restriction, so \(m_{2j}=O((25/9)^j)\). Thus a statement about the uniform measure on an entire circle by itself can lose the prefix of interest.

| \(j\) | Circle length \(n_j\) | Excess \(d_j\) | Common prefix \(m_{2j}\) |
|---:|---:|---:|---:|
| 5 | 1,425 | −1 | 150 |
| 10 | 2,631,063 | 229 | 8,742 |
| 15 | 4,855,204,521 | −2,221 | 504,648 |
| 20 | 8,959,219,512,879 | −274,603 | 29,101,203 |
| 21 | 40,316,487,396,051 | 82,885 | 65,477,180 |
| 22 | 181,424,193,406,557 | −3,007,569 | 147,322,647 |
| 23 | 816,408,865,818,153 | 4,272,151 | 331,473,184 |
| 24 | 3,673,839,902,589,915 | −3,220,291 | 745,810,892 |
| 25 | 16,532,279,556,824,181 | 14,332,375 | 1,678,069,932 |

The [match table](data/odd_matches.csv) runs independently to \(t=89\). For example the repeated \(w_{44}\) agrees for **8,246,642,749,237,014 digits**, then gives a 2 where \(K\) gives a 1. The table uses (2) and the [word index](word_index.md) to compute the sums. It does not store a circle of that length.

## 3. A prefix test in terms of rotation signs

Let \(\sigma_j(p)=(-1)^{\#_2(w_j^\infty[0:p])}\), which is \(n_j\)-periodic. Let
\[
             H_j=\max_{0\le u\le m_{2j}}\left|\sum_{p<u}\sigma_j(p)\right|.
\]
**Ordinary half-density for \(K\) is equivalent to \(H_j=o(m_{2j})\).** For any fixed \(0\le\alpha<1\), a bound \(H_j=O(m_{2j}^\alpha)\) is likewise equivalent to \(|\Delta(K[0:n])|=O(n^\alpha)\). The test retains initial segments of the ordered rotations. The total difference in (1) uses the whole population instead.

In fact the same signs on \(K\) satisfy the exact identity
\[
 \sum_{p<u}(-1)^{\#_2(K[0:p])}
   =2\Delta(K[0:S_K^2(u)])+3(S_K(u)\bmod2)+(\#_2(K[0:u])\bmod2).    \tag{3}
\]
The twos contribute the last term by alternation. By the run cancellation in §1 the ones give
\(\sum_{i<S_K(u)}(-1)^i(3-2K_i)\), which gives the other two terms by \(K=I(K)\). For \(p\le m_{2j}\) the left-hand signs agree with \(\sigma_j\). Successive \(m_{2j}\) increase to infinity with bounded ratio, and \(S_K^2(u)\) increases with jumps at most four. Passing between these scales proves both equivalences. Neither upper bound has been established here.

## 4. How the circle calculation skips digits

The [program](odd_circles.cpp) stores one relatively short driver \(w_m\). For \(j=m+k\), write \(w_j=I^{2k}(w_m^{2^k})\). To compute \(d_{j+1}\) traverse the first \(2^k\) copies of this driver with \(d=2k\) levels followed by two more. In the second half the first \(d\) input colors are identical and both final colors are flipped, because \(n_j,a_j\) are odd.

For each seed and each low list of \(d\) colors store the outgoing colors with the extra pair initialized to 11 in digit notation. Also store the **sum** of the two excesses obtained by starting the pair at 11 and at 22. An input of 12 or 21 together with its opposite gives the negative of that sum, by complementation of the last output. The outgoing values of the two extra bits are obtained by toggling the corresponding starting bits in the stored exit. This uses only that the last two flips of an input list commute with the decoder.

At depth zero the two stored excess sums are 1 and 0 for seeds 1 and 2. At each further depth a tile is one or two children of the first color. Use the first exit to enter the second, correct the sign as just described and add. The absolute excess sum at depth \(d\) is bounded by \(2^d\) by this recurrence. The per-copy accumulators use 64 bits and the final addition uses a signed 128-bit integer.

The starting lists at depth \(d\) are already known from the preceding calculation. Scan copies independently with the final pair initialized alike, then correct their signs and exits in order. The code checks every boundary between copies. The exit at the halfway point must restore all the low bits and flip the last pair. The second half therefore supplies the remaining starting lists for the next step by that same flip. The vector implementation interleaves 64 copies and uses the same integer arithmetic.

At round 25 the digit sum is 24,798,419,342,402,459. The [vectorized traversal](odd_circles.cpp) with starting round 13 also reproduces every row through 24 from the starting-round-12 traversal, and the latter reproduces all rows through 23 obtained with starting round 11. The independent match table checks the initial agreement of the periodic word with the classical one. Its computation does not use the new digit sum.

[The released counts](data/odd_circles.csv) were compared through \(j=17\) with a separate traversal summing the lengths and digit sums of \(2^j\) individual tiles. The [Python verifier](verify_odd_circles.py) in extended mode also reads the actual circles back to the seed through \(j=10\), checks (1) including the signed sum on these circles, and checks the two competing infinite words literally through \(t=17\). The [reproduction guide](REPRODUCE.md) gives the larger jobs.
