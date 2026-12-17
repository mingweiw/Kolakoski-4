# How far apart are returns along a path?

17 December 2026 · Proposed proof with finite inputs

An infinite key records a digit in a smooth row and the successive colors entering that site when the row is expanded. There are two natural sampling rules for a key. One samples a site in a horizontally stationary row. The other follows a marked child at each expansion in the stationary chain from the [cycle criterion](key_cycles.md). They need not assign the same weight to a key.

**Theorem.** The following bounds use the [longer triple search](triple_extension.md), the finite inputs specified below and rational arithmetic.

* In a horizontally stationary row a digit and 36 specified entering colors have probability at most \(1/769\). In particular, this bounds the mass of each infinite key. For the initial key \(2^\infty\) the bound is \(1/4098\).
* If \(k\) passes the two series tests of the cycle criterion, the mean return time \(M\) on the path chain is **greater than 362**. For \(2^\infty\) it is **greater than 1,669**. Thus the probabilities on the stationary path, mixing its phases, are less than \(1/362\) and \(1/1669\), respectively.

The second assertion is conditional. Existence of such a key is open here. In particular the hypothesis for \(2^\infty\) would give [ordinary word frequencies](key_initial.md). This argument does not establish that hypothesis.

## 1. Horizontal spacings

A return at some height implies a return at every smaller height. In [the lift tree](data/triple1536_lift.csv.gz), the smallest span of three occurrences of one key is as follows. Spans count distances between sites in the driver row.

| Colors | 24 | 25–27 | 28 | 29–30 | 31 | 32 | 33 | 34 | 35 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First span | 292 | 346 | 462 | 740 | 790 | 874 | 966 | 1,218 | 1,462 |

At 36 colors no case survives at any span up to 1,536. Odd spans are impossible by alternation of the first color. Thus every interval of 1,538 sites contains at most two occurrences. Taking expectations in an interval gives the first assertion for general keys. An interval of \(n\) sites contains at most \(2\lceil n/1538\rceil\) occurrences.

For two occurrences of \(2^\infty\), the digits agree at 2 and all 37 initial colors agree at 2. The [fixed-color search](spacing_rectangles.md) gives no pair at this height through distance 4,096. Indeed the maximum tested return height over the positive even lags in the [table](data/spacing_boxes.csv) is 36. Thus an interval of 4,098 sites contains at most one. This also holds for the mirror of this key.

To describe the mirror, reverse every row of the hierarchy. At step \(i+1\) the new entering color at a site is the old color at the last letter of its height-\(i\) image. In bit notation it is the old entering bit plus \(L_i-1\) modulo two, where \(L_i\) denotes that image length. Reading the runs from the other end reverses the entire image. This gives an involution on keys which preserves horizontal distances and reverses child order.

## 2. Probabilities of returns at specified times

Write \(a_i\) for the number of paths returning to \(k\) at time \(i\) and \(f_i\) for the number returning there for the first time. Put
\[
 U_i=a_i R^{-i},\qquad p_i=f_i R^{-i}\ (i\ge1),\qquad
 T_i=\sum_{m>i}p_m\ (i\ge0).
\]
Here \(U_0=1,\ T_0=1,\ M=\sum_{i\ge0}T_i\). Under the hypotheses \(p\) is a probability. Each child position counts separately. See the [renewal proof](key_renewal.md) for the chain and the formula \(1/M\) for its mass at \(k\).

The returning paths correspond to distinct sites in the height-\(i\) expansion of \(k\). At every finite depth this segment of keys can be realized by expanding a smooth row containing its seed with the specified colors at that seed. By §1,
\[
                  a_i\le2+L_i(k)/769.                             \tag{1}
\]
For the initial key and its mirror this improves to \(1+L_i(k)/4098\). Use the [growth estimates](growth.md)
\[
   l=1.499984389662743,\qquad u=1.500015600271525,\qquad P=2.058023 .
\]
We have \(R\ge l\) and \(L_i(k)\le P u^i\), by the [argument for live keys](key_packing.md). In particular, for all \(i>0\)
\[
             U_i\le2l^{-i}+(P/769)(u/l)^i .                       \tag{2}
\]

Let \(t\) be the shortest positive return time if it is at most 17, and write \(t=18\) otherwise. For \(1\le i\le17\),
\[
                          a_i=\mathbf1_{t\mid i}.                 \tag{3}
\]
In fact any returning path repeats to give a periodic list of child choices. Its primitive trit word has length dividing \(i\). Repeating the primitive word gives the same key at each multiple of its length, since the infinite future trits determine the key. All primitive trit words through length 17 with distinguished origin give different keys by [the finite separation test](periodic_paths.md). Thus only multiples of one primitive path are possible, with no choice for the marked child sequence. This proves (3).

If \(t=1\), the repeated singleton trit would give \(1^\infty\), of constant expansion length, which is excluded by the cycle tests. Repeating the first child of 2 gives \(2^\infty\) and repeating the second gives its mirror. For \(2^\infty\) the expansion at time 59 is the prefix of \(W\) of length 48,142,700,661 with its actual key marks. The [initial counts](data/initial_counts.csv) at scan 31, time 59 and height 37 give an upper count of one, including the origin. All earlier expansions are prefixes. By reflection the result is the same for the other key. Consequently \(a_i=1\) for \(0\le i\le59\) in this case.

## 3. Tighter bounds on short periodic paths

For \(2\le t\le6\) enumerate all primitive trit words of length \(t\), counting all rotations. Repeat each to length 30 and expand from its digit. At an integration the required next marked digit is known from the next trit. Flip the first color if the current offset is odd. The next offset is the sum of the digits before the mark, plus one for a second child. At the last step the sum of the row suffices to obtain the length. The [checker](verify_key_times.py) includes a direct second implementation for comparison.

Use the maximum as input to the [interval estimate](interval_bounds.md) from height 30. The starting interval is a complete image, so each subsequent step uses the complete height-28 tile estimate. The two linear forms at height 61 then bound the infinite tail. For \(t=1\) start directly at the exact length at time 59. The result is \(L_i(k)\le B_t u^i\) at all times from the indicated starting height onward.

| \(t\) | Primitive lists | Height-30 maximum | First height for \(B_t\) | \(B_t\) |
|---:|---:|---:|---:|---:|
| 1 | 3 | 376,630 | 59 | 1.963258 |
| 2 | 6 | 278,969 | 30 | 1.462593 |
| 3 | 24 | 386,324 | 30 | 2.022903 |
| 4 | 72 | 381,561 | 30 | 1.998043 |
| 5 | 240 | 388,195 | 30 | 2.032669 |
| 6 | 696 | 391,741 | 30 | 2.051177 |

Define \(C_i\) by \(C_0=1\) and the following upper bounds on \(U_i\).

* For \(t=1\) use \(l^{-i}\) through 59, then \(l^{-i}+(B_1/4098)(u/l)^i\).
* For \(2\le t\le18\) use \(\mathbf1_{t\mid i}l^{-i}\) through 17, then (2). For \(2\le t\le6\) replace \(P\) in (2) by \(B_t\) starting at 30.

## 4. A weighted finite renewal inequality

The identity
\[
                            (T*U)_n=1
\]
follows by partitioning on the last visit by time \(n\), including time zero. Let \(z_0,\ldots,z_{N-1}\) be nonnegative numbers with \((C*z)_j\le1\) for \(0\le j<N\). Then
\[
 \boxed{\quad
       \sum_{j<N}z_j=(T*U*z)_{N-1}
                   \le\sum_{j<N}T_j\le M .\quad}                  \tag{4}
\]
Only finite convolutions enter the first inequality. It applies even to a periodic chain. In particular the lower bound already holds for the expectation of the return time truncated at \(N\).

Start with \(z_0=1\). At each step assign at most \(1-\sum_{i=1}^j C_i z_{j-i}\), rounding down, and stop before the first nonpositive choice. The two exponential tails can be accumulated by first-order recurrences. This constructs a test sequence. Its optimality is unnecessary.

The [results](data/key_return_times.csv) give the sum rounded down in millionths. The least bound occurs in group 7 with 1,857 coefficients and gives \(M\ge362.086356\). Group 1 uses 14,582 coefficients and gives \(M\ge1669.386881\). The integer checker uses units of \(10^{-16}\) for the coefficients. It separately rounds the \(C_i\) upward on a \(10^{-36}\) grid and checks all coefficients of the product up to degree \(N-1\). Encoding the integer arrays in base \(2^{208}\) allows one integer multiplication to check these convolutions. The largest scaled \(C_i\) times the sum of the scaled \(z_j\) is below the base, excluding carries. The rounded inequalities thus imply (4) with the exact constants.
