# A single return experiment at length twice the height

16 December 2026 · Proposed proof for review

At height \(h\), start at a uniform list of \(h\) colors. Read \(l\) uniform **formal signed letters** from \(g_1,g_2,g_1^{-1},g_2^{-1}\), conditioned on no letter immediately following its inverse. Equivalently, after the first step use the three allowed choices uniformly. The same two fixed decoders are used throughout, including when two of the formal choices coincide on the current finite list.

Let \(R_h(l)\) be the probability of returning to that list. Also define
\[
              S_h(l)=2R_h(l)-R_{h-1}(l)\quad (h\ge2).
\]
This is the probability of a full return minus the probability of missing only the final bit. It can have either sign at small heights.

**Theorem.** For either \(U=R\) or \(U=S\), we have \(U_h(2h)>0\) eventually and
\[
 \begin{aligned}
       &\liminf_h U_h(2h)^{1/h}\ \ge\ 0.605284,\\
       &\liminf_h U_h(2h)^{1/h}<0.74999997
          \quad\Longrightarrow\quad
          \text{canonical horizontal ergodicity}.
 \end{aligned}                                                      \tag{1}
\]
In particular the expected number \(2^h R_h(2h)\) of fixed vertices tends to infinity at least exponentially. The corresponding signed trace divided by the number of words also tends to infinity. The physical frequencies in the classical sequence need a further transfer, for instance [global tightness](../entropy/Half_Depth.md).

The first assertion gives a caution for finite calculations. In the [exact traces](data/reduced_returns.csv) the expectation stays close to two over the visible range. The last two columns are rounded.

| \(h\) | \(2h\) | \(2^h R_h(2h)\) | \(R_h(2h)^{1/h}\) |
|---:|---:|---:|---:|
| 6 | 12 | 2.018662 | 0.562100 |
| 8 | 16 | 2.002124 | 0.545326 |
| 10 | 20 | 2.012368 | 0.536217 |
| 12 | 24 | 2.034049 | 0.530477 |
| 14 | 28 | 2.041006 | 0.526141 |
| 16 | 32 | 2.045637 | 0.522874 |
| 17 | 34 | 2.049248 | 0.521554 |

The decreasing trend in the root **must reverse**. The prediction uses the decoder relations through [the spectral edge certificate](phase_edge.md). There is no proof here that the eventual root lies below the sufficient threshold.

## 1. How the traces enter

Use the adjacency \(A_h=4C_h\) and the polynomials \(Q_l\) of [the reduced walk formula](haar_words.md#4-traces-of-reduced-words) with \(D=3\). On the full graph \(R_h(l)\) equals the trace of \(Q_l(A_h)\) divided by the dimension \(2^h\) and the number \(n_l=4\cdot3^{l-1}\) of reduced words. On the odd space the analogous normalized trace is \(S_h(l)\) since its complementary subspace carries the preceding action.

For **either** space of dimension \(d_h\), suppose that \(j\) eigenvalues of the adjacency are at least \(3v+1/v\), where \(1/\sqrt3<v<1\). At each such eigenvalue \(Q_l\ge(3v)^l\) for even \(l\ge2\). Indeed the Chebyshev decomposition in the reduced walk formula has \(P_l\ge(3v)^l\) and the lower even \(Q\)'s are nonnegative outside \([-2\sqrt3,2\sqrt3]\) by induction. In the remaining interval
\[
 |Q_l(x)|\le 3^{l/2}\big(l+1+(l-1)/3\big)
\]
by the formula \(Q_l=3^{l/2}(U_l-U_{l-2}/3)\) at argument \(x/(2\sqrt3)\), with \(U_i\) the second-kind Chebyshev polynomial of absolute value at most \(i+1\). This proves
\[
              U_h(l)\ge \tfrac34\,\frac j{d_h}v^l
                                   -(l+1)3^{-l/2}.                \tag{2}
\]
Here \(U_h(l)\) again denotes the return statistic. This bound allows a negative contribution from the entire bulk, including for the signed trace.

## 2. Two different ranks

First take \(v=0.778\). Then \(3v+1/v<4\cdot0.90489\). By the spectral edge theorem the ratio \(j/d_h\) in (2) is bounded below by a positive constant for all sufficiently large \(h\). Thus for even \(l\) growing arbitrarily with \(h\) we have \(U_h(l)\ge c v^l\) eventually. At \(l=2h\) this gives the claimed \(v^2=0.605284\). It also rules out a shortened version of the test that would require return probabilities of order \((3/4)^h\) at even lengths tending to infinity with \(l\le 1.14h\), since \(v^{114}>(3/4)^{100}\).

Now assume nonergodicity of the canonical law and take \(v=0.99999998\). We have
\[
                1-(3v+1/v)/4>9\cdot 10^{-9}.
\]
By [the information criterion](phase_information.md) the limsup of the odd gap at rank \(j=\lfloor(3/2)^h\rfloor\) is strictly less than this. Thus both spaces have at least \(j\) eigenvalues above the required value for all large \(h\). Apply (2) at \(l=2h\). Since \(j/d_h\ge c(3/4)^h\), the lower limit of the root is at least \((3/4)v^2>0.74999997\). This proves (1). The implication can also be used with an upper bound on any unbounded subsequence. The alternative using \(S\) may be useful when cancellations between heights can be proved.

## 3. Arithmetic

[verify_haar_words.py](verify_haar_words.py) uses the [integer squared-trace data](data/phase_trace.csv). The conversion in [verify_trace.py](verify_trace.py) recovers the ordinary even moments of the odd adjacency up to order 36 by triangular elimination. Add the earlier odd moments and the two eigenvalues \(4,-4\) at height one to obtain the full moments. The integer polynomials then give the two unnormalized traces in the table. The column **fixed** counts fixed vertices over all words. The column **odd_trace** is the signed trace on the half-sized space. The extended check enumerates all reduced words of even lengths through eight at heights up to five by literal permutation products.
