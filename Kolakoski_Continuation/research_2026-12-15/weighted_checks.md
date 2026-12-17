# Checking the two-level losses

15 December 2026

Use the odd functions and the operator \(R=R_{h,h+2}\) in [the averaging argument](averaging.md). In the canonical case the squared norm uses pair probabilities \(L_u/3^h\) on the \(n=2^h\) representatives. For the classical test it uses \(L_u c_h(u)/|J_N|\), with \(J_N\) ending at the last complete \(N\)-tile in the prefix of length \(2\cdot3^N\).

**Finite result.** For \(h=1,\ldots,14\), each individual two-level step loses at least 0.04435 of the squared norm in the canonical experiment. The minimum certified losses are 0.04232 on \(J_{24}\) and 0.04430 on \(J_{31}\) over the same steps. These bounds hold even for the least contracted odd function with those weights. The table separates lower bounds rounded down from numerical estimates rounded to six decimal places.

| \(h\) | Canonical lower bound | Canonical estimate | \(J_{24}\) lower bound | \(J_{24}\) estimate |
|---:|---:|---:|---:|---:|
| 2 | 0.08131 | 0.212994 | 0.08130 | 0.212994 |
| 4 | 0.08082 | 0.252508 | 0.08081 | 0.252509 |
| 6 | 0.07875 | 0.097678 | 0.07873 | 0.097678 |
| 8 | 0.07198 | 0.081643 | 0.07190 | 0.081645 |
| 10 | 0.05240 | 0.056903 | 0.05218 | 0.056902 |
| 12 | 0.04790 | 0.053995 | 0.04720 | 0.053992 |
| 14 | 0.04435 | 0.055255 | 0.04232 | 0.055255 |
| 16 | | 0.054988 | | 0.054972 |

The steps overlap. Use only intervals with disjoint interiors for a product estimate. The data cannot establish divergence of the sum of the losses as the prefix grows.

## Integer certificate on the canonical weights

Work on representative values in their original units, with the indicated weighted inner products. Let \(Q=R^*R\). It is positive semidefinite for the canonical inner product, and its largest eigenvalue is \(1-\gamma_{h,h+2}\). The entries of \(Q\) can have either sign. For a representative upper tile \(\eta\), let \(u_i\) be the successive lower pair keys, \(\sigma_i=1\) or \(-1\) the signs of their orientations, and \(L_i\) their lengths. Its row of \(R\) applies the weights \(\sigma_i L_i/L_\eta\). The canonical adjoint cancels the \(L_i\) factor and gives \(\sigma_i/9\) per occurrence. Thus for each occurrence \(u_i=u\), the contribution to row \(u\) of \(Q\), in column \(u_j\), is
\[
 \sigma_i\sigma_j\frac{L_j}{9L_\eta}.
\]
There are exactly nine occurrences per lower key by the pair-count recurrence. Each upper tile has at most four lower children. There are at most 36 contributions per row, and their absolute values sum to one before combining equal columns. Hence \(\|Q\|_\infty\le1\) for the induced maximum row-sum norm.

Use coefficient denominator \(a=2^{30}\) and initial diagonal scale \(s=2^{32}\). Truncate *each contribution* toward zero to a multiple of \(1/a\) to get \(\widetilde Q\). Then \(\|\widetilde Q\|_\infty\le1\) and \(\|Q-\widetilde Q\|_\infty\le36/a\). Starting with \(X_0=sI\), truncate every entry of \(\widetilde Q X_i\) toward zero to an integer to get \(X_{i+1}\). Each multiplication numerator is at most \(a s=2^{62}\) in absolute value, including intermediate sums, since every input entry is bounded by \(s\). The induced norm cost of truncating the result is at most \(n\) per step. Comparing to the untruncated \(sQ^i\) gives
\[
 \|X_t-sQ^t\|_\infty\le t(n+36s/a).
\]
[weighted_powers.cpp](weighted_powers.cpp) computes the row sums of absolute values in panels of columns and takes the largest, \(Y\), with \(t=144\). Since the spectral radius of \(Q^t\) is bounded by the induced norm,
\[
 (1-\gamma_{h,h+2})^t\le\frac{Y+t(n+144)}s .
\]
The [power data](data/weighted_powers.csv) at \(h=14\) give \(Y=3\,862\,493\) and error numerator 2,380,032. To certify \(g\) in units of \(10^{-5}\), check
\[
 (Y+t(n+144))100000^t\le s(100000-g)^t .
\]
The verifier uses integer powers for this comparison and redoes the short cases by literally integrating the tiles with tuple keys.

## Using counts from the prescribed word

The empirical comparison in (6) of [the averaging argument](averaging.md) gives the multiplier
\[
 \frac{9\min c_{h+2}}{\max c_h}.
\]
[paired.cpp](paired.cpp) supplies these extrema by adding complementary orientations at the highest cut and descending. At each lower level the smallest count at least triples and the largest count at most triples, as each pair receives three contributions, with multiplicities. The [paired census](data/paired.csv) reports all the extrema, their first keys, the total number of tiles and the number of absent pairs. At \(N=24,h=12\), the multiplier is \(9\cdot116772/1066409\). If even one upper pair is absent, the comparison gives zero. This does not force the actual empirical loss to vanish.

At \(N=31,h=14\) the multiplier is \(9\cdot28\,672\,791/258\,342\,727\). [verify_weighted.py](verify_weighted.py) checks these identities and the [derived bounds](data/weighted_bounds.csv). In the direct checks it generates \(W\) and uses successive prefix sums to obtain each phase bit.

## Numerical calculation

[weighted.py](weighted.py) independently builds sparse matrices for the one-step averages, conjugating by the square roots of the weights to obtain ordinary Euclidean norms. It multiplies two consecutive maps and computes the largest eigenvalue of the resulting Gram matrix. The residual is a check on the candidate eigenpair. A small residual by itself cannot exclude a larger eigenvalue, so the [canonical](data/weighted_canonical.csv) and [classical](data/weighted_classical.csv) numerical tables are separate from the lower bounds.
