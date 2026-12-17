# Measuring error after fitting a line to the number of twos

17 December 2026 · Finite bounds

For \(W=221121\ldots\) and \(K=1W\), let \(D(n)\) be the excess of twos over ones in the first \(n\) digits. The count of twos differs from \(n/2\) by \(D(n)/2\). At every \(N=2^b\) fit to **all** prefix lengths \(1\le n\le N\), using weights \(1/n\) normalized to sum to one. Compare three root-mean-square errors, in units of one digit.

* **Fixed** uses slope \(1/2\) and an optimal intercept.
* **Fitted** uses an optimal slope and an optimal intercept.
* **Shells** uses an optimal common slope and refits the intercept on each of \(\{1\},(1,2],(2,4],\ldots,(N/2,N]\).

For example at \(N=4{,}194{,}304\) the [certified intervals](data/line_fits.csv) give the following bounds.

| Word | Fixed | Fitted | Shells |
|---|---:|---:|---:|
| \(W\) | 12.54381–12.54382 | 11.88558–11.88559 | 8.63064–8.63065 |
| \(K\) | 12.55224–12.55226 | 11.88987–11.88988 | 8.63035–8.63036 |

At \(N=2^{43}=8{,}796{,}093{,}022{,}208\) the intervals, rounded outwards, are

| Word | Fixed | Fitted | Shells |
|---|---:|---:|---:|
| \(W\) | 20,976.5308–20,976.5331 | 14,382.5497–14,382.5524 | 7,988.6500–7,988.6509 |
| \(K\) | 20,976.5249–20,976.5272 | 14,382.5464–14,382.5491 | 7,988.6500–7,988.6509 |

The optimal slope for the fitted count in \(K\) is between \(0.499999985992502\) and \(0.499999986006219\). Two complete traversals, one serial at decoder depth 22 and one split at depth 25, agree on every integer moment in all 34,816 pieces through this endpoint.

The depth-25 calculation extends through \(N=2^{51}=2{,}251{,}799{,}813{,}685{,}248\). The corresponding outward bounds are

| Word | Fixed | Fitted | Shells |
|---|---:|---:|---:|
| \(W\) | 326,787.9397–326,787.9751 | 183,186.6732–183,186.7193 | 100,399.5559–100,399.5818 |
| \(K\) | 326,787.9355–326,787.9709 | 183,186.6714–183,186.7174 | 100,399.5559–100,399.5818 |

For either word the fitted slope lies between \(0.499999998951234\) and \(0.499999998952140\). This uses 43,008 pieces, with the ending excess checked at 29 further powers of two beyond the literal comparison through \(2^{22}\). The independent serial comparison stops at \(2^{43}\). A fitted slope near one half does not settle the limit of the digit frequency.

Both the denominator and the optimized slope depend on the range. Monotonicity in the endpoint is not expected. The [divergence proof](moving_lines.md) uses none of these measured errors.

## 1. Integer moments

[The program](line_sums.cpp) divides each dyadic shell into 1,024 equal pieces, using single points for shorter shells. In the [raw table](data/line_sums.csv) the first two columns are inclusive, beginning with \([1,1]\). For a piece \([a,b]\), write \(j=n-a+1\). The next columns give \(D_W(a-1),D_W(b)\), followed by
\[
                    \sum D_W(n),\quad\sum D_W(n)^2,\quad
                    \sum jD_W(n),\quad\sum jD_W(n)^2 .             \tag{1}
\]
The second convention follows by \(D_K(n)=D_W(n-1)-1\), including the change at the two ends of each piece. In particular the sum of \(jD_W(n-1)\) is the sum of \((j+1)D_W(n)\) plus \(D_W(a-1)-(b-a+2)D_W(b)\). Use the same reindexing for the squares before subtracting one from the values.

Store local versions of (1) for individual tiles, with the discrepancy starting at zero. In appending a tile, translate every position by the previous length and every value by the current discrepancy. Expanding these polynomials needs only (1), the length and the final excess. Flipping the last color changes the signs of the odd moments only. Construct the tables recursively from the one- or two-child decompositions. In the sweep, combine groups of 16 driver digits before adding to a piece. Split a group meeting an interior boundary into individual tiles, and descend in those that cross a boundary. The parallel lanes optionally start with the [word directory](word_index.md) as a hint. All used initial phases are verified in sequence against the recomputed exits, starting at all twos. Driver digits are generated from the initial runs.

**Integer ranges.** Through depth 25 the code checks every table length is below \(2^{16}\), whole-tile absolute excess at most 128, and the sum of the peak excesses plus one at most 640. The latter bounds a partial tile by descending across at most one whole sibling per level. Thus a group has length below \(2^{20}\) and local absolute excess below 3,072. Even its sum of position times squared excess fits in signed 64 bits. In the translation formula each separate product also fits, since a new tile has length below \(2^{16}\). The narrower stored entries are checked at construction.

At the beginning of a group or smaller addition, the global absolute excess must be below \(2^{29}\). The piece length is at most \(2^{42}\) under the permitted parameters. Thus a single increment to the last moment is less than \(2^{42+20+60}\), and is nonnegative. It is added to a signed 128-bit low part kept below \(10^{36}\), with a separate carry count. The other accumulated values fit directly in signed 128 bits. Assertions are required.

## 2. The weights and the fit

The [verifier](verify_lines.py) avoids summing a separate rational denominator for every site. Put \(Q=2^{160}\). Throughout \([a,b]\),
\[
 w_-(n)=\frac{a+b-n}{Q}\left\lfloor\frac{4Q}{(a+b)^2}\right\rfloor
 \ \le\ \frac1n\ \le\
 w_+(n)=\frac{a+b-n}{Q}\left\lceil\frac{Q}{ab}\right\rceil .
\]
Indeed \(ab\le n(a+b-n)\le (a+b)^2/4\). The weights are affine in \(n\). Use them on the **nonnegative square** in
\[
       \sum\frac{(D(n)-xn-y)^2}{n}
        =\sum\frac{(D(n)-y)^2}{n}
                -2x\sum(D(n)-y)+x^2\sum n.                         \tag{2}
\]
The last two terms are left exact. This gives lower and upper quadratic forms using only (1). Minimize each by eliminating its intercept, or each shell's intercept separately, then optimizing the common slope unless it is fixed at zero. The coefficient of the squared slope is checked positive when optimized. The lower minimum can be clipped at zero. Divide by four to convert to counts, then bound the normalization by summing the two weight bounds. Take square roots rounded outward. The error columns in the table have units of \(10^{-8}\).

The last two columns bound the optimal slope for the common-intercept count fit **minus one half**, in units of \(10^{-15}\). If the lower form after eliminating the intercept is \(L+A(x-x_0)^2\), and the upper minimum is \(U\), the true optimizer satisfies \(|x-x_0|\le\sqrt{(U-L)/A}\). Use \(x/2\) to convert to the stated count slope. The third column reports the same reference endpoint \(D_W(N)\) in both rows.

## 3. Checks

The [replay guide](REPRODUCE.md#mean-square-linear-fits) gives the commands. The extended Python check constructs both words separately and compares all six statistics or their shifted versions through \(2^{22}\). It verifies containment of the true weighted solutions using exact site-by-site fractions at the first nine endpoints for each word. The optional index comparison rechecks larger endpoint excesses separately. Equality of endpoint sums alone would not verify the internal moments.
