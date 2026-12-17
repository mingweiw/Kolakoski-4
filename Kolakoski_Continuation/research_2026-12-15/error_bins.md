# A lower bound for the error entropy of every line at once

17 December 2026 · Finite certificates

Take a prefix length \(n\) with probability proportional to \(1/n\) in the shell \(P<n\le 2P\), \(P=2^b\). For \(V=W=221121\ldots\) or \(V=K=1W\), put \(S_V(n)=\sum_{i<n} V_i\). The statistic here is the entropy in bits of the integer
\[
                  Y=\lfloor S_V(n)-rn-c\rfloor .
\]
The **lower** bounds apply simultaneously to every real slope and intercept. The last column gives a comparison with a particular line, \(r=3/2,c=0\) on \(W\), or equivalently slope \(1/2\) for the count of twos. All numbers are rounded outwards.

| \(b\) | Prefix lengths | All lines on \(W\) | All lines on \(K\) | Half-slope comparison on \(W\) |
|---:|---:|---:|---:|---:|
| 15 | 32,769–65,536 | 1.8801 | 1.8798 | 4.4117–4.4160 |
| 16 | 65,537–131,072 | 2.7207 | 2.7205 | 3.9669–3.9708 |
| 17 | 131,073–262,144 | 3.0600 | 3.0599 | 5.0550–5.0597 |
| 18 | 262,145–524,288 | 3.2234 | 3.2234 | 4.4269–4.4312 |
| 19 | 524,289–1,048,576 | 3.8012 | 3.8012 | 5.6770–5.6822 |
| 20 | 1,048,577–2,097,152 | 4.1089 | 4.1089 | 5.6065–5.6116 |
| 21 | 2,097,153–4,194,304 | 5.4523 | 5.4523 | 6.7935–6.7994 |
| 22 | 4,194,305–8,388,608 | 5.2790 | 5.2790 | 6.7291–6.7349 |
| 23 | 8,388,609–16,777,216 | 6.1182 | 6.1182 | 7.7226–7.7291 |
| 24 | 16,777,217–33,554,432 | 6.5200 | 6.5200 | 8.3114–8.3184 |
| 25 | 33,554,433–67,108,864 | 6.0470 | 6.0470 | 7.4727–7.4791 |
| 26 | 67,108,865–134,217,728 | 7.1256 | 7.1256 | 9.1679–9.1754 |
| 27 | 134,217,729–268,435,456 | 7.2526 | 7.2526 | 9.4926–9.5004 |

The [entropy table](data/error_entropy.csv) uses millionths of a bit. These estimates need no asymptotic assumption. The [divergence theorem](entropy_lines.md) is a separate argument over ranges of unbounded endpoint ratio. An individual shell has ratio less than two.

## 1. Bounding the collision probability

Work first on \(W\). Write \(V=4096P\) for the weight scale in this section, \(w_n=V/n\), \(a_n=\lfloor w_n\rfloor\), \(c_n=\lceil w_n\rceil\) and \(L=\sum a_n\). Let \(B=2^{\min(10,b-1)}\), \(g=P/B\). Each residue class modulo \(g\) contains \(B\) sample points. If \(p_k\) are the bin probabilities, Cauchy–Schwarz across the \(g\) classes gives
\[
  \sum p_k^2\le\frac{g}{L^2}
     \left[\sum c_n^2+
      2\sum_{t=1}^{B-1}\sum_{P<n\le2P-tg}
       c_nc_{n+tg}\mathbf1_{\{Y(n+tg)=Y(n)\}}\right].                \tag{1}
\]
Indeed first sum the upper weights in each class for each output bin, then bound the square of their sum by \(g\) times the sum of squares. Shannon entropy is at least \(-\log_2\sum p_k^2\) by Jensen's inequality.

Set \(D(n)=2S_W(n)-3n\) and \(s=g(r-3/2)\). As \(g\) is even, \(z=(D(n+tg)-D(n))/2\) is integral. If the bins coincide then \(|z-ts|<1\), independently of \(c\). For each \(t\) let \(H_t(z)\) sum \(c_nc_{n+tg}\) over the pairs at this lag with the indicated \(z\). Then the inner sum is bounded by
\[
                      \sum_{|z-ts|<1} H_t(z).
\]
Immediately to the right of a rational point \(s=k/t\) this contribution is \(H_t(k)+H_t(k+1)\). Its change across the point is \(H_t(k+1)-H_t(k-1)\). At the point itself it cannot exceed either neighboring value. Sort all these changes by exact rational value, grouping ties, and keep the maximum running sum over the open intervals. This tests **one common slope for all lags**. Summing the maxima for each lag separately is also valid but weaker.

Let \(C\) be \(g\) times the diagonal sum plus twice the maximum off-diagonal sum inside the brackets in (1), with \(g\) multiplying the whole bracket. Then the bound for \(W\) is \(C/L^2\). For \(K\) use \(S_K(n)=1+S_W(n-1)\). Its common positions have the same bins for a shifted intercept on \(W\), with smaller weights. Drop the last position of \(W\), and allow one extra position of upper weight at most 4096 at the beginning. The triangle inequality for the Euclidean norm of the unnormalized bin masses bounds the collision probability for \(K\) by
\[
                  \big(\lfloor\sqrt C\rfloor+1+4096\big)^2/L^2 .
\]

## 2. What the files contain

The [sweep ledger](data/error_bins.csv) records \(B\) under the column K and \(g\) under gap. The minimum and maximum are for \(D\). The lower and upper total weights and the diagonal sum follow. Peak is the common maximum and free is the sum of separate maxima. The numerator and denominator give the left endpoint of the first open interval reaching the peak, using the smallest lag with a nonzero change among equal rational events. When \(B=1\) the endpoint convention is \(0/1\). The last column is a 64-bit checksum of the lag histograms in increasing order, including zeros. The [source](error_bins.cpp) specifies the exact range.

The code permits \(b\le27\). Each weight is at most \(2^{12}\) and fewer than \(2^{36}\) unordered pairs are used. Thus the total pair weight is below \(2^{60}\), including when each lag takes its own maximum. The partial sums at a tied rational point also fit, since each individual lag contributes either its old or its new amount. The program bounds the range of \(D\) by 100,000 and compares breakpoints by signed 64-bit cross products. The [Python verifier](verify_error_bins.py) uses unrestricted integers after the sweep.

For the comparison line, the [reference file](data/error_hist.csv) reports each occupied bin of \(\lfloor D(n)/2\rfloor\), its number of observations and lower and upper weights \(l_k,u_k\). With \(U=\sum u_k\), the entropy is bounded below and above by
\[
        U^{-1}\sum l_k\log_2^+(L/u_k),\qquad
        L^{-1}\sum u_k\log_2(U/l_k).
\]
Here \(\log^+\) takes the positive part. The verifier removes powers of two and bounds the logarithm on \([1,2]\) by fourteen terms of the series for \(2\operatorname{arctanh}((x-1)/(x+1))\) with an explicit remainder and integer rounding.

## 3. Cross-checks

There are two word generators. The first produces the run-fixed word \(W\) in packed bits. The other starts from \(K\) and drops its first letter. It also processes the pairs in reverse order. The Python checker groups literal pairs by residue before accumulating the two endpoints of each open interval. Its extended test compares every field through \(b=12\), covering 3,491,158 unordered pairs. The independent finite checks of the [crossing estimate](entropy_transfer.md#1-how-far-can-an-interval-move-in-value) cover 88,572 short walks and test translated histograms with integer gaps up to \(10^{100}\). See the [commands](REPRODUCE.md#error-histograms).
