# One forward count at a randomly chosen height

17 December 2026 · Proposed proof for review

Write \(K=1W=122112122\ldots\), \(q=3/2\), \(D_h=2\cdot3^h\). Choose a site uniformly from the first \(m=D_N\) sites of \(W\) and independently choose \(h\) uniformly from \(\lceil N/2\rceil,\ldots,N\).

**Experiment.** From each start, read up to \(\lfloor6q^h\rfloor\) digits, stopping earlier if \(h\) trimmed run derivatives leave a singleton. A derivative lists run lengths and drops exposed singletons at both ends. Include the entire stopped string in comparing two starts. Only the starts are restricted to the sample. Let \(M\) be the number of starts with the same string as the chosen one, including that start. Put
\[
                   Z=\frac{D_h}{m}M=3^{h-N}M.
\]

**Theorem 1.** A sufficient condition for the ordinary density of twos in \(K\) to tend to \(1/2\) is that \(Z/N\) be tight. Equivalently it suffices that
\[
                \lim_{A\to\infty}\limsup_N
                        \Pr\{Z>AN\}=0 .                             \tag{1}
\]
The same conclusion holds if comparisons use only the aligned block of \(D_h\) starts containing the chosen site, with \(Z=M\) in this version. One can also replace the displayed range by any \(k_N\to\infty\) distinct heights in \([1,N]\) and replace \(N\) by \(k_N\) in (1).

Thus a **linear** bound in probability is enough over a band. The [single-height test](persistent_marks.md) instead uses \(h=N\) alone with the smaller scale \(N/\log(N+1)\) and convergence to zero. The new proof also has an implication at just one height, given below. None of the growth conditions is proved for the classical sequence.

**Theorem 2.** There is a version using ordinary substrings. Keep the full sample for comparisons and write
\[
   S(t)=\sum_{i<t} W_i,\quad T_{N,h}=\min\{t:S^h(t)\ge D_N\},\quad
   l_{N,h}=\min\big(\lfloor q^h\rfloor,\lceil D_N/T_{N,h}\rceil\big).
\]
Use the next \(l_{N,h}\) digits at every start, with no stopping condition. Then (1) and its \(k_N\) version still suffice. One can use just \(\lfloor q^h\rfloor\) under the further condition that \(q^hT_{N,h}/D_N\) is tight over the choice of height. The [prefix calculation](plain_substrings.md) uses only the first \(D_N\) digits to compute \(T_{N,h}\).

## 1. A sum independent of the observed prefix

For the stopped experiment allow any cap \(1\le l\le Cq^h\), with \(C\ge1\) fixed. Write
\[
      \Xi(m)=\frac1m\max_{0\le a\le m}
                       \left|\sum_{x<a}(2W_x-3)\right|,
         \qquad \epsilon_h=\frac{1+2^h}{D_h}.
\]
At a single height use \(Z_h\) for the observed normalized count in either version. There are nonnegative numbers \(F_h(C)\), independent of \(N\) and all measurements, such that
\[
 \begin{aligned}
   \Xi(D_N)&\le\epsilon_h+\sqrt{F_h(C)\,E Z_h},\\
   \Xi(D_N)&\le\epsilon_h+3\Pr(Z_h>A)+\sqrt{A F_h(C)}
                                           \qquad(A>0),\\
   \sum_{h\ge1} F_h(C)
     &\le 18\big[7(1+\log(16C/3))+11\log6\big].                    \tag{2}
 \end{aligned}
\]
Here \(1\le h\le N\). The bound also controls the full-sample version on an arbitrary interval of starts, replacing the initial and final omissions by at most two partial tiles and site zero.

A useful consequence at **one height per prefix** is
\[
  \boxed{\qquad
   \sum_{N\ge1}\frac{(\Xi(D_N)-\epsilon_N)_+^2}{E Z_N}<\infty .
   \qquad}                                                        \tag{3}
\]
This removes the distinct-string assumption for the series in the [earlier estimate](single_count.md). Even if only \(Z_N/N\) is tight at \(h=N\), for each \(\delta>0\)
\[
                \sum_{\{N:\Xi(D_N)>\delta\}}\frac1N<\infty.         \tag{4}
\]
Indeed choose \(A=c_\delta N\) with the tail cost eventually below \(\delta/3\). Each sufficiently large exceptional \(N\) costs at least \(\delta^2/(9c_\delta N)\) in (2). For example the set of ordinary prefix lengths \(n\) where the fraction of twos differs from one half by more than any fixed \(\eta>0\) then has finite sum of \(1/(n\log n)\) for \(n\ge2\). Group \(D_N/3\le n\le D_N\) and use \(|\sum_{x<n}(2W_x-3)|/n\le3\Xi(D_N)\). The one extra initial 1 has vanishing effect. These statements permit infinitely many exceptional heights.

## 2. A truncated length estimate

First use the shifted tiles of the [one-count proof](single_count.md). Their cuts are iterates of \(P(t)=S(t)-1\) for \(t\ge1\), so they partition the positive sites. A type consists of a seed digit and \(h\) entering colors. At each integration with alternating colors \(c\), a digit \(d\) produces \(3-c\) followed by \(d-1\) copies of \(c\). A slot specifies the type and a site in its output. We use three elementary facts proved there.

* There are \(D_h\) slots. Each slot of depth \(j\le h\) has exactly \(3^{h-j}\) lifts at depth \(h\). Under uniform slot sampling the slot of the containing smaller tile is therefore uniform.
* A slot of depth \(h\) determines the stopped string at height \(h\). The uncapped stopping endpoint is at least the end of the containing tile.
* Choose a seed and all entering colors fairly and independently. At depth \(i\) write \(X_i=L_i/q^i\) for normalized length and \(U_i\) for the mean sign \(2d-3\) of a digit in the output. Then \(X_0=1\), and given the bits preceding the final orientation, the next length factor is \(1\pm|U_i|/3\) with equal probabilities. At zero the hidden orientation is the seed itself. Uniform slot probabilities give density \(X_i\) on types relative to fair sampling.

The first and third facts also hold for ordinary tiles using \(S\), in which \(d\) produces \(d\) copies of \(c\). For either convention let
\[
            g_i(R)=E_{\rm slot}[U_i^2{\bf1}_{\{X_i\le R\}}].
\]
We claim that for \(R\ge1\)
\[
                      \sum_{i\ge0}g_i(R)
                         \le18(1+\log(4R/3)).                    \tag{5}
\]
To prove it put \(A=4R/3\) and take the nonnegative concave function
\[
      f(x)=
      \begin{cases}
        x(1+\log(A/x)),&0<x\le A,\\
        A,&x>A .
      \end{cases}
\]
For \(X_i\le R\) both children are in the first range. The conditional drop of \(f\) under fair sampling is \(X_i G(U_i/3)\), where
\(2G(t)=(1+t)\log(1+t)+(1-t)\log(1-t)\).
Since \(G''(t)=1/(1-t^2)\), the drop is at least \(X_i U_i^2/18\). Everywhere else the conditional drop is nonnegative. Sum from \(f(1)\) and use the density formula. This proves (5) without a uniform integrability or second moment assumption.

## 3. Placing the digit sum on sites where it can be charged

Fix \(h\) and cap \(l\). We assign a real number \(Y(x)\) to each positive site, with three properties.
\[
  |Y(x)|\le3,\quad
  \sum_{x\in T} Y(x)=\sum_{x\in T}(2W_x-3)
       \text{ on each complete }h\text{-tile }T,\quad
  E\frac{Y(x)^2}{Z_h(x)}\le F_h(C).                               \tag{6}
\]
Take \(Y(0)=0\). When bounding the expectation we can use any subset of sites. In one comparison block of length \(m'\), including the case \(m'=D_N\), the normalized count is \(D_h M/m'\). The sum of \(1/M\) on any one label is one. Thus if slots at depth \(j\) determine the label on the sites being charged, with squared weight bounded by a function \(b\) of that slot, their contribution to the block average of \(Y^2/Z_h\) is at most
\[
              \frac1{D_h}\sum_{\text{slots at }j} b
                     =3^{j-h} E_{\rm slot,j} b.                  \tag{7}
\]
The label need not determine the slot. Each set with a given slot is contained in a label class. Charges in different blocks can be averaged. The blocks need not be aligned with tiles.

In a tile \(T\) write \(L\) for length and \(X=L/q^h\). When \(L<4l\), take \(Y\) constant and equal to the mean sign of the tile. By (7) the cost is at most \(g_h(4C)\).

Otherwise take the unique \(r\ge1\) with \(4^r l\le L<4^{r+1}l\). We have \(r<h\) since \(L\le2^h\) and \(X<4^{r+1}C\). Partition into at most \(2^r\) tiles of depth \(j=h-r\). Every such tile has length \(L'\) and mean sign \(u\) satisfying
\[
                    L'/q^j\le q^r X < 4C\,6^r=:R_r .
\]

**Long pieces.** If \(L'\ge2l\), place the entire signed sum \(L'u\) equally on the first \(L'-l+1\) sites, setting it to zero elsewhere. Call this contribution \(Y_1\). Its magnitude is at most \(2|u|\). At those sites all \(l\) digits are in the piece, hence stopping earlier is impossible. The depth-\(j\) slot determines this label. For each possible smaller tile the sum of squares of these weights is at most \(2L'u^2\). By (7) at depth \(j\), the cost for this \(r\) is at most \(2\cdot3^{-r}g_j(R_r)\).

**Short pieces.** Their total length is at most \(2^{r+1}l\le 2^{1-r}L\). Place their combined signed sum **uniformly over the entire tile \(T\)**, including the long pieces. This gives a constant contribution \(Y_2\) with
\[
          |Y_2|\le1,\qquad
          Y_2^2\le 2^{1-r}\sum_{\text{short pieces}}\frac{L'}L u^2 .
\]
The full depth-\(h\) slot determines this contribution and the label. Apply (7) at depth \(h\) and average the right side over uniform slots. The smaller slot is uniform by projection. Dropping the restrictions of shortness and membership in the selected class, while retaining \(L'/q^j\le R_r\), gives cost at most \(2^{1-r}g_j(R_r)\).

Now \(Y=Y_1+Y_2\) on the tiles with \(L\ge4l\). Bounding its square by twice the sum of the two squares proves (6) with
\[
     F_h(C)=g_h(4C)+\sum_{r=1}^{h-1}
          \big(4\cdot3^{-r}+2^{2-r}\big)g_{h-r}(4C\,6^r).          \tag{8}
\]
Including the coefficient one at \(r=0\), the coefficients sum to 7 and their first moment is 11. Apply (5) to get the series bound in (2).

Removing site zero and the last partial tile in any prefix costs at most \((1+2^h)/D_N\). On the complete tiles use (6). The average of \(|Y|\) is at most \(\sqrt{F_h(C)E Z_h}\) by Cauchy–Schwarz. Alternatively discard \(Z_h>A\) at cost at most three times the discarded fraction and use Cauchy–Schwarz on the rest. This proves the two finite bounds.

## 4. Averaging over the selected heights

Choose any set of \(k=k_N\) distinct heights in \([1,N]\) and use its uniform law. Fix \(c>0\) and apply the second estimate in (2) at each height with \(A=ck\). For any integer \(H>0\), use only the trivial bound of one below \(H\). Averaging gives
\[
       \Xi(D_N)\le \frac Hk+\sup_{h\ge H}\epsilon_h+
             3\Pr(Z>ck)+\sqrt{c\sum_{h\ge H}F_h(C)}.               \tag{9}
\]
For the square root apply Cauchy–Schwarz across the chosen heights. Make the limiting tail cost small by increasing \(c\), then choose \(H\) large and let \(N\to\infty\). This proves Theorem 1 including the case \(k\) comparable to \(N\). The maximum in \(\Xi\) handles all intermediate prefix lengths.

For a mean version, let \(\mathcal H_N\subset[1,N]\) consist of any tested heights. Another sufficient condition is
\[
    \lim_{H\to\infty}\liminf_{N\to\infty}
           \sum_{\substack{h\in\mathcal H_N\\ h\ge H}}
                          \frac1{E Z_h}>0 .                       \tag{10}
\]
Indeed (2) bounds the sum times \((\Xi(D_N)-\sup_{h\ge H}\epsilon_h)_+^2\) by the tail of the convergent series. No control of the very largest means in the set is necessary.

## 5. Keeping the comparison length fixed

For Theorem 2 use ordinary tiles. Use the length \(l=l_{N,h}\) from the statement and apply the construction of §3 at depth \(h+d\) with \(d\ge0\) fixed. There is room to use this depth even when it exceeds \(N\). Its last partial tile costs at most \(2^{N+d}/D_N\). The same \(C=1\) works since \(l\le q^h\).

Exclude the last \(l\) sites of each depth-\((h+d)\) tile when charging by slots. On the rest, the entire ordinary label is determined by this slot. The construction using smaller slots on long pieces still works. The normalization of the match count is at the **original** \(h\), so the bound in (6) becomes \(3^d F_{h+d}(1)\) on the retained sites, with \(g\) computed for ordinary integration.

The excluded fraction is at most \(lT_{N,h+d}/D_N\). The absence of three successive ones gives \(S(t)\ge(4t-2)/3\). Taking the ceiling inverse \(d\) times gives
\[
             T_{N,h+d}\le (3/4)^d T_{N,h}+6 .
\]
Since \(l T_{N,h}\le2D_N\), exclusion costs at most \(6(3/4)^d+18q^N/D_N\) in the average of \(|Y|\). Apply (9) with the new summable series at each fixed \(d\). Let \(d\) increase after taking the limit in \(N\). This proves the calibrated version.

If \(l=\lfloor q^h\rfloor\), first discard the heights with \(q^hT_{N,h}/D_N>B\), at cost their probability in (9). On the rest replace the factor 2 in the exclusion estimate by \(B\). Make the discarded probability small with fixed \(B\) before increasing \(d\). This proves the last assertion of Theorem 2.

## 6. Checks

The [verifier](verify_band_counts.py) uses rational arithmetic to test the two allocations, the projection to smaller slots and the energy bounds. It also compares direct stopped-string counts in the classical row with both comparison regions. The [table of means](data/band_counts.csv) records the two experiments as exact fractions. In these finite tests all the uncapped labels fit the cap. Indeed the [cap summary](data/capped_words.csv) verifies this over all slots and over samples including the exceptional starting site zero. Thus the [uncapped pair sums](stopped_measurements.md) can be used. For height \(h\) use \(D_h Q_{h,N}/D_N^2\) globally and \(Q_{h,h}/D_N\) within aligned blocks. Average the results over the heights.

| \(N\) | Starts | Heights | Global mean \(Z\) | Block mean \(Z\) |
|---:|---:|---:|---:|---:|
| 4 | 162 | 2–4 | 1.252401 | 1.473251 |
| 8 | 13,122 | 4–8 | 1.390453 | 1.858863 |
| 12 | 1,062,882 | 6–12 | 1.204942 | 1.957941 |
| 16 | 86,093,442 | 8–16 | 1.164231 | 1.989242 |
| 18 | 774,840,978 | 9–18 | 1.149258 | 1.994936 |
| 19 | 2,324,522,934 | 10–19 | 1.150830 | 1.997841 |
| 20 | 6,973,568,802 | 10–20 | 1.137062 | 1.999570 |
| 21 | 20,920,706,406 | 11–21 | 1.136449 | 1.999481 |

The global comparison uses more starts and applies the factor \(3^{h-N}\) before averaging. Each local comparison uses exactly \(D_h\) starts without a scaling factor. Finite agreement leaves (1) open.
