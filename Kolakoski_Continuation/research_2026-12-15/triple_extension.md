# Three equal blocks through outer lag 1,536

17 December 2026 · Proposed proof with finite inputs

Suppose that three equal length-\(n\) blocks start at \(x,x+a,x+p\), with \(0<a<p\). Work in the full smooth language. Every upper bound on the lengths also applies in \(K=122112\ldots\) and \(W=221121\ldots\).

**Conclusion.** With \(p\le50n\), the largest possible \(n\le10^{12807}\) is **105,228**, in each of the three settings. The span is 4,919,783. An example begins at \(x=3\,234\,507\,896\,193\,233\) in \(W\), with \(a=4\,171\,563\). Add one to \(x\) in \(K\), indexing from zero. See the [direct digit checks](triple_spans.md) and [saved positions](data/triple_hits.csv).

For **every** \(n>5\,222\,188\), with no upper cutoff,
\[
                  p>227.10\,n^{19486/19487}.                       \tag{1}
\]
The exponent is strictly less than one. Neither statement proves a linear lower bound as \(n\) tends to infinity.

## 1. Longer drivers

Use the [descent and containment proof](triple_returns.md). For \(n\ge74\,438\) the copies descend through \(j\ge24\) integrations to a singleton or an unequal pair. Their tracked cuts have equal colors at each step. The final distance \(d\) between the outer starts in the top row is even.

Keep the rational bounds \(\ell=1.499984389662743,\ u=1.500015600271525,\ Y=6.663905\) from that proof. Consider \(d\ge1538\). The [height-17 charge](data/image_charge.csv) applied to the first 1,538 letters gives length at least
\[
  \left\lceil\frac{1538\cdot990\cdot3^{17}-532\,729\,814\,330}{1000\cdot2^{17}}\right\rceil
  =1\,496\,115
\]
after 17 complete integrations. Applying [the interval calculation](interval_bounds.md) as in §3 of the descent proof gives \(p\ge X\ell^j\) with \(X=1513.405563\). Since \(n\le Yu^j,\ \ell^{19487}>u^{19486}\) and \(X/Y>227.10\), this implies (1) throughout this case.

## 2. All remaining cases

For each even \(d\le1536\) enumerate all smooth words \(v\) of length \(d+1\) with equal endpoints. Record the positions \(0,f,d\) with the same seed and the same list of 24 incoming colors, modulo the two high bits as in the [earlier enumeration](triple_spans.md). A second interior return would require treating multiple values of \(f\). Every positive case here has exactly one.

The [driver traversal](triple_driver.cpp) grows smooth words one letter at a time. In each row appending a digit can complete a double run or expose a formerly terminal singleton. In those cases append 2 or 1 respectively to the trimmed derivative. Reject a third equal letter in any row. If neither event occurs, the derivative stays fixed. This tests every legal child, restoring all affected lengths on return. Every even endpoint count in the [audit](data/triple1536_audit.csv) can be checked against the complexity recurrence before the equal-end test. At length 1,537 there are 21,765,106 words.

For clarity, the implementation starts at height ten. Each of the 256 reduced lists is transported to every six-letter boundary. A lookup covers the last zero, two or four letters. Each even endpoint with the initial digit is tested for return of the whole list. To do this the remaining suffix transport is inverted on the starting list and compared with the boundary value. A single-digit transport is triangular with diagonal bits unchanged apart from a flip depending on strictly lower bits, hence invertible. For each starting list a stack contains exactly the earlier positive returning cuts on this branch. Thus an endpoint match with a nonempty stack has all its candidate interior positions.

Pass from height \(k-1\) to \(k\) by trying both values of the next retained bit. At each block boundary the new last bit changes by the parity of the length after \(k-1\) integrations of that block. This only uses the first \(k-2\) colors. Test the new bit at the endpoint and filter the earlier returns by the same test at their cuts. A deleted position can never return at a greater height. This inductive test yields all endpoint events with an interior return at height 24. The first 512 even lags agree both with the earlier list and with the independent weighted return calculation. The remaining 256 lags use this exhaustive traversal. The larger independent enumeration is a separate check.

There are **40,480** [driver and list pairs](data/triple1536_cases.csv.gz) at 498 lags on 15,920 words. The pair seed is allowed on 11,644 inputs. As before, two methods give the same [lift tree](data/triple1536_lift.csv.gz) and consistent [gap lengths](data/triple1536_images.csv.gz). The counts by height from 24 through 35 are
\[
  40480,\ 20436,\ 10084,\ 5004,\ 2472,\ 1320,\ 620,\ 236,\ 108,\ 48,\ 20,\ 8.
\]
Each of the eight last cases has one odd final gap and cannot lift. Restoring the penultimate bit produces 161,672 [guard calculations](data/triple1536_windows.csv.gz). The [height table](data/triple1536_spans.csv) records the extremes. Among these cases with \(p\le227.10 n\), none has capacity above 5,222,188. This finishes (1).

## 3. Reading the results

For each \(k\) below put \(e=\lfloor19487\log_{10}(227.10/k)\rfloor\). Integer comparisons in the [checker](verify_triples.py) certify the floor. On \(74\,438\le n\le10^e\), a triple with \(p\le kn\) must have \(d\le1536\) by §1. The numbers count distinct spans attainable in **some** such length. The last two columns exhibit the maximum length and an attaining span in the smooth language.

| \(k\) | \(e\) | Spans | Maximum \(n\) | Span at maximum |
|---:|---:|---:|---:|---:|
| 46 | 13,513 | 0 | none | none |
| 47 | 13,331 | 4 | 105,228 | 4,919,783 |
| 50 | 12,807 | 12 | 105,228 | 4,919,783 |
| 55 | 12,001 | 16 | 105,546 | 5,351,037 |
| 60 | 11,264 | 48 | 371,402 | 22,204,879 |
| 100 | 6,941 | 320 | 371,402 | 22,204,879 |
| 150 | 3,510 | 2,231 | 1,070,159 | 156,114,429 |
| 165 | 2,703 | 3,822 | 2,315,991 | 377,003,340 |
| 200 | 1,075 | 9,438 | 3,656,792 | 624,778,652 |
| 226 | 41 | 16,594 | 3,984,123 | 836,565,379 |

The [full ratio table](data/triple1536_limits.csv) and [gap table](data/triple1536_gaps.csv) give the detailed answers. For each gap row \((p,a,b,m)\) keep exactly the lengths in \([\max(74\,438,\lceil p/k\rceil),\min(m,10^e)]\). The earlier gap table is recovered by keeping \(100p\le15114m\). These tables give existence in a smooth word. The [witness checks](verify_triple_hits.py) address the separate question of actual occurrence in the prescribed word.

The [minimum-span table](data/triple1536_records.csv) has 95 records. On a row with length range \([l,r]\) the stated span is an upper bound in the smooth language. It is exact from the column **exact_from** through \(r\). To check the lower bound, rule out every omitted height \(j\) by \(p\le X\ell^j\) or by \(n\) exceeding the maximum possible capacity at \(j\). From height 36 on the first condition alone suffices. Smaller spans from listed cases are excluded by sorting on span and retaining successive capacity records.

This proves exact minima at 8,799,357 of the 9,237,800 lengths from 74,438 through 9,312,237. The intervals **4,138,684–4,314,091** and **6,208,171–6,471,205** retain only upper bounds. The table is exact at all lengths before the first gap. The [reproduction instructions](REPRODUCE.md) cover both generations of files.
