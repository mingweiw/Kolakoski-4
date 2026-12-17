# Exact window distributions in a classical prefix

15 December 2026

The [coverage calculation](coverage.md) asks whether a word occurs. Retaining counts allows us to compare the empirical frequencies of **all** smooth words with their canonical probabilities, giving an exact total variation distance, a Pearson statistic and a pair count at every length in the certified range. The underlying word is fixed. Independent samples appear only in the interpretation of some ratios.

Let \(D=D_N=2\cdot3^N\) and \(1\le n\le D\). In the prefix of length \(D\) in \(W=221121\ldots\) or \(K=1W\), take all \(M=D+1-n\) complete windows of length \(n\). Count overlaps. For a smooth word \(v\) let
\[
       C_v=\#\{\text{these windows equal to }v\},\qquad
       E_v=D\rho[v],\qquad \widehat\rho[v]=C_v/M .
\]
The two denominators matter. The [cylinder rule](renyi.md) gives \(E_v=3^{N-h}\) for a singleton terminal at height \(h\), and twice that value for an empty terminal. The upper height \(H\) of the search is at most \(N\), so these are integers. Only the final normalization of a statistic uses \(M\).

**Measured first crossings.** At \(D_{33}=11\,118\,121\,133\,111\,046\), in both \(W\) and \(K\), the first length with total variation **at least** the indicated level is as follows.

| TV level | First length | TV level | First length |
|---:|---:|---:|---:|
| .0001 | 5,646 | .005 | 101,561 |
| .0005 | 18,481 | .01 | 168,295 |
| .001 | 30,938 | .05 | 553,844 |
| .002 | 51,212 | .10 | 920,982 |

We compare [exact fractions](data/window_thresholds.csv) at every length up to 1,001,871, without assuming monotonicity. For lengths 592,936 through 1,001,871 in both words the Pearson statistic in (3) stays within one part in ten thousand of the independent-draw expectation. See the [last failures](data/pearson_intervals.csv) and the [limits of that comparison](sampling_test.md).

## 1. From a single count array to every height

Write \(S(p)=\sum_{i<p}W_i\). At height \(j\) keep counts of digit-and-phase keys over the driver cuts \(p\ge0\) with \(S^j(p)\le D\). Include the cut at equality. A [word of the code](coverage.md) with minimum length \(m\), margin \(g\), optional left and right extents \(A,B\), and offsets \(x,y\), occupies the interval
\[
               [z+\sigma-g-x,\ z+\sigma-g+m+y),\qquad z=S^j(p),
\]
with \(\sigma=0,1\) for \(W,K\) respectively. No cut with \(z>D\) can contribute. At \(j\ge1\) every word has a site to the right of its terminal cut, including the empty-terminal case. For each singleton code take its key count. For an empty terminal add the two key counts at the phase.

[The scanner](coverage.cpp) gives the top counts excluding the eleven reserved positions. Restore all of them, then subtract those beyond \(D\). At every lower step form the counts of **both** child positions of all current tiles before trimming. For a lower key \(k\) let \(P(k)\) be its predecessor under the one-digit phase permutation with its seed unchanged. Its untrimmed count is
\[
                 c'(k)=c(2k)+c(2k+1)+c(2P(k)+1).
\]
Indeed the first two terms give the first child, and the last term gives the second child of a double. To go backwards, reverse every run and flip every entering color, advance once and flip back. This is the inverse rule checked by [the endpoint replay](verify_ranges.cpp). Discard any child starting after \(D\) and repeat. The last parent can contribute at most one excess child. The widths of both children sum to the width of that parent.

At any height only the **first three and last four** driver positions in the trimmed list need corrections for the ends. For every other key there is room for three neighboring letters on either side, including room for the one-site shift to \(K\). A margin of three letters expands to at least four sites before losing at most one site per step. Four consecutive driver letters contain a 2, so expanding the final four always produces at least five and leaves at least four after trimming. This lets us carry the same amount of boundary information down the tree. At height zero the count includes the digit at site \(D\). Remove it for \(W\), then replace site \(D-1\) by a 1 to obtain \(K\).

For each affected code partition its rectangle of offsets at the inequalities
\[
             x\le z+\sigma-g,\qquad y\le D-z-\sigma+g-m
\]
from the relevant boundary cuts. On every resulting subrectangle the true count is constant. Subtract the old contribution and add the corrected one. This accounts for all simultaneous edge visits, even several with the same phase. The denominator \(E_v\) is constant across the entire code.

## 2. Summing at all lengths at once

A rectangle with sides \(a+1,b+1\) whose first word length is \(l\) contributes its statistic once per point on each diagonal. Its second differences in the length variable amount to four updates
\[
                 (l,+1),\ (l+a+1,-1),\ (l+b+1,-1),\
                           (l+a+b+2,+1).                         \tag{1}
\]
Use these updates for any additive statistic of the counts and target masses. Integrating twice from zero recovers the entire profile.

[The C++ sweep](prefix_law.cpp) computes the side lengths by a dynamic program. At a cut it keeps, on the right, three lengths for the added flank. These are the minimum starting with an exposed 1, the minimum starting with an exposed 2, and the maximum. At each integration the first minimum must include the guard, the second omits the guard, and the maximum includes it. In the two cases with a guard, add the remaining literal width of that guard, then continue beyond it with the advanced phase. Without a guard continue at the same cut with the complementary exposed digit. The left table is obtained by using the flipped colors in the reversed direction. Complementing the very last output leaves all lengths unchanged, so each pair of orientations shares these values.

On every diagonal two checks are
\[
                     \sum_v C_v=M,\qquad \sum_v E_v=D .
\]
A third check compares the number of points with the [independent strong-word count](complexity.md). On the range reported here
\[
                             (n-1)E_v<D
\]
for every word. This is checked even at the largest length of each contributing code. For \(n=1\) the target count \(M\rho[v]\) equals \(E_v\). For \(n>1\) it lies strictly between \(E_v-1\) and \(E_v\). Thus the words strictly below their true target are exactly those with \(C_v<E_v\). Put
\[
             U=\sum_v (E_v-C_v)_+,\qquad V=\sum_{C_v<E_v}E_v .
\]
The total shortage after true normalization gives the exact distance
\[
 \boxed{\displaystyle
        \|\widehat\rho-\rho_n\|_{\rm TV}
                    =\frac{D U-(n-1)V}{D M}.}                   \tag{2}
\]
The missing count and the total \(E_v\) over words of count zero are accumulated separately. The latter divided by \(D\) is a lower bound for (2). Replacing \(W\) by \(K\) exchanges just one of the \(M\) windows, so the distances differ by at most \(1/M\).

## 3. Repeated words and an independent-sample comparison

The second output has four integer statistics
\[
 Z=\sum_v E_v^2,\quad R=\sum_v C_v^2,\quad
 V_2=\sum_v C_v E_v,\quad B_2=\sum_v (D/E_v)\,C_v^2 .
\]
In particular \(R-M\) counts **ordered pairs of distinct starts** at which the length-\(n\) words agree. The weighting in \(B_2\) charges large numbers of repetitions of a low-probability word more heavily. With \(P(n)\) the total number of smooth words, Pearson's statistic and the divergence are
\[
 \boxed{\displaystyle
    X^2=\sum_v\frac{(C_v-M\rho[v])^2}{M\rho[v]}=\frac{B_2-M^2}{M},
 \qquad \chi^2(\widehat\rho\Vert\rho_n)=X^2/M .}                 \tag{3}
\]
In particular \(4\|\widehat\rho-\rho_n\|_{\rm TV}^2\le X^2/M\). The [sparse clock argument](sparse_clocks.md) shows why a bound \(X^2=o(M)\) at a suitable sequence of growing lengths would suffice for **all ordinary canonical frequencies**. This is an asymptotic condition. Knowing a value of \(X^2\) at one very large prefix does not establish it.

If the \(M\) windows were instead independent draws from \(\rho_n\), the expected \(X^2\) would be \(P(n)-1\). The expected sum of squared count errors would be \(M(1-Z/D^2)\), and the expected ordered equal-pair count \(M(M-1)Z/D^2\). These follow from the individual binomial variances and pair probabilities. The three ratios reported in [the sample table](data/window_pairs.csv) divide the actual values by those independent-sample expectations, in order
\[
       \frac{B_2-M^2}{M(P(n)-1)},\qquad
       \frac{D^2R-2DMV_2+M^2Z}{M(D^2-Z)},\qquad
       \frac{D^2(R-M)}{M(M-1)Z}.                                \tag{4}
\]
Even exact agreement of an aggregate with such an expectation would not imply independence of the overlapping windows.

### Computing \(Z\) another way

Write \(F_0=n-1\). For \(j\ge1\) take \(F_j=\sum(n-1-l)_+\) over lengths \(l\) at row \(j-1\) of the strong tree with multiplicity. For \(j\ge0\) take \(G_j\) from row \(j\) of the singleton tree by the same sum. Put \(e_j=3^{N-j}\). Then
\[
 Z=D^2/2-8e_1^2 F_0
        +10\sum_{j\ge1}e_{j+1}^2 F_j+2\sum_{j\ge0}e_{j+1}^2 G_j. \tag{5}
\]
Only nonzero terms are needed and on the measured range their exponents of 3 are nonnegative. Indeed set \(x_j=G_j-F_{j+1}\), \(y_j=2F_j-G_j\). The [cylinder-count equations](renyi.md) give \(2-y_0\) words with a singleton at height zero. At height \(j+1\) the counts with empty and singleton terminals are \(y_j-x_j\) and \(2x_j+y_j-y_{j+1}\). Multiply these by \(4e_{j+1}^2\) and \(e_{j+1}^2\) respectively and collect terms. This proves (5).

[The quadratic verifier](window_pairs.py) evaluates (5) for **every length** by adding slope changes at \(l+2\). Other checks include (3) against (2), the lower bounds on squared counts from observed support and observed canonical mass, and the effect of changing the starting convention. In small cases both verifiers also use direct ordinary windows and independently extend the smooth words one digit at a time.

## 4. Integer bounds and data

All three counts used in a projection are added in a wider type before a checked narrowing. For \(j\ge1\) the number of driver cuts retained is at most \((3/4)^j D+4\), by \(S^j(p)\ge(4/3)^j(p-3)+3\). Each cut contributes once to a singleton code and once to an empty code. Over all the base rectangles, before clipping, the **sum over codes** of their counts is therefore at most \(6D+8H\). The sum of their target counts is below \(4D\) by the geometric series \(2D\sum_{j\ge1}(2/3)^j\).

The linear accumulators are signed 64-bit integers. For (1) these two bounds can be multiplied by four for the base arrays. In a correction, at most nine distinct boundary coordinates on either axis occur. At one index of (1) at most nine corner locations can contribute per class since their coordinate sum is specified. Each belongs to at most four cells. The absolute change in a linear field per cell is at most the larger of the original count and the target count. Thus even \(36(10D+8H)\) bounds the absolute intermediate correction sums at one index. The two integrations give first differences and then diagonal sums. A base diagonal contains at most the true \(M\) visits plus \(14Hn\) excess visits since each of seven positions per height touches at most two codes and each diagonal has at most \(n\) points per code. Target and true diagonals are bounded by \(D\). These bounds fit for \(H\le31,\ n\le1001871,\ D\le2\cdot3^{33}\).

The four quadratic fields use signed 128-bit integers. Every evaluated code is checked for \(C_v\le16 E_v\) before clipping. Thus \((D/E_v)C_v^2\le16D C_v\), giving a base range-update bound of \(64D(6D+8H)\). For each corrected cell the change is at most \(224D\), since at most seven copies are removed. There are at most \(14H\) affected classes and at most 64 cells per class before applying the four updates. The other quadratic fields have the same or smaller bounds. These estimates, and the corresponding diagonal bounds multiplied by \(16D\), fit below \(2^{127}\). Final rational comparisons in Python use unrestricted integers.

* [Levels](data/window_levels.csv) gives the retained cuts, extreme multiplicities and missing codes at each height. [Bounds](data/window_bounds.csv) gives conservative simultaneous bounds on \(C_v/E_v\) for **all** words through a specified length. The minimum can use the count after removing every potentially clipped visit. For a bound on the actual frequency ratio multiply by \(D/M\) at the chosen length.
* [The distance file](data/window_law.csv.gz) and [the quadratic file](data/window_pairs.csv.gz) store integer second differences, coding the \(K\) columns as changes relative to \(W\). Both files can be expanded with the respective Python program's \(\texttt{--export}\) option. The \(\texttt{--length}\) option takes a space-separated list of lengths.
* [Samples](data/window_samples.csv) give exact numerators and denominators for (2) and a truncated scaled value. [First crossings](data/window_thresholds.csv) are computed before rounding. [The Pearson intervals](data/pearson_intervals.csv) give the last length violating the tolerance \(1/d\) around one for the first ratio in (4), including both endpoints of the permitted tolerance. Zero means no failures. A last failure at the final length leaves no certified suffix at that tolerance.
* [The first verifier](window_law.py) compares the omissions with the independent [coverage profiles](data/coverage_profile.csv). It checks the effect of deleting the final start and projecting a window down by one position. In particular the loss of total variation in increasing \(n\) by one is at most \(1/M\) at the old length.
