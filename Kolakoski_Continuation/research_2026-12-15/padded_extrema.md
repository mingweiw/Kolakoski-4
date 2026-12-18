# Finding the longest padded expansions without listing the full tree

17 December 2026 · Proposed proof with finite computations for review

On each step replace the current digits by alternating runs of those lengths. Choose either starting color and put one extra letter at each end, opposite its neighboring run. Starting from a single letter, either 1 or 2, write \(M_j\) for the maximum length after \(j\) such **padded** integrations. These maxima bound the length of an interval needed to see [all the words forced by a key test](walk_language.md#2-from-keys-to-intervals). Each integration has two choices for the orientation, but their effects on length are delayed.

The last [full histogram](data/single31_hist.csv.gz) used here gives \(M_{31}=1\,694\,147\). A smaller search proves the following additional values. Multiplicity counts all choices, including the two seed letters. The number examined refers to a search with final target 34.

| Height | Maximum | Multiplicity | Examined | Retained |
|---:|---:|---:|---:|---:|
| 30 | 1,129,408 | 4 | 145,056 | 65,272 |
| 31 | 1,694,147 | 4 | 130,544 | 39,292 |
| 32 | 2,541,343 | 4 | 78,584 | 14,896 |
| 33 | 3,812,152 | 4 | 29,792 | 2,132 |
| 34 | 5,718,308 | 4 | 4,264 | 4 |

At height 34 there are \(2^{35}\) possible inputs. We need evaluate only \(2\,132\) new lengths there because of the final orientation symmetry.

## 1. When can a branch be removed?

All intermediate words are smooth. One can realize the padding by placing the current word in a bilateral smooth context, integrating with the chosen orientation and keeping one letter on each side. If the length is \(s\), its next value is
\[
                   s'=2+(3s+\Delta)/2
\]
where \(\Delta\) is the number of twos minus the number of ones. The two completed [interval searches](smooth_bound.md#completed-length-based-searches) therefore give
\[
 \begin{aligned}
    E(s)&=\min\{\lfloor(s+23971)/240\rfloor,\
                   \lfloor(s+25151710)/8192\rfloor\},\\
    s'&\le A(s)=2+\lfloor(3s+E(s))/2\rfloor .
 \end{aligned}
\]
Conversely the longest word at height \(j\ge1\) and its complement are both available. At least one has nonnegative discrepancy, so
\[
               M_{j+1}\ge B(M_j),\qquad B(s)=2+\lceil 3s/2\rceil .
\]
Both maps increase and \(A\ge B\).

Fix a final height \(H\). At height \(j\) discard all words of length \(s\) with
\[
                         A^{H-j}(s)<B^{H-j}(M_j).                 \tag{1}
\]
No descendant can even tie at any height through \(H\). If the corresponding strict inequality failed earlier, monotonicity and \(A\ge B\) would keep it from holding at the final height. Thus (1) preserves **all** maximizing inputs and their multiplicities at every height. In particular the maximum on the surviving tree really is \(M_j\), inductively. The cutoff in each row is the first integer length for which (1) fails. Since the decision is by length, both orientations are kept or both removed.

One can exchange maximum for minimum, using \(2+\lceil(3s-\min(s,E(s)))/2\rceil\) as the universal lower comparison and \(2+\lfloor3s/2\rfloor\) for an achievable upper bound on the minimum. The [program](padded_extrema.cpp) also allows the two starting pairs \(12,21\), for the generations counted from the first padding of an empty interval.

## 2. Computing a retained length

Expand both seeds literally for \(b\) steps. The seed minus one is the low bit of the top index. Its remaining bits specify, earliest first, the run colors minus one at the leftmost letter of the **current padded** word. Use a different origin for the lower \(d=j-b\) steps. Here the phase index gives the colors at the **ordinary cuts** of the initial left edge of that top word. These are freely specifiable since changing the origin adds a parity already known from previous steps. At \(d>0\) omit the last bit, which affects only complementation. Reinsert its two possible values at the next step.

For an ordinary phase list \(f\) of length \(d\) at a cut, let \(R_d(f)\) be the distance on its right from the ordinary image of the cut to the right padded image of the same cut. Put \(R_0=0\). Write \(L_a(v)\) for the ordinary length from seed \(a\) in phase \(v\), and use \(g_a\) to advance the list through that seed. For \(f=c v\),
\[
                      R_d(c v)=L_c(v)+R_{d-1}(g_c v).
\]
Indeed the first extra letter is \(c\). Its full ordinary image lies on the right, followed by the remaining right padding at its far cut. Reversing direction gives left distance \(R_d(\bar f)\), since the run before each ordinary cut has the opposite color. For a top word \(u\), accumulate the ordinary length \(L_u(f)\) and outgoing list \(g_u f\) by reading its letters. The required length is exactly
\[
                         R_d(\bar f)+L_u(f)+R_d(g_u f).
\]
This is the [padded length recursion](complexity.cpp) evaluated only on the surviving paths. The [packed table](packed.hpp) grows one height at a time and checks its integer ranges.

## 3. Checks

The [first run](data/padded_max.csv) uses \(b=11\), and the [second](data/padded_second.csv) uses \(b=12\). Their witnesses use different coordinates. Every common maximum, multiplicity, threshold and number retained agrees. For example at height 34 a maximizing top index is \(3415\) with phase \(1026622\) at the first split. At the second split the same top index with one more specified bit works with phase \(143014\).

The [Python verifier](verify_padded.py) uses whole words, tracking the changing offset of the ordinary cut. It checks (1) on both sides of each cutoff and checks literal witnesses. In the extended run it expands the witnesses at every recorded height and sums the retained tails of both full histograms through height 31. These sums agree at every height tested. The computation beyond 31 proves the extrema by (1). It does not supply the rest of those histograms.
