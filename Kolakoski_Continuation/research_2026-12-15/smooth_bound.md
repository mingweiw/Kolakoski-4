# Bounding the digit density by extending only profitable prefixes

15 December 2026

This calculation concerns **all intervals** in every infinite smooth row with a run hierarchy. It applies in particular to the two fixed words \(W=221121\ldots\) and \(K=1W=122112\ldots\). It makes no hypothesis about ergodicity, address multiplicity or existence of a limiting frequency.

Write \(\Delta(v)=\#_2(v)-\#_1(v)\) for a finite word. The computational problem is to give a small explicit \(\epsilon>0\) for which
\[
 |\Delta(v)|\le \epsilon |v|+O(1)
\]
uniformly. A bound \(\epsilon\) on the signed imbalance gives a bound \(\epsilon/2\) on the departure of the two-frequency from \(1/2\). The factor two matters in comparing published density bounds.

## The finite certificate

Fix a decoding depth \(h\ge1\), a number \(d\ge1\) of driver tests, and an integer \(Q>0\). Use the additive integer score
\[
 C(v)=Q\Delta(v)-|v|.
\]
Starting at any \(h\) entering colors, each digit of the top driver produces a whole \(h\)-tile and changes the entering colors for the next one. Score the concatenation of these tiles. A driver word is retained precisely when

1. it passes the first \(d\) tests for smoothness described below, and
2. the score is **strictly positive** at the end of every nonempty driver prefix, including the whole word.

Start with every entering color list and try both first digits. From every retained path try every permitted continuation. Suppose the frontier becomes empty. Let \(M\) be the largest retained score, using zero for an empty search. Let \(B_h\) bound the absolute signed imbalance of every prefix or suffix of a single \(h\)-tile.

**Claim.** Every interval \(I\) in a smooth row obeys
\[
 \boxed{\displaystyle
 |\Delta(I)|\le |I|/Q + M/Q + 2B_h .} \tag{1}
\]
For prefixes beginning at an \(h\)-cut the last term can be replaced by \(B_h\). In particular every subsequential two-frequency lies in
\[
 \left[\tfrac12-\tfrac1{2Q},\ \tfrac12+\tfrac1{2Q}\right].
 \tag{2}
\]

**Proof.** First use only an interval of complete tiles. Remove its shortest nonempty initial string of tiles with nonpositive score, whenever there is one. Repeat from the new cut. Each removal costs a nonpositive amount. Every remaining top segment is still a factor of a smooth driver and the new entering colors are among the tested ones. The final remainder is empty or has all positive prefix scores, so its score is at most \(M\). This proves the one-sided bound. Changing the last entering color complements the *entire* physical output, preserving the top word. The test covered that choice as well, giving the opposite inequality. Finally at most two partial tiles were excluded, each with imbalance at most \(B_h\). An interval inside a single tile is a difference of two prefixes. This proves (1).

For the boundary term take
\[
 B_0=1,\qquad B_{j+1}=B_j+\max_{\theta:\,\text{height }j}|\Delta(\theta)|.
\]
A higher tile consists of one or two lower tiles. Its prefix or suffix is contained in one of them or uses a whole lower tile and part of another. This proves the recursion, including in the presence of singleton tiles. Starting with \(B_0=1\) leaves one spare unit.

## Why the driver test is sound

A run of three equal symbols is forbidden. Otherwise take the string of run lengths and drop a singleton run at either exposed end. For a one-letter word the result is empty. Iterate this trimmed derivative. Require the initial word and its next \(d-1\) derivatives to have no triple, allowing an empty word. Every factor of a smooth driver passes. Indeed the retained lengths are full runs in the next row. Even a double touching the edge is complete because a triple is forbidden. Repeat on that row. Every prefix of a passing word passes, since trimmed derivatives of factors are factors of the trimmed derivative, or empty.

[The fast implementation](smooth_bound.cpp) builds a finite-state reader inductively. At each level it remembers the final symbol and whether it is a first singleton, a later singleton or the end of a double. A second equal symbol appends 2 at the next level immediately. A third equal symbol fails. A change following a later singleton appends 1 to the next level. A change following the first singleton discards that exposed singleton. A change after a double requires no further action at the next level. The pending final singleton has yet to contribute, as required. A reader of depth zero permits both letters and remembers just the final symbol, if present.

For clarity, given a depth-\((d-1)\) reader with \(n\) state slots including the empty state, the new layer uses the empty state, two first-singleton states, two pending states for each of the \(n\) states, and two completed-double states for each nonempty upper state ending in 2. These last states number \(n-1\) in total, by the paired slot numbering. This gives \(3n+2\) slots, hence \(4\cdot3^d-1\) starting at \(n=3\). One extra unused array position simplifies indexing. The reader may reserve unreachable slots. Every reachable transition is determined by the rules above.

The test is also applicable to the output of \(h+d\) successive integrations with an arbitrary top driver. In this case the row between the two stacks was produced by \(d\) integrations and passes the \(d\) tests even if its next derivative is unrestricted. Thus the calculation supplies an upper bound on the corresponding finite transducer's cycle densities. It does not find an optimizing cycle.

## Audit of the search

The decoder in [packed.hpp](packed.hpp) uses the seed minus 1 in bit zero and the entering colors minus 1 from the top down in successive bits. At height \(j\) the first child is decoded with the remaining colors starting from the first color as seed. A second child, if needed, has that same seed and uses the first child's exit colors. Both cases toggle the initial color at the top. The entry records length, signed excess and exit phase. Reversing the bottom color negates the excess, preserves length and changes just the outgoing bottom color. The table stores one member of each pair. Its construction checks the integer ranges and total length \(3^j\) of the representatives at each depth.

Only at the first driver digit is the bottom color chosen by the absolute value of the excess. Of the two possible scores \(Q\Delta-L\) and \(-Q\Delta-L\), at most one is positive. When the second is positive, the continuing phase must have its outgoing bottom bit reversed. All further steps use that actual state. Every retained node stores the exact next score, the driver state and phase needed to try its successors. The program reports a range only after all its tasks have completed. Hitting the depth or memory guard aborts the run without certifying the range.

The raw tables partition the \(2^{h-1}\) starting representatives into half-open ranges. Entry \(j\) of the space-separated histogram counts the positive driver words of length \(j\) with their initial phases. The visits column counts one test per pair at the first digit, then one per eligible continuation. It includes candidates whose scores become nonpositive. There is no sampling in these tables.

[bound_sample.cpp](bound_sample.cpp) is a separate depth-first implementation for rechecking ranges. It reads the colors in the opposite bit order, stores the number of twos directly, explicitly tries both bottom orientations, and uses a stack of local run states in place of a transition table. It reports a driver and initial phase attaining both the largest score and the longest surviving path in each rechecked range. The two witnesses can differ.

[verify_bound.py](verify_bound.py) recomputes the small example by expanding literal strings and trimming the entire driver anew on each extension. It checks the absence of gaps or overlaps in the large ranges, the counting identities, all the independent histograms, and the exhibited paths attaining the extrema. A complete reproduction of the large search requires the C++ sweep. The aggregate statistics alone do not verify every discarded branch.

## A strict comparison and its limitation

For a real threshold \(c\), the same proof works with score \(\Delta-c|v|\). If the true uniform upper limit on \(\Delta/|v|\) is strictly below \(c\), this search necessarily terminates at each fixed \(h\) once \(d\) is large enough. Otherwise take depths tending to infinity and arbitrarily long surviving paths. A diagonal subsequence has a common initial phase and a limiting infinite top word, every finite prefix of which passes all the trimmed tests. Passing all trimmed tests does not impose a prescription for the first run of a one-sided derivative. To handle that endpoint, take horizontal limits of the long expanded intervals away from both ends. For every fixed number of differentiations the lost endpoints are bounded in width on this finite scale. Empirical measures of those expanded intervals therefore have invariant subsequential limits supported on the bilateral smooth shift. Their mean signed digit is at least \(c\), contradicting the strict uniform bound there. Equivalently, take any sufficiently long fixed window size at which all bilateral smooth windows are below \(c\) by a fixed margin. The number of sites outside windows allowed at that size has vanishing fraction in the limiting sequence, by compactness of finite-depth hierarchies.

This explains why larger driver depths can help. The search supplies finite bounds. There is no proof here that the bounds go to zero.

## A sharper upper endpoint for the fixed word

The complementary integration argument used in the [previous native slope calculation](../background/934.md) can be applied with the new input directly. The following version includes explicit finite errors. It uses neither a limiting slope nor any of the earlier integer lattice enumerations.

Put \(s=3/2,\ \delta=1/(2Q),\ L=s-\delta,\ C=M/Q+2B_h\) in (1). For \(W=221121\ldots\), write \(S(n)=\sum_{j<n}W_j\), using superscripts for iteration. Set
\[
 r=\frac{L+\sqrt{L^2+12\delta}}2,\qquad
 \gamma=r-L,\qquad K_0=C/2+s,\qquad
 K_1=\frac{(2-\gamma)K_0+3(2-r)}{1-\gamma^2}.
\]
For the values of \(Q\) considered here \(0<\gamma<1\) and
\[
 L n-C/2\ \le\ S(n)\ \le\ r n+K_1 \qquad(n\ge0).
 \tag{3}
\]
In particular the limiting upper endpoint for the two-frequency is \(r-1\). More precisely this bounds the limsup, and \(L-1\) bounds the liminf. The same limits apply to \(1W\) by a one-letter shift. The improvement over \(1/2+\delta\) is
\[
 s+\delta-r=\frac{2\delta^2}{s+\delta+\gamma}>0 .
\]

To prove (3), use the alternating output colors \(c_j=2-(j\bmod2)\) on the complementary driver with run lengths \(3-W_j\). Its output is smooth because its run lengths have the same run hierarchy after one further differentiation. On driver indices \([a,b)\) the expanded length is \(3(b-a)-S(b)+S(a)\), and the digit sum is \(3\sum_{j=a}^{b-1}c_j-S^2(b)+S^2(a)\). The alternating sum differs from \(s(b-a)\) by at most \(1/2\) before multiplication by 3. The lower estimate from (1) on that output interval therefore gives
\[
 E(b)-E(a)\ge-K_0,\qquad
 E(n)=L S(n)+3\delta n-S^2(n).
\]
Since \(r\gamma=3\delta\), the function \(F(n)=rn-S(n)\) satisfies
\[
 F(S^2(n))=\gamma^2 F(n)+E(S(n))-\gamma E(n)
 \ \ge\ \gamma^2 F(n)-(2-\gamma)K_0 .
\]
Here \(S(n)\ge n\) and \(E(0)=0\). For \(x>0\) take the largest \(n\) with \(S^2(n)\le x\). Then \(n<x\) since \(W_0=2\), and \(x-S^2(n)\le3\) since successive gaps are at most 4. Each additional digit decreases \(F\) by at most \(2-r\). Induction gives \(F(x)\ge-K_1\). The lower estimate in (3) follows immediately from (1).

## Completed length-based searches

Each row below covers every phase pair, both initial digits and every continuation allowed by the tested derivatives and the strictly positive charge rule. The second row uses \(B_{28}=903\) from the [tile table](data/tile_bounds.csv). A positive path of maximal length cannot have a positive continuation.

| \(h\) | \(d\) | \(Q\) | Phase pairs | Visits | Positive paths | \(M\) | Longest |
|---:|---:|---:|---:|---:|---:|---:|---:|
| [12](data/bound12.csv) | 8 | 240 | 2,048 | 187,262 | 153,243 | 4,291 | 106 |
| [28](data/bound28.csv) | 11 | 8,192 | 134,217,728 | 51,522,641,077 | 46,535,833,469 | 10,356,958 | 442 |

For example, the second calculation gives the integer inequality
\[
             8192|\Delta(I)|\le |I|+25\,151\,710
\]
on **every** interval in a smooth hierarchy. This gives a two-frequency enclosure of
\[
       [0.49993896484375,\ 0.50006103515625]
\]
for all cluster values. For \(W\) and \(1W\), (3) reduces the upper endpoint to at most \(0.500061030189803\), rounding outwards. For comparison, the height-33 entry of [Rao's table of upper bounds](https://www.arthy.org/kola/kola.php) is \(13815783/27627163=0.50007968606838\ldots\). The heights describe different calculations. The positive-prefix test checks additional driver derivatives beyond the decoding height.

The [independent height-28 table](data/bound28_samples.csv) includes the first range and ranges attaining the peak and the longest positive path. Each covers \(2^{20}\) phase pairs. The full [height-12 sample](data/bound12_samples.csv) is small enough for literal reproduction. [slope_consequences.py](slope_consequences.py) computes the outward endpoints and the conditional spectral estimates from the [integer inputs](data/slope_summary.csv). Subsequent [fixed-cost searches](fixed_cost.md) use the height-28 result to bound expansion lengths. The [combined score](stack_bound.md) has a separate proof for fixed-word prefixes.
