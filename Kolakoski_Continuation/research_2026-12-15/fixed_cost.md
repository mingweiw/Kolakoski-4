# A fixed charge per driver digit

15 December 2026

The length of a tile is a sizable part of an entry in the search dictionary. A prior bound on **all smooth intervals** lets us remove this field. A search may then evaluate more decoder levels in one table lookup. The following conversion is deterministic. It accounts for the variation in lengths of all successive expansions, including the singletons.

## Conversion from a uniform input bound

Take any previously established constants \(Q_0,C_0>0\) such that the discrepancy \(\Delta=\#_2-\#_1\) obeys
\[
 |\Delta(I)|\le |I|/Q_0+C_0
 \tag{1}
\]
on every smooth interval. See [the length-based search](smooth_bound.md). For the small demonstration below use \(Q_0=240\), \(C_0=23971/240\).

Put \(a=(3-1/Q_0)/2\), \(F_0=0\), and \(F_{j+1}=aF_j+C_0/2\). Let \(L_j\) and \(d_j\) be the length and discrepancy after integrating a driver segment \(v\) through \(j\) levels with its actual entering orientations. The original segment is level zero. Then
\[
 L_{j+1}=(3L_j+d_j)/2\ge aL_j-C_0/2,
 \qquad L_j\ge a^j|v|-F_j .
\]
Only segments of actual smooth hierarchies need this estimate. The search itself admits extra drivers by the finite derivative test.

Use either of two scores, specifying a **positive integer** \(T\) in the indicated range.

| Search | Discrepancy \(Z\) | Length \(H\) | Maximum \(T\) | Error \(F\) |
|---|---|---|---|---|
| Final row | \(d_h\) | \(L_h\) | \(\lfloor a^h\rfloor\) | \(F_h\) |
| Whole stack | \(\sum_{j=0}^h d_j\) | \(\sum_{j=0}^h L_j\) | \(\lfloor\sum_{j=0}^h a^j\rfloor\) | \(\sum_{j=0}^h F_j\) |

In both cases \(H\ge T|v|-F\). Fix a new positive integer \(Q\). For each sign test all driver words whose **every** nonempty prefix has strictly positive charge
\[
 s Q Z(v)-T|v|,\qquad s\in\{1,-1\}.
\]
Exactly as in the [interval proof](smooth_bound.md), exhaustion of this search with peak \(M\) implies
\[
 \boxed{\quad |Z(v)|\le (T|v|+M)/Q \le H/Q+(M+\lceil F\rceil)/Q .\quad} \tag{2}
\]
The first inequality follows by successive deletion of nonpositive prefixes. The length comparison is used only once, on the original interval. In particular the error \(\lceil F\rceil\) has **no multiplier equal to the number of driver digits**.

For the final row the first consequence is a new instance of (1) with \(Q\) in place of \(Q_0\) and
\[
 C=(M+\lceil F\rceil)/Q+2B_h .
\]
For \(h\ge j\) one can take \(B_h=B_j+(2^{h-j}-1)\max|d_j|\), using the maximum over all single \(j\)-tiles. Indeed a single \(h\)-tile is a concatenation of at most \(2^{h-j}\) such tiles, with at most one partial one at a prefix or suffix. This handles an interval inside one tile too, by subtraction. For a segment of complete \(h\)-tiles omit \(2B_h\).

For the whole stack use [the annulus identity](stack_bound.md) with \(v=W[n:S(n)]\). That proof applies with \(M\) replaced by \(M+\lceil F\rceil\). Both modes give a frequency radius \(1/(2Q)\), on different domains. For a bound on all prefixes in the stack case the error for the last gap of size less than \(G\) can be reduced from \(G\) to \(\min(G,G/Q_0+C_0)\) by (1).

## A refinement using the extremal slope itself

There is a further asymptotic improvement for the final-row calculation. Let \(x\) be the uniform limiting upper bound on \(|\Delta(I)|/|I|\) over long smooth intervals, that is, the limit as \(n\to\infty\) of the supremum over lengths at least \(n\). All integral rows and drivers are in this same class. By (1), \(0\le x\le1/Q_0\).

For any \(\eta>0\) sufficiently small, every sufficiently long driver interval and each of its \(h\) successive expansions of fixed depth has discrepancy ratio at most \(x+\eta\). Hence the final length is at least \(((3-x-\eta)/2)^h\) times the driver length. Conversely the complete \(h\)-tiles in an interval of growing length come from a driver of growing length, since each has length at most \(2^h\). Use the **first** inequality of (2), let the interval grow, then send \(\eta\) to zero. This gives
\[
 Qx((3-x)/2)^h\le T . \tag{3}
\]
The left side increases on \([0,1/Q_0]\) if \(h+1<3Q_0\), by differentiation. The lesser root in this interval, whenever present, gives a slightly tighter enclosure. In the finite estimates we keep the simpler radius with explicit error term. The computation checks the roots by integer comparisons.

## How the exhaustions work

[charged.cpp](charged.cpp) shares the driver automaton in [positive.hpp](positive.hpp) and the short upper expansions in [stack.hpp](stack.hpp). Its two modes have the same orientation conventions as the original length-based searches. For the final row, a phase pair differs only in the last color. At the first digit the sign of the discrepancy chooses which bottom orientation can survive. The algorithm records the **actual** exit with that orientation. In stack mode it uses every starting phase and remembers the sign chosen at the first digit throughout the path. The sign is stored in the unused low bit of the shifted lower phase. Both modes test an integer cumulative discrepancy \(z>\lfloor jT/Q\rfloor\) at driver depth \(j\). The visits, positive counts, extrema and histograms have the meanings in [the first search](smooth_bound.md).

The [32-bit table](charge32.hpp) stores the representative with terminal color 1. Its final discrepancy takes ten signed bits. The stack mode also keeps twelve signed bits for the sum of all earlier discrepancies. Flipping the terminal color negates only the final discrepancy and toggles only the terminal exit bit. Upper exit bits in the packed number are combined with low bits from a shorter dictionary. The latter depend only on the seed and corresponding input phase prefix. In particular the exit of the first 21 levels in stack mode is available in a separate \(2^{22}\)-entry array. Packing checks every signed field. Construction verifies that the number of odd-length representative tiles is odd, since their total length is \(3^j\), and that the sum of all prior discrepancies vanishes. Magnitude bounds for each short upper word ensure the signed accumulators cannot overflow. A guard hit aborts the program.

[bound_sample.cpp](bound_sample.cpp) with the optional positive toll argument independently expands the full state in reversed bit order. It counts twos and length, subtracting the toll only at the end of a driver step. It tests both possibilities explicitly at the root. [verify_bound.py](verify_bound.py) checks both coefficient fields, every histogram and full range coverage, then literally decodes the maximizing and longest paths for the rechecked ranges. Full large search reproduction still requires the C++ enumeration.

### Small reproduction

With \(h=12,\ d=8\) the two largest tolls from the stated \(Q_0\) are 127 and 381. The following results were checked at **every** root by all three methods. Changing the short dictionary cutoff between 5, 8, 9, 10, 11 and 12 gave identical outputs.

| Mode | \(Q\) | \(T\) | Visits | Positive | \(M\) | Longest |
|---|---:|---:|---:|---:|---:|---:|
| [Final row](data/fixed_bound12.csv) | 240 | 127 | 196501 | 162128 | 4577 | 110 |
| [Whole stack](data/fixed_stack12.csv) | 400 | 381 | 447100 | 365759 | 16665 | 115 |

### Height 33 with all phases

The [completed search](data/fixed_stack33.csv) at height 33 used 11 driver rows, \(Q=32000,\ T=1939030\). All \(8\,589\,934\,592\) starting phases occur in 8,192 contiguous ranges. There were **1,088,871,293,058** trial extensions, of which 928,588,226,731 had positive charge. The peak was 175,475,550 and the longest positive path had 358 driver letters. The input for the toll conversion was the height-28 interval calculation at \(Q_0=8192\). Here \(\lceil F\rceil=5953981848\), so the complete error term in (2) is \(6129457398/32000\).

The full run used the packed transducer. The [independent replays](data/fixed_stack33_samples.csv) cover the first range and ranges attaining both global extrema. They agree on the counts, charge, length and full depth histogram. They are a sample of the computation. The check of each maximizing path within these ranges uses yet another expansion in Python. In decreasing order of generality, the consequences include [growth on every integration path](growth.md), [separate upper and lower prefix bounds](tower.md) and [the last length outside a specified frequency band](departures.md).

### Height 35 for arbitrary smooth intervals

The [final-row search](data/fixed_bound35.csv) with \(Q=28000,\ T=1454037\) uses eleven driver rows. Its 16,384 ranges cover \(2^{34}\) starting phase pairs. There are 2,302,663,356,104 trials, 1,971,121,657,011 positive prefixes, a maximum charge of 136,750,855 and a longest positive path of 392 driver digits. Four [independent ranges](data/fixed_bound35_samples.csv) include both extrema. The algorithm uses the two symmetries below. The [guide](REPRODUCE.md) gives the split schedule and the separate verification with the other decoder.

The height-28 input gives \(\lceil F_{35}\rceil=4\,464\,839\,428\). Thus every consecutive string of complete height-35 tiles has
\[
           28\,000\,|\Delta|\le L+4\,601\,590\,283 .
\]
For two partial end tiles one can use \(B_{35}=1405+31\cdot379=13\,154\) from the [height-30 margins](data/tile_bounds.csv). Consequently at **every** length \(n\), for **every smooth word** of that length,
\[
                28\,000\,|\Delta|\le n+5\,338\,214\,283 .             \tag{3a}
\]
Finite smooth words extend to smooth hierarchies, so the estimate also applies to words whose occurrence in the classical sequence is unknown. The [height-28 estimate](smooth_bound.md) can still be smaller at short lengths. For long intervals (3) and the [rational summary](data/fixed_summary.csv) put every accumulation point of the fraction of twos in
\[
             [\,0.499982160850762,\ 0.500017839149238\,].
\]
The stack case at height 33 gives narrower bounds for classical prefixes. The two bounds have different domains. They supply both inputs in the [alphabet-size calculation](twelve.md).

## Refining the native bound

For a completed stack test with fixed cost put \(b=T/Q\) and \(x=\limsup |D(n)|/n\) for the prescribed word, so \(x\le1/Q\). The analogous small-root comparison is
\[
 Qx\left((3+x)((3-x)/2)^h-2\right)\le T(1+x). \tag{4}
\]
To see this, take a subsequence with \(|D(A(n))|/A(n)\to x\), where \(A(n)=S^{h+1}(n)\). Such a subsequence exists since the gaps of the increasing \(A\) are bounded. Pass to a further subsequence on which \(D(n)/n\to y\in[-x,x]\). We have
\[
 \liminf A(n)/n\ge\frac{3+y}{2}\left(\frac{3-x}{2}\right)^h .
\]
Apply the first inequality of (2) to \([n,S(n))\). The left side there is \(|D(A(n))-D(n)|\). Since \((S(n)-n)/n\to(1+y)/2\), the triangle inequality gives
\[
 x\left(\frac{3-x}{2}\right)^h\le
 \frac{2x+b(1+y)}{3+y}\le \frac{2x+b(1+x)}{3+x}.
\]
The last expression increases with \(y\) before substitution, since \(b\ge x\). This proves (4).

For \(1\le h\le38\) and \(0\le z\le1/240\), write \(U(z)=(3+z)((3-z)/2)^h\). The derivative of \(z(U(z)-2)/(1+z)\), multiplied by \((1+z)^2\), is at least
\[
 U(z)\left(1-\frac{hz(1+z)}{3-z}\right)-2>0.
\]
Here \(U>4\) and the parenthesis is greater than \(0.94\). Thus rational trial points in (4) can improve the enclosure by bisection.

[fixed_consequences.py](fixed_consequences.py) checks the conversion and computes [outward-rounded endpoints](data/fixed_summary.csv). The two columns starting with **refined** use (3) or (4). The unrefined columns use the original \(Q\). The complete error column is the numerator over \(Q\). For a final-row bound add the boundary column once for the whole interval. For a stack bound add it to the complete error before multiplying by the logarithmic factor in [the prefix estimate](stack_bound.md). Only final-row bounds enter the [spectral criterion](phase_tail.md). For these use the complete error for whole tiles and the better available lower length recurrence at each step. The height 160 in that column controls an analytic remainder only.

At height 33, (4) bounds the distance from \(1/2\) of every prefix cluster frequency by \(0.000015610988130\). Keeping the individual signs in the [overlapping inequalities](tower.md) improves both ends. In particular none of these positive radii is a convergence statement.

## Removing one more phase bit in the last-row table

[folded.cpp](folded.cpp) stores a height \(H\) transducer in \(2^{H-1}\) words of four bytes plus a short exit table. The input key consists of the driver digit and the first \(H-2\) colors. Set the last two colors to 1 in the stored representative. Write \(u\) for the word just before the last expansion, \(\epsilon=|u|\bmod 2\), and \(d\) for the discrepancy after the last expansion. With the last color initially 1,
\[
 d=-u_1+u_2-u_3+\cdots .
\]
Flipping the penultimate color replaces \(u_i\) by \(3-u_i\), preserves \(\epsilon\), toggles the penultimate exit, and sends \(d\) to \(-3\epsilon-d\). Flipping the last color negates the resulting discrepancy. The last exit is the entering color toggled by \(\epsilon\).

The stored word retains 12 signed bits for \(d\), one bit for \(\epsilon\), and up to 19 high bits of the nonterminal exit. The low 13 exit bits depend on at most 14 key bits and come from a separate array. At height 33 the large array takes 16 GiB. In vectorized lookups the base pointer is its midpoint, so all offsets in entries fit in a signed 32-bit index. A height-31 maximum of 469 for \(|d|\) already implies \(4\cdot469<2048\) for the next two heights. The program also tests the actual range on packing.

Build a smaller initial table using the first dictionary and check the restoration for both penultimate colors on all its keys. To grow one level, insert a new first color \(c\) and expand the input digit to one or two copies of \(c\). The old entries occupy the future even slots. Compute all the odd slots (digit 2) first. For the two successive lookups \(x,y\) with the last color normalized, the combined discrepancy is \(d_x+(-1)^{\epsilon_x}d_y\) and the parity is \(\epsilon_x\oplus\epsilon_y\). The first color exits flipped. Now the even slots (digit 1) can be rewritten independently, each from just its own old entry. The two loops have a barrier between them. This avoids simultaneous large dictionaries. As an additional invariant, summing the odd output-length indicators over both penultimate colors always gives an odd integer.

During the search, let \(x\) be the cumulative excess and \(b=0,1\) the last entering color minus 1. Carry a single signed integer \(z\), equal to \(2x\) for \(b=0\) and \(1-2x\) for \(b=1\). A lookup with the penultimate color restored adds \(2d\), followed by \(z\gets1-z\) if \(\epsilon=1\). At the first driver digit a negative \(x\) is replaced by its opposite and the last color flipped by toggling the low bit of \(z\). This picks the only orientation that could pass. Subsequent tests use the actual \(x\) with no further choice. The proof applies to the final-row score. A sum over earlier levels would need additional fields.

The small replay checks the portable implementation against the charged search over the entire sets of roots at heights 12 and 18, with several table sizes on either side of the 14-bit split. The optional vectorized replay checks the same tables and histograms.

### Searching both penultimate colors together

When \(T\ge3Q\), the paired mode uses a single history for the two penultimate choices. Let \(x\) be the cumulative discrepancy with the last two entering colors initially 1, and let \(p\) be the parity of the cumulative length just before the last integration. The two choices with terminal color 1 give \(x,-x-3p\) at every driver prefix. At the first digit fix \(s=1\) for \(x\ge0\), \(s=-1\) otherwise. After the terminal choice the tests for the two roots reduce to
\[
                  sx>jT/Q,\qquad s(x+3p)>jT/Q .
\]
Indeed if \(x\) and \(x+3p\) straddle zero at the first digit, both absolute values are at most three, and neither could pass. In all other cases the selected signs are valid throughout each surviving search. Preserve the two survival flags separately at each driver extension, and count trials only on still-live branches. The row for the second choice has a starting index larger by \(2^{h-2}\). Sort by this index to compare with the ordinary full search. The paired calculation matched every recorded statistic at heights 12, 18 and 20 in direct tests with both implementations.
