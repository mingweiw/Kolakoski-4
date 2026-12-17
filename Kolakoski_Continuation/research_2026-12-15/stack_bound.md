# Scoring successive expansions together

15 December 2026

Let \(W=221121\ldots\), with \(W\) itself as run lengths and 2 as first run color. Write \(S(n)=\sum_{i<n}W_i\), with superscripts denoting iteration. Put
\[
 \Delta[a,b)=\sum_{a\le i<b}(2W_i-3),\qquad D(n)=\Delta[0,n).
\]
Here \(D(n)\) is signed digit imbalance, distinct from the address count \(D_h=2\cdot3^h\).

The [smooth interval calculation](smooth_bound.md) charges only the final output of a decoder. For a fixed word a second option is to charge **all rows along the way**. The identity behind it is
\[
 [n,S(n))\ \sqcup\ [S(n),S^2(n))\ \sqcup\ \cdots\
 \sqcup\ [S^h(n),S^{h+1}(n))=[n,S^{h+1}(n)).
 \tag{1}
\]
Each interval on the left is obtained by expanding the preceding one with its true entering color. Thus the union counts every physical digit exactly once. This gives a way to use cancellation between rows even when nothing is known about the existence of the density.

## Finite theorem

For a driver word \(v\), specify the \(h\) entering colors, and let \(v_j\) be the output after \(j\) integrations, with \(v_0=v\). Define
\[
 H(v)=\sum_{j=0}^h |v_j|,\qquad
 Z(v)=\sum_{j=0}^h(\#_2(v_j)-\#_1(v_j)).
\]
The intermediate words need not be disjoint in this definition. Both quantities are additive under concatenation with the correct phase update. For each sign \(s\in\{+1,-1\}\) use the integer charge \(sQZ(v)-H(v)\), with \(Q\) a positive integer.

Start with **all** \(2^h\) phase lists, both first digits and both signs. Test the driver by forbidding triples in its first \(d\) trimmed derivative rows, counting the original word as the first row. Extend every path whose nonempty driver prefixes all have strictly positive charge for its fixed sign. If this finite search exhausts the frontier, let \(M\) be its greatest positive charge, or zero if none. Then every subsequential two-frequency in \(W\) and in \(K=1W\) lies in
\[
 \boxed{\qquad \left[\frac12-\frac1{2Q},\ \frac12+\frac1{2Q}\right].\qquad} \tag{2}
\]
The statement is specific to these fixed words. No transfer from a random row is involved.

**Proof.** The positive-prefix argument works for this additive score. For either sign repeatedly remove the shortest initial driver segment of nonpositive charge, restarting the tests at its outgoing phase. Every segment of a smooth driver passes the trimmed tests by the [derivative argument](smooth_bound.md). The remaining word has charge at most \(M\). Therefore
\[
 |Z(v)|\le H(v)/Q+M/Q
\]
for every smooth driver segment and every phase list. Apply this with \(v=W[n:S(n)]\) and the actual entering colors in (1), writing \(A(n)=S^{h+1}(n)\). We obtain
\[
 |D(A(n))-D(n)|\le (A(n)-n)/Q+M/Q . \tag{3}
\]
This is an estimate on complete expanded rows, so it has no endpoint errors for partial tiles.

For an arbitrary positive integer \(N\), choose the largest \(n\) with \(A(n)\le N\). The gap \(A(n+1)-A(n)\) is a single \((h+1)\)-tile length. Use any uniform upper bound \(G\) on that length, for example \(2^{h+1}\). A smaller bound \(2^{h+1-j}\max L_j\) is available for any \(j\le h+1\) in the [tile table](data/tile_bounds.csv). Also \(S(n)\ge4n/3\) for every \(n\). Remove the first \(n\bmod3\) digits, which are all 2, then every triple has sum at least 4. Thus \(n\le N/(4/3)^{h+1}\). By (3) and the remaining fewer than \(G\) sites,
\[
 |D(N)|-N/Q\le |D(n)|-n/Q + M/Q+G .
\]
Iterating to zero proves the explicit all-prefix estimate
\[
 |D(N)|\le N/Q+
 (M/Q+G)\left(1+\left\lfloor\frac{\log N}{(h+1)\log(4/3)}\right\rfloor\right).
 \tag{4}
\]
Divide by \(2N\) to get (2). For \(K\) the imbalance is \(D(N-1)-1\). Neither this argument nor a fixed positive radius in (2) establishes convergence.

### Why the combination may help

At any fixed driver word, independent fair entering colors give discrepancies at different **positive** levels zero cross moment, and each has mean zero. Indeed the last color of the deeper of any two levels reverses its discrepancy while leaving the earlier word unchanged. Consequently the exact second moment of \(Z\) is the sum of those of the individual levels, including the deterministic level zero. The expected total length is \(|v|\sum_{j=0}^h(3/2)^j\). This motivates trying a combined score. It gives no bound on its worst path. The proof of (2) uses only the exhaustive integer test.

## Auditing the arithmetic

[stack_bound.cpp](stack_bound.cpp) groups jobs by upper phase and next digit, as in [the batched search](bound_batch.cpp). A top group first produces the same list of symbols for all its jobs. The length and discrepancy of the rows **above** that list are charged once. Reading the list through a lower dictionary then adds the remaining levels, including the list itself.

At the first digit, at most one of the two signs gives strictly positive charge. The program chooses that sign using the total discrepancy. This choice is carried through every subsequent step, even if an individual later tile has the other sign. The highest bit of the lower phase field stores this choice and is removed before any lookup. No starting phase is discarded based on a complement argument. In a range \([i,j)\) there are \(j-i\) actual phases. The visits column counts the two first digits once per phase, then every allowed extension of every surviving path. The output histogram gives the exact number surviving to each positive length.

Two lower dictionary representations are supplied.

* [stack.hpp](stack.hpp), selected with `-DKOLA_FULL_STACK`, tabulates the total length, total signed excess and exit phase for each digit and every phase. At the next level prepend the single input digit to the contributions of its one or two child stacks, adding their totals.
* [stack_compact.hpp](stack_compact.hpp) stores one representative with the bottom color fixed to 1. It keeps the last length \(L_j\), last excess \(d_j\), and prior sum \(s=\sum_{i<j}d_i\). The other bottom color changes \(d_j\) to \(-d_j\), leaves \(L_j,s\) unchanged and reverses the last exit bit. Since \(d_i=2L_{i+1}-3L_i\) and \(L_0=1\),
\[
 H=3L_j-2-s,\qquad Z=s+d_j .
\]
The first nine outgoing color bits need only a 1024-entry table. The remaining 21 bits of the exit, 19 length bits, 11 signed discrepancy bits and 13 signed prior-sum bits fit in 64 bits. Every packing is range checked. At height \(j\) the sum of the full stack lengths over both seeds and all phases must be \(2(3^{j+1}-2^{j+1})\) by summing the individual row masses. The full signed sum is zero. Both dictionary builds check these identities.

A separate depth-first audit compiles [bound_sample.cpp](bound_sample.cpp) with `-DKOLA_STACK`. It stores total counts of twos directly in [reference_stack.hpp](reference_stack.hpp), orders the bits oppositely, and explores each score sign separately. The two witness paths in each audited range separately attain the peak charge and maximum length. [verify_bound.py](verify_bound.py) with `--stack` checks the range partition and histograms, and replays these witnesses by literal expansion, splitting at the last twelve levels in long examples. It recomputes the entire small case with a fresh trimmed derivative of every candidate.

For the [small example](data/stack12.csv) with \(h=12,\ d=8,\ Q=400\), the 4096 phases gave 402371 visits and 327805 positive paths. The peak charge was 15557 and the longest positive path had 112 digits. All 16 ranges have [independent witnesses](data/stack12_samples.csv).
