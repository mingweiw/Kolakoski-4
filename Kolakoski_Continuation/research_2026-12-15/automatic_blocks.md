# Lower bounds for automata from marked block centers

16 December 2026

In this test a deterministic finite automaton with output reads the index **most significant digit first**, in base \(k\ge2\), with no need for leading zeros. It must give the digit at that zero-based index of \(W=221121\ldots\), or of \(K=1W\). The bound applies even to an automaton required to agree only **on a finite prefix**. The separate [infinite argument](automatic.md) explains what would follow if it produced all digits.

## 1. Equal states imply equal aligned blocks

Let \(B=k^j\). When an automaton has read a positive integer \(p\), the outputs for \(p B+i\) for \(0\le i<B\) are obtained by appending the \(j\)-digit representations of \(i\), using leading zeros just in this suffix. Thus the states after two positive numbers \(p,p'\) must be distinct if the two aligned \(B\)-blocks differ. There is no requirement that the representations of \(p,p'\) have equal length.

A first bound works for every base, using only [the first collision table](data/first_collisions.csv). With \(I_X(n)\) the second start of the first repeated \(n\)-word, all aligned \(B\)-blocks with \(1\le p\) and \(pB<I_X(B)\) must be different. This gives at least \(\lfloor(I_X(B)-1)/B\rfloor\) states. We can do better by allowing many repeats and counting enough **different** blocks.

## 2. A marked address determined by the raw word

At height \(h\), use the true run partition of \(W\). Its ordered tiles are the \(h\)-fold expansions of the successive digits, with first colors chosen at their actual cuts. A mark inside a tile has address given by the seed, the \(h\) colors and its offset from the beginning of that tile. Let \(M_h\) be the maximum possible tile length over both seeds and all \(2^h\) choices of colors.

**Lemma.** If a site in a block is at distance at least \(3M_h\) from its first and last sites, its address through height \(h\) can be recovered from the raw block and the relative position of the site.

At every level through \(h\) at least three tiles on either side of the marked tile are touched. Indeed a tile and just two more cover at most \(3M_h\) sites including the mark, and tile maxima are nondecreasing.

Repeatedly take run lengths while removing exposed singletons. We show inductively that at each level the retained letters form a consecutive interval of true ancestors including the marked one, missing at most three touched ancestors on each side. This holds initially. At the next step the current mark therefore belongs to an observed run. If this run is discarded at the left, all touched sites up to the end of this run are contained in the at most three previously omitted sites and the one exposed singleton. But at least four runs are touched up to and including this one, which is not clipped at its far end. Even if the first contributes just one site, the next three contribute at least four by absence of triples in the run-length row. Thus the marked run cannot be lost at the left. The right end is identical. The same four-run count bounds the number of discarded runs before and after the marked one by three. This proves the induction.

At every step the mark and its containing run therefore survive. Record its offset in that run, and the color and length. The chain of marked sites gives exactly the claimed address. For instance to reconstruct the tile, start from the last ancestor, integrate down and use the recorded color of the marked run and the parity of its position in the current parent word to recover each first color. Add all run lengths preceding that marked run and its recorded within-run offset to get the new position. This construction is independent of what happens outside the block.

Use the site at \(\lfloor B/2\rfloor\) in each positive aligned block of \(W\). In \(K\) the same physical site is at \(\lfloor B/2\rfloor+1\) in the corresponding aligned block. Both are in the common part of the two words, and the lemma applies simultaneously if
\[
                   \lfloor B/2\rfloor\ge3M_h,\qquad
                   B-\lfloor B/2\rfloor\ge3M_h+2.                  \tag{1}
\]
Distinct marked addresses therefore force different states in either automaton. This uses only one implication. Distinct blocks can have the same marked address.

## 3. Counting all the centers

The [counter](automaton_blocks.cpp) puts the keys \(z\) in the usual integer order, seed minus one in bit zero, first color minus one in bit one and so on. For a site at offset \(i\) assign the integer
\[
                          i+\sum_{z'<z}L_h(z').
\]
These ranks occupy disjoint intervals of total length \(2\cdot3^h\). For every requested \(B\) mark a separate bitmap, with one bit per rank. The number of occupied bits is the lower bound. This counts distinct addresses exactly. The sum modulo \(2^{64}\) of the occupied ranks is a checksum only. The test option that reduces the bitmap size is for benchmarking and must be unset for the full count.

The high cut file from [the global scan](long_scan.cpp) permits independent ranges. At each range the upper integrations emit the driver digits for the lower \(h\)-level table. For every lower tile advance its position by the actual length. When a requested site is crossed, the key and its offset are known. End checks compare the physical position and **both** pieces of the phase with the next high cut. The count of sites visited must be \(\lfloor M/B\rfloor-1\) for prefix length \(M\). The small check [reconstructs addresses directly from raw digits](verify_automata.py), recomputes the ranks and compares the two starting conventions at every mark.

For the large calculation \(h=22,\ M_h=15\,320\) and \(B\in\{2^{17},3^{11},10^5\}\). All three satisfy (1). There are \(62\,762\,119\,218\) bits per full bitmap. The command accepts one to three widths, so a single width can also be checked at a time.
