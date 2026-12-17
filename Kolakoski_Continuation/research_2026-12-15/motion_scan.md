# Prefixes that return every entering list

17 December 2026 · Finite calculation

For \(X=W=221121\ldots\) or \(K=1W\), take each nonempty prefix \(v\) of \(X\). Pass it through seven run decoders with each of the 128 choices of entering colors. Record the length if **all 128 lists return to themselves**. No condition is placed on the next digit. This is an identity in the entire depth-seven group, a stronger requirement than a return of one specified list.

The first length is **26,172,842** in both words. At depth eight the very same prefix changes 112 of the 256 lists, so it is no longer an identity. One reason for shared results is that if the last letter in a \(W\)-prefix is 1, then moving it to the front gives the \(K\)-prefix of the same length. Cyclic rotation conjugates the permutation. If the letter is 2 the two digit sums differ by one and the two permutations cannot both fix even a common single list through height two, by (1) of the [two-sum calculation](phase_probes.md).

## 1. From the finite test to a movement bound

Write \(m_h(v)\) for the fraction of lists at height \(h\) moved by the input. A nonidentity at seven has \(m_7\ge1/8\) by the [minimum degree](phase_code.md). Since \(m_h\) is nondecreasing, any exception to \(m_h\ge1/8\) at a greater height must occur in the identity table. Among those hits we record the histogram of \(256m_8\). A change of 16 or fewer lists thus identifies every prefix needing a further check.

This is a finite test motivated by the [ordinary frequency obstruction](prefix_motion.md). Even excluding small movement on a very long interval does not exclude it on an infinite sparse subsequence elsewhere.

## 2. Exact calculation

[The scanner](prefix_motion.cpp) uses products in reading order. Write \(U\) for the inverse permutation after the completed part of \(W\) and \(Q\) for the product of a nonempty prefix of the next tile. The two tests at that offset are
\[
              Q=U\quad (W),\qquad Q=U g_1^{-1}\quad(K)
\]
after projection to seven levels. Indeed the \(K\)-prefix has an additional letter 1 at the beginning and has length one larger. At level eight the number of disagreements in the corresponding comparison is precisely the number of moved lists, by invariance of Hamming distance under permutations on either side. After a complete tile of product \(P\), replace \(U\) by \(P^{-1}U\). The extra one-letter \(K\)-prefix cannot return.

For an eight-level action the changes to the last two bits are determined by the first six input bits. For the very last bit this follows from the fact that the two child flips of any section are equal. Thus storing the 64 outputs on inputs \(0,\ldots,63\), with the first entering color in bit zero, suffices. The action at any other input is obtained by exclusive-or with the additional high bits. Composition can be done with a single 64-way byte permutation and a high-bit correction. The code also has a scalar implementation.

The underlying driver is generated from the defining recursion of \(W\), with two layers of tile decoding. For each possible oriented tile the program checks its literal construction against the table of [lengths and outgoing colors](tile.hpp). The product inverse and a set of short fingerprints of **all** nonempty prefix products projected to seven levels are stored. Each fingerprint is inserted at a bin indicated by its hash, continuing cyclically through full bins as necessary. An exact match has the same hash and must be encountered before the first unfilled bin. Every positive filter test causes literal enumeration of the whole tile with both tests, including any collisions. Tiles crossing reporting boundaries are enumerated regardless of the filter.

The [summary](data/prefix_motion.csv) is cumulative through \(D_N=2\cdot3^N\) for \(W\), through \(D_N+1\) for \(K\). For each row the length sum of the hits is reduced modulo \(2^{64}\). The columns beginning with **m** give the histogram at level eight and are ordinary integer counts.

## 3. The first identities on eight levels

Through all prefix lengths at most \(45\,753\,584\,909\,922=D_{28}\) in \(W\), and one more in \(K\), the following table gives counts of prefixes. The last column gives the first identity at height eight.

| Word | Identity at seven | Exactly 16 moved at seven | Fewer than 64 moved at eight | First identity at eight |
|---|---:|---:|---:|---:|
| \(W\) | 1,362,092 | 10,906,336 | 1,325 | 24,463,234,024,144 |
| \(K\) | 1,362,911 | 10,906,776 | 1,346 | 24,463,234,024,144 |

These are **all** the identities at eight in the interval except for one more in \(K\) at length \(24\,881\,479\,891\,082\). Before the first identity, the first prefix moving exactly 16 of the 256 lists occurs at \(5\,238\,850\,333\,082\) in both words.

Here is how to keep every exception to movement by at least a quarter. The proportion moved cannot decrease with height. Fewer than a quarter moved at seven forces identity at six by the [minimum degree](phase_code.md) there. In the kernel from seven to six the only nonempty flip sets of size below 16 among the 64 six-bit inputs are the eight sets specifying their first three bits. This is checked by enumerating the binary code. Thus either zero or sixteen of the 128 seven-bit inputs move. When comparing two products with relative movement this small, their first six output bits agree exactly. The discrepancy in the seventh bit depends only on the first three input bits, since a phase permutation and its inverse carry prefix classes to prefix classes.

The second pass of the scanner uses this observation. For the first sixteen inputs, remove from bit six (numbering from zero) the bit at the corresponding input with input bit three set. This cancels the possible discrepancy and gives the same fingerprint for every required match. With this filter every candidate offset is kept. Checkpoints of exact products every 64 letters permit direct comparisons at the retained offsets. False positives in the filter cost time only.

The [second summary](data/quarter.csv) has two rows per word at each endpoint, distinguished by the number moved at seven. On zero-movement rows all fields from the first search agree. The [list of 2,671 exceptions at eight](data/low_motion.csv) contains both origins. It is checked against the summary at every endpoint. The length column always refers to the stated word, including the initial 1 when present.

## 4. At least a quarter at every height from nine on

**Result.** In the entire stated range for both starts, every nonempty prefix moves at least one quarter of the entering lists at every height \(h\ge9\). In particular there is no identity at nine in this range.

The [forward product search](motion_follow.cpp) replays the 2,671 exceptional prefixes with ten entering bits. Here are the observed minima **among those exceptions to the height-eight test**.

| Start | Least number moved out of 512 at nine | Least number moved out of 1,024 at ten |
|---|---:|---:|
| \(W\) | 208 | 680 |
| \(K\) | 200 | 648 |

Both minima in \(K\) occur uniquely at length \(4\,965\,826\,106\,536\), moving 48 of 256 lists at height eight. At the first height-eight identity in each word the counts rise from zero to 304 and then 792. At the second such identity in \(K\) they rise to 256 and 792. Every omitted prefix already moves at least a quarter at eight. Since the fractions cannot decrease, this proves the result. The argument does not assert that 200 is the minimum over all prefixes at nine.

The program composes the complete actions of tiles in reading order. When a requested length falls in a tile it replays that tile letter by letter and checks its final product. The seven- and eight-bit projections must recover the input counts. Repeating the three identities at eight with another table depth gives all six higher counts again. Rows are ordered by the number of letters read in \(W\), so for identical prefix lengths the \(K\) row comes first.

## 5. Cross-checks

The [Python check](verify_motion.py) builds the generators by literal expansion and uses **all 256 outputs**. It splits the word into 16-letter blocks. A dictionary of the inverse products of their prefixes gives all possible starting products at level seven for a match. It then compares the actual level-eight permutation at every hit. With the extended option it reproduces both tables through \(D_{16}=86\,093\,442\). The same check tests the arithmetic movement inequalities and the construction of consistent positive length labels in the [motion theorem](phase_motion.md).

In a separate direct run the native program applied the two generators one letter at a time through \(D_{17}=258\,280\,326\). All rows agree with the tile scan. This check shares the eight-level representation but uses no fingerprints.
