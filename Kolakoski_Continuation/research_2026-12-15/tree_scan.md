# How far do the odd circles cover the smooth language?

17 December 2026 · Finite calculation and reconstruction

Use the [odd circle](odd_circles.md) \(w_j=I^{2j}(1^{2^j})\), of length \(n_j\). Here \(I\) integrates alternating runs starting at 1. We count occurrences on the periodic repetition of the circle at all starting sites modulo \(n_j\). In comparisons with the classical sequence we count only words wholly contained in the indicated prefix of \(K=122112\ldots\).

The height of a word is its number of trimmed run derivatives down to 0 or 1 letters. Let \(a_j\) be the last height through which **every** nonempty smooth word occurs on the circle. Define \(k_j\) for the length-\(n_j\) prefix of \(K\) in the same way. For each height \(H\le 2j\) let \(E_{j,H}\) denote the largest relative error among all smooth words through that height, compared with their [canonical probabilities](tree_windows.md). The error here is a fraction, so \(0.1\) means ten percent.

## 1. Coverage and errors

The count range is for the keys at \(a_j\). One key specifies a seed digit and all the entering colors. The next column counts missing **keys** at \(a_j+1\). Many different words may have the same key. The last two columns compare \(H=j\) and \(H=2\lfloor0.49998j\rfloor\). The latter is a height with a [probability theorem](tree_averages.md) when labels are chosen randomly. The present data use the deterministic labels throughout.

| \(j\) | \(a_j\) | \(k_j\) | Count range | Next absent | \(E_{j,j}\) | \(E_{j,2\lfloor0.49998j\rfloor}\) |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 5 | 4 | 2 to 4 | 30 | 0.364211 | 0.317895 |
| 8 | 8 | 8 | 3 to 18 | 8 | 0.817410 | 0.234044 |
| 10 | 10 | 11 | 10 to 37 | 8 | 0.660783 | 0.206936 |
| 11 | 12 | 12 | 2 to 26 | 468 | 0.675697 | 0.336568 |
| 12 | 13 | 13 | 3 to 33 | 126 | 0.496141 | 0.162161 |
| 13 | 14 | 14 | 9 to 47 | 24 | 0.476199 | 0.223516 |
| 14 | 16 | 16 | 2 to 31 | 4,372 | 0.338781 | 0.117331 |
| 15 | 17 | 17 | 3 to 39 | 1,024 | 0.306272 | 0.168355 |
| 16 | 18 | 18 | 7 to 57 | 108 | 0.257016 | 0.0805696 |
| 17 | 20 | 20 | 1 to 37 | 38,414 | 0.211043 | 0.130482 |
| 18 | 21 | 21 | 3 to 48 | 7,372 | 0.180395 | 0.0511858 |
| 19 | 22 | 22 | 9 to 63 | 448 | 0.159379 | 0.0854178 |
| 20 | 24 | 23 | 1 to 41 | 338,808 | 0.131747 | 0.0434454 |
| 21 | 25 | 25 | 3 to 54 | 47,820 | 0.108509 | 0.0684397 |
| 22 | 26 | 26 | 8 to 72 | 1,864 | 0.0987095 | 0.0292906 |
| 23 | 27 | 27 | 18 to 104 | 8 | 0.0795675 | 0.0442814 |
| 24 | 29 | 29 | 4 to 62 | 286,180 | 0.0696505 | 0.0203797 |

At round 24 the circle has 3,673,839,902,589,915 positions. A reverse traversal at height 30 on half the copies, followed by projection, recovers the counts through height 28 from a separate forward traversal. The [omission list](data/tree_lost24.csv.gz) has 286,180 keys at height 30. Every key at height 29 occurs at least four times.

The [comparison at round 23](circle_gaps.md) counts all height-28 words in exactly one sample. It also illustrates a general [reflection and parity formula](circle_axes.md).

The exact integers are in the [key census](data/tree_incidence.csv), [length table](data/odd_circles.csv) and [classical coverage table](data/height_coverage.csv). For minimum and maximum counts \(l,u\) at height \(H\), the [cyclic word formula](tree_windows.md#3-the-cyclic-formula-and-the-reverse-inequality) gives exactly
\[
        E_{j,H}=\max\{n_j-2\cdot3^H l,\;2\cdot3^H u-n_j\}/n_j .
\]
Every key occurs if and only if every word through that height occurs. For the forward implication, project the complete tiles to all smaller heights and use the guard construction on a circle. For the converse, each key has a smooth test word requiring exactly that key. For \(k_j\) take the greatest consecutive height for which all the first arrivals in \(K\) have finished by \(n_j\). The first discrepancy between the two coverage columns goes in one direction and a later one in the other. The sample does not establish that either height difference or relative error remains bounded as \(j\) increases.

## 2. A missing word that can be located

Take \(j=22\), with \(n_j=181{,}424{,}193{,}406{,}557\). Both samples contain all smooth words through height 26, and both miss some at height 27. Their common prefix is just 147,322,647 digits. At height 26 all \(2^{27}\) keys occur on the circle. At height 27 the smallest absent key is 248166. Write the seed minus one in bit 0 and the entering colors minus one in bits 1 through 27, from the top down. The shortest guarded word at this key has length **201,834** and its anchor lies 72,077 sites after its beginning.

~~~sh
python3 -B tree_witness.py --word 22 27 min > missing27.txt
sha256sum missing27.txt
~~~

With a single final line feed the file has the following SHA-256 digest.

~~~text
bb836f9b951f2e24b705c9753c02e4bdc695096bdf03c73fdaea89e1595846b0
~~~

In \(K\) this word first occurs at **27,115,071,767,378**, numbered from zero. It finishes well inside the comparison prefix. To find the first occurrence, use the [arrival formula](appearance.md#1-why-records-suffice) for the indicated single-seed key. At the three initial cuts in \(W\) the keys are 268435455, 257895645 and 128947822. The target first occurs at driver position \(477{,}254{,}170\), physical cut \(27{,}115{,}071{,}839{,}454\), with width 61,294. Subtract the left margin and add one for \(K\). The [second search](first_replay.cpp) with a different driver verified the first hit and exclusion of all earlier eligible cuts. At the recovered start the [digit index](word_index.md) reproduced the entire witness for each convention.

This word shows why agreement on the last fully covered height does not imply agreement on the missing words. The height-27 failure in the classical prefix also follows directly from its much later [last arrival](height_coverage.md) at prefix length 291,920,072,485,008.

## 3. How the counts are computed

For a chosen \(r\le j\), start \(2r\) levels up, with \(2^r\) copies of \(w_{j-r}\). The [counter](tree_incidence.cpp) visits each marked letter and records its key. For the short inputs a direct serial run checks the parallel copies. To descend one level, replace every key by its one or two child keys as in [the projection formula](finite_keys.md#1-the-finite-state-question-is-exact). Count the two children separately, transporting the higher colors through the first child before recording the second. This gives all smaller heights without reconstructing the long circle.

At even starting height \(2r>0\) we can count just the first \(2^{r-1}\) copies. At the halfway point the entering list differs from the initial list in precisely its final two colors, by the [pair identity](odd_circles.md#4-how-the-circle-calculation-skips-digits). The flips of these colors are independent of their initial settings. Thus the last pair is complemented throughout the matching copy while all preceding bits agree. Store only the representative of each such pair with the highest bit clear. Each member gets the stored count. This pairing commutes with projection as long as both flipped bits survive. At height two restore all entries before projecting further. Since the paired entry is always larger as an integer, taking the first extremizing key among representatives still gives the first over the whole range.

For rounds 20 through 22 the paired computation started at height 28. The unpaired computation started at 24, with a different driver. Every common ledger entry agreed. The other checks include total counts by seed on the known smaller circles, monotonicity of the maximum error, rotation incidences through round eight and 5,658 direct checks of guarded words. The [reconstruction script](tree_witness.py) takes both extremizing keys on every line and verifies by run reading that the reconstructed words have the required anchors. The [reproduction guide](REPRODUCE.md) gives the complete sweeps.

~~~sh
python3 -B verify_tree_averages.py --extended
python3 -B tree_witness.py --check
python3 -B tree_witness.py
~~~

The last command prints exact fractions. A blank next-absent column would mean that all heights measured were covered and no first failure was tested. An absence on a circle makes no assertion about absence in the infinite classical sequence.
