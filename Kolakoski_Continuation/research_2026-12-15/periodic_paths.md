# Separating short periodic paths by finite prefixes

17 December 2026 · Finite computation and an implication for return weights

A trit chooses one of the three marked positions of a run. The trit 0 selects the only child of digit 1, and trits 1 and 2 select the first and second children of digit 2. An infinite trit sequence determines one infinite key consisting of the seed and all entering colors. The [cycle criterion](key_cycles.md) uses the converse question. Can two different periodic sequences of trits give exactly the **same** infinite key?

Take every primitive trit word of length at most \(t\), keeping a distinguished starting point. Repeat each word forever. The following [searches](data/periodic_paths.csv) separate **every pair** for the indicated bounds. Depth counts the seed as the first bit. The last two columns refer to the last tested depth with any equality, which is two less than the separating depth. No optimality at an untested depth is asserted.

| \(t\) | Periodic paths | Separating depth | Last shared depth tested | Equal unordered pairs there |
|---:|---:|---:|---:|---:|
| 5 | 345 | 15 | 13 | 2 |
| 8 | 9,705 | 24 | 22 | 6 |
| 10 | 88,161 | 30 | 28 | 8 |
| 12 | 795,945 | 38 | 36 | 2 |
| 13 | 2,390,265 | 43 | 41 | 4 |
| 14 | 7,171,041 | 43 | 41 | 12 |
| 15 | 21,519,681 | 46 | 44 | 6 |
| 16 | 64,559,841 | 50 | 48 | 12 |
| 17 | 193,700,001 | 53 | 51 | 6 |

For example repeat the two trit words
\[
              1112122112221,\qquad 121010110120112 .
\]
Their first 44 decoded bits agree. The shared key, writing a 1 for digit 2 and putting the seed in the least significant bit, is \(1\,536\,665\,966\,431\). At depth 46 the keys are different.

## 1. A bound for every live key

Suppose the [return tests](key_cycles.md#the-test) hold at \(R>1\) for \(k\). Let \(f_j\) count paths with first return at \(j\) and \(M=\sum j f_jR^{-j}\). Every first-return path has a **primitive** trit word. Indeed, repeat the path forever. If the trits have a shorter period then at that shorter time the same infinite future decodes to the same key. This would give an earlier return. Two different first-return paths give distinct trit words, since the initial key and each chosen trit specify the next child.

Hence \(\sum_{j\le t} f_j\le1\) whenever the finite separation holds through period \(t\). If no such return occurs then \(M\ge t+1\). If one occurs, say at \(m\le t\), then
\[
                 M\ge t+1-(t+1-m)R^{-m}.                          \tag{1}
\]
There must be further first returns since \(R^{-m}<1\). We have \(R>1.49998\) by [tile growth](growth.md). Indeed if the seed is 2, the lengths grow at rate \(R\) by the cycle criterion. A seed 1 has just one child until reaching a seed 2, which must eventually happen under exponential growth.

For \(m=1\), the constant trit 0 only produces the key \(1^\infty\), which never grows. Constant trit 1 gives the [initial key](initial_chains.md), for which \(M>20\). Constant trit 2 has exactly the same return counts as constant trit 1 by reversal. To see this, reverse every finite expanded word. At each level the reversed list integrates with the last run color as its new first color. Its ordered children are the reversals of the children in opposite order, at every finite horizon. This defines an involution on infinite keys and swaps trits 1 and 2 while leaving 0 unchanged. It carries every first return to a first return of the same length.

For \(m\ge2\), (1) with \(t=17\) gives \(M\ge18-16/R^2>10.88\). The stationary probability of any single live key in the [path chain](key_renewal.md#4-weights-on-individual-paths), mixing all phases, is therefore **less than \(1/10.88\)**. Combining the enumeration with a three-occurrence exclusion [improves this to less than \(1/65\)](key_packing.md). The probability at a typical letter and the probability in a single chosen phase are different quantities. No existence of a live key follows.

## 2. How to reproduce the search

Encode a trit word by its ordinary base-three value with a leading marker 1. Rotations are distinct except when the rotation leaves the word unchanged. The number of primitive words of length \(n\) is \(3^n\) minus the numbers of primitive words at all proper divisor lengths. Sorting the pairs of full prefix and integer identifier gives the exact classes at each depth. Omit every singleton before going deeper since its key cannot match again. The checksum uses successive multiplications by \(1\,000\,000\,007\) and additions of the key then the identifier, starting at zero, modulo \(2^{64}\). The checksum is for replays. Equality uses the bits themselves. For the largest shared class the ledger retains the smallest key in a tie and the two smallest identifiers at that key.

The [enumerator](periodic_paths.cpp) decodes the required number of trits backward. The first child has the old key with the seed dropped. For a second child, first undo the transport through its sibling. Reversing one digit conjugates this transport to its inverse by the flip of all colors. A forward pass checks every trit and the overlap with the original key after one period. This overlap check uses a depth at least the period. A [separate decoder](periodic_replay.cpp) obtains the displayed examples by literal expansion for a complete period, then undoes the full prefix preceding the selected position with inverse tables constructed directly.

The [Python check](verify_periodic_paths.py) uses literal integration through periods five and eight, making 44,642 comparisons with the extended option. It also checks the trit-to-offset correspondence on every word of eight trits and verifies the renewal equations on two abstract substitutions, one periodic and both with a letter from which no return is possible. These examples check the counting formulas. Full separation at higher periods requires running the [native search](REPRODUCE.md#periodic-path-search).
