# Exact first returns and the lag-16 exception

15–16 December 2026

An \(h\)-tile is indexed by a seed digit and a list of \(h\) entering colors. The phase at the next tile is obtained by reading the seed through the run decoder. The event at lag \(d\) is that **both** the seed and the entire phase list recur, measured in numbers of tiles. A first return additionally requires the absence of the same pair at all earlier positive lags. Odd lags are impossible as soon as \(h\ge1\), since the top color toggles at each step.

The [band theorem](return_bands.md) uses the probability at a uniform *physical site*. The probability at a uniform *cut* answers a different question. Both are computed here without random sampling.

## Two probability spaces

Take the top driver from the canonical law \(\rho\). At a random \(h\)-cut, the entering colors are independent fair bits, independent of this top row. One proof conditions the first \(h\) trits of a canonical site to be singletons or first children. The \(h\) starting colors and the top digit are fair and the higher trits retain their product law. At a random physical site, reweight this experiment by the tile length \(L_h\) divided by \(q^h\), where \(q=3/2\). Every offset of a given oriented type gives the same lag.

For a finite top word \(v\) of length at least two, reject a triple and otherwise take its run lengths, dropping an exposed singleton at either end. Write \(\partial v\) for the result. Then
\[
 \rho[v]=\tfrac13\rho[\partial v],\qquad
 \rho[1]=\rho[2]=\tfrac12,\qquad \rho[\varnothing]=1.
\]
Indeed anchor at the first internal color change of the observed word. The anchor is a run cut of intensity \(1/q\). Its entering color has probability \(1/2\) and fixes the alternation. The two possibly incomplete singleton end runs only require one available site, while a double requires the full length two. This gives exactly the trimmed derivative condition on the parent observed from the cut. This is the cylinder rule in [the parity paper](../background/650.md). It proves positive mass for every retained cylinder. The total masses are checked at every length in the enumeration.

## Exact enumeration

[returns.cpp](returns.cpp) extends all positive cylinders one letter at a time. For each even \(d\) it retains the words \(v\) of length \(d+1\) with \(v_0=v_d\). For the intervening word \(u=v_0\ldots v_{d-1}\), propagate a phase through every letter, recording earlier visits. A failure of the phase test at one height rules out all extensions of those bits. Both choices of the last color have the same equality tests at the given height and give equal tile lengths. One representative suffices, with both extensions retained for the next height.

The [second implementation](return_lift.hpp) stores all trimmed derivatives while extending a prefix. A newly completed double or a newly internal singleton can add just one digit to the next derivative. It lifts the entire phase trajectory to the next height using the parities of individual lengths. The cumulative XOR of those parities gives the entering color at every intermediate position. A nonzero final XOR rules out a return.

At height \(k\ge2\) flipping either of the last two entering colors toggles that bit throughout the trajectory. In fact the penultimate change complements the penultimate output without changing its length. Hence the return and first-return flags are identical for four choices. Each pair of complementary penultimate words has symbol sums adding to three times their common length. The two last-color choices then give total mark weight \(6L_{k-1}\) for the four choices. At the next height the penultimate choice must be separated again. At height one there are just two choices. Both implementations agree on all integer entries through lag 100 and again at lags 448, 450 and 452.

The [six-letter implementation](return_blocks.hpp) lifts only the phases entering blocks of six letters, using a last block of two or four if necessary. There are exactly \(4+10+18=32\) possible smooth blocks at these three lengths, as checked by the cylinder rule. One 32-bit mask stores the change of the final bit for every block at fixed earlier bits. The invariance under the two flips reduces the table index at height \(k\ge2\) to its first \(k-2\) bits. The exclusive prefix XOR of the block changes gives the required bit at each block boundary. A zero terminal XOR tests the endpoint.

Testing only at those boundaries could miss earlier returns. To avoid this, through height nine we also tabulate the complete (seed, phase) pairs at offsets 0, 2 and 4 that lie inside each block. We omit the starting position of the whole word. At height nine retain **every** earlier match. A match at any greater height must already have matched one level below. Recompute only those candidates, reading at most four letters from their respective block boundaries. This proves by induction that the first-return flag includes all intervening positions. The fourfold symmetry applies at all positions, including these interior ones.

The [raw table](data/returns.csv) uses the integer base \(C=2\cdot3^{24}\). Each word has weight \(C\rho[v]\). At a cut, add this weight for every successful phase and divide by \(C2^h\). At a physical site, multiply also by \(L_h(v_0,\phi)\) and divide by \(C3^h\). The four numerators distinguish the two sampling laws and first versus unrestricted returns. The support column counts the number of top words admitting at least one phase, and the maximum counts the greatest number of fixed phase lists for a single word. Denominators and sums use 128-bit integers.

The [summary](data/return_summary.csv) adds disjoint first-return events. It uses the least \(m\) with \(m^{12}\ge 2^{5h}\). Since odd lags are impossible, all lags through \(m\) are covered as soon as the last computed even lag is at least \(2\lfloor m/2\rfloor\). A blank entry means the computation does not reach that cutoff.

| \(h\) | Cutoff \(m\) | \(\Pr_\rho\{R_h>m\}\), physical mark |
|---:|---:|---:|
| 7 | 8 | 0.997256515775 |
| 10 | 18 | 0.995423762939 |
| 12 | 32 | 0.996911123614 |
| 14 | 58 | 0.998385198122 |
| 16 | 102 | 0.999296826315 |
| 18 | 182 | 0.999670863603 |
| 19 | 242 | 0.999777292145 |
| 20 | 323 | 0.999850145067 |
| 21 | 431 | 0.999899549069 |
| 22 | 575 | 0.999932779869 |
| 23 | 768 | 0.999954903212 |
| 24 | 1,024 | 0.999969809185 |

The calculation covers every even lag through 1,024 and every height through 24. This completes every displayed cutoff. At height 24 the probability of a first return by 1,024 under physical sampling is exactly
\[
     \frac{4\,816\,427\,858\,217\,312\,120}{159\,532\,886\,153\,745\,019\,726\,722}.
\]
At a cut it is \(285\,887\,632\,515\,840/9\,476\,762\,676\,643\,233\,792\). The numerator at the physical mark uses the lengths of the tiles that actually return. The last lag uses 7,276,922 positive cylinders. Of these, 3,650,166 have equal end digits and 133,556 admit a returning 24-bit phase. The second run reproduced all 24 height rows at lag 574 before advancing.

For example at \(h=18\) the probability of a return by 182 is exactly
\(72027543658367520/218837978263024718418\). The complementary event appears in the ergodicity test. Small first-return probabilities over a finite range cannot establish divergence across an infinite sequence of height ranges.

[verify_returns.py](verify_returns.py) reconstructs small examples without the derivative probability formula. It enumerates all marked offsets in an auxiliary tile and appends the expansion of a virtual neighboring seed 2, omitting its final site. This gives enough of the true right context once the minimum virtual length exceeds the lag. At each integration the common prefix is preserved to within the last site of the virtual word, since each agreeing symbol gives identical runs and a final run loses at most one site. Every top window therefore has the correct multiplicity under the uniform marked address law. Literal expansion in every orientation then supplies the return and first-return numerators.

## A sharp jump after the short distances in the archive

For a specified intervening word and phase, write \(l_j\) for its length after \(j\) integrations. Returning with the first \(h\) phase bits equal is precisely the test that \(l_0,\ldots,l_{h-1}\) are even. If the next length is odd then two tiles with the same seed have complementary final colors at height \(h+1\). This explains the difference of one between the matching height in this table and the complementary height in [the archived short-distance calculation](../background/888.md).

| Lag in the driver | Greatest matching height for a smooth driver | Greatest complementary height |
|---:|---:|---:|
| 2 | 1 | 2 |
| 4 | 2 | 3 |
| 6 | 4 | 5 |
| 8 | 7 | 8 |
| 10 | 17 | 18 |
| 12 | 6 | 7 |
| 14 | 3 | 4 |
| 16 | at least 54 | |
| 18 | 17 | 18 |
| 20 | at least 54 | |
| 22 | at least 54 | |
| 24 | at least 54 | |

In particular, among all admissible smooth drivers and phases, the **minimum possible positive return lag is 16 at every height from 18 through 54**. This assertion has two parts. The earlier lags are excluded by exhaustion, and one explicit driver segment and phase attain the upper bound at every one of these heights. It does not require all of these phase choices to occur in the prescribed classical word.

Take the top word \(2211211221211212\) followed by another 2 and the entering phase integer \(35723829616077\) in 54 bits. Bit zero is the top choice. Zero means color 1 and one means color 2. The 17-digit cylinder has positive probability by the trimmed derivative rule. All 54 tested lengths in [the witness record](data/lag16.csv) are even, ending with \(33\,969\,016\,870\) symbols in the last tested row. [fixed_witness.cpp](fixed_witness.cpp) checks this by streaming the actual words through a pipeline of alternating run decoders. Blocks of 16 input letters preserve the next entering color. The program flushes the last partial blocks from top to bottom. It uses no table of phase permutations.

For the separate exhaustive calculation, [fixed_stems.py](fixed_stems.py) groups the intervening words under rotation and reversal, retaining an original admissible representative and the number of original words. Rotation conjugates the phase permutation by the motion along the rotated prefix. Reversing the word conjugates its inverse by the flip of all colors. In fact reversing a run expansion uses the complements of the outgoing colors as its entering list. Thus both operations preserve fixed-phase counts without requiring the rotated top cylinder itself to be valid.

[fixed.cpp](fixed.cpp) begins at the empty phase and extends every survivor at every level. At depth \(j>0\), the two choices of the last color produce equal \(l_j\). Either both fail the next parity test or both have two extensions. For speed the program expands the upper part directly and processes the lower part with a bounded table. The [full record](data/fixed.csv) retains, at every tested lag and height, the number of surviving cylinders and classes, the maximum number of fixed phases and one witness attaining that maximum. A zero row closes a search exactly. A positive row at height 54 gives a lower bound only. No infinite fixed phase ray has been inferred. [verify_fixed.py](verify_fixed.py) compares the overlapping support and maximum columns with the unrestricted positive-cylinder computation and checks short expansions literally.

## Realization in the prescribed classical word

Use zero-based positions in \(W=221121\ldots\), with \(K=1W\) the usual one-start word. Set \(S(m)=\sum_{i=0}^{m-1}W_i\). The \(h\)-tile of index \(i\) starts at physical position \(S^h(i)\) in \(W\). Bit \(j\) of its entering phase is \(1-(S^j(i)\bmod 2)\) for \(0\le j<h\), since run zero at every level starts with color 2. The seed is \(W_i\). Thus the following witnesses specify actual tile returns. The lag is in the driver, even when the two physical starts are very far apart.

| Heights | Exact minimum lag in \(W\) | Witness index \(i\) at the last height |
|---:|---:|---:|
| 1 | 2 | 3 |
| 2 | 4 | 0 |
| 3–4 | 6 | 10 |
| 5–7 | 8 | 822 |
| 8–17 | 10 | 3,126,790 |
| 18–36 | 16 | 16,600,677,500 |

The proof combines the universal exclusions above with just one witness in the row for each range. A witness at height \(h\) also works at every smaller height. Although the witness search used a finite prefix, the **minimum lag** concerns the whole infinite word, because the lower bounds have no restriction on the position. They apply in \(K\) as well. Each displayed pair in \(W\) gives one in \(K\) by adding one to both indices, since \(S_K(t+1)=1+S(t)\) and the first run of \(K\) has color 1. The numerical minima do not identify a limiting growth rate.

In particular \(W[591396796:591396813]=22112112212112122\), using a half-open interval. The two 33-bit phase integers are both \(6344711629\). Among the first \(2^{30}\) driver letters with both endpoints in the prefix there are 514 pairs at lag 16 matching at height 22, nine at height 28, two at height 32 and one at height 33. For this last pair the next length difference \(S^{33}(i+16)-S^{33}(i)=10215651\) is odd. These particular starts cease to match at height 34.

The [native table](data/native.csv) records all even lags from 2 through 18, counts of pairs and the first start if there is a match. [native.cpp](native.cpp) checks the first 22 colors for every eligible pair. Only the lag-16 survivors require a replay of their checkpoint ranges at height 33. [verify_native.py](verify_native.py) uses literal small-row expansions to check counts on an initial segment, then expands each reported intervening word to verify all recorded phase differences. The [standalone prefix-sum check](integrals.cpp) needs no checkpoints and uses the opposite bit order for phases. While scanning \(W\) in large tiles, it accumulates both lengths and digit sums. It literally expands any tile containing a requested position. In this way it computes [both endpoint orbits](data/native_witness.csv) successively, including the last odd difference.

The [longer search](lag_cuts.md) found 171 height-31 lag-16 matches inside the first 109,582,353,885 driver digits. In particular, the earliest height-36 match starts at index 16,600,677,500. Its 17 digits are \(22121121221121122\) and both 36-bit phase lists equal \(46057674339\) in the unshifted convention. The last even displacement is \(22\,981\,758\) at level 35 and the first odd displacement is \(34\,472\,291\) at level 36. This gives the last line of the table.

There are exactly three such height-36 matches and **no** height-37 match at lag 16 with both endpoints in this prefix. See the [full classification](lag_cuts.md#4-complete-classification-in-this-prefix) for the other two starts and the check of the extra initial site in \(K\). The minimum-lag claim through height 36 holds without a prefix restriction. The negative result at height 37 requires the restriction.
