# Closest pairs from matching the two sides of a cut

17 December 2026 · Proposed proof and finite calculation

For two copies of the **million-digit prefix of \(W\)** the least possible separation of their starts, over all smooth rows, is
\[
                   \boxed{400\,575\,962}.
\]
The same answer works for every length from 756,961 through 1,135,449. The [standalone construction](million_pair.py) needs only Python. It produces both copies from a driver of 1,398 letters and compares both against a direct run generator. The lower bound requires an enumeration and an interval estimate. The question of seeing this particular minimum in \(W\) remains open here.

## 1. Larger exact entries

The initial [distance argument](initial_spacing.md) applies unchanged. Write \(b_h\) for the first length at height \(h\). Let \(G(n)\) denote minimum separation for the length-\(n\) prefix of \(W\). Over one range it is the minimum of \(\ell_h(v)=|I_2^h(v)|\) where \(v\) starts with 2, \(v2\) is smooth, and \(\ell_0(v),\ldots,\ell_{h-1}(v)\) are all even. Here \(I_2\) expands run lengths beginning with color 2.

| \(h\) | \(n\) | Shortest driver | \(G(n)\) | Lower bound for lags above 4,096 |
|---:|---:|---:|---:|---:|
| 28 | 224,306–336,449 | 1,110 | 94,756,897 | 333,172,877 |
| 29 | 336,450–504,647 | 1,346 | 172,095,091 | 499,738,349 |
| 30 | 504,648–756,960 | 1,398 | 267,051,392 | 749,576,390 |
| 31 | 756,961–1,135,449 | 1,398 | 400,575,962 | 1,124,318,203 |
| 32 | 1,135,450–1,703,196 | 1,398 | 600,862,759 | 1,686,408,050 |
| 33 | 1,703,197–2,554,845 | 2,342 | 1,513,487,999 | 2,529,508,513 |
| 34 | 2,554,846–3,832,291 | 2,658 | 2,581,429,938 | 3,794,122,275 |
| 35 | 3,832,292–5,748,473 | 2,658 | 3,872,144,072 | 5,691,020,336 |
| 36 | 5,748,474–8,622,645 | 2,658 | 5,808,219,287 | 8,536,346,708 |

For these nine heights the numbers of eligible drivers through lag 4,096 are 320, 154, 83, 37, 18, 6, 3, 2 and 1, respectively. Each minimum is unique. The last column is obtained by starting the [integer recurrence](initial_spacing.md#3-converting-exclusion-to-physical-distance) at 4,098. Every displayed minimum lies strictly below that column. The driver records, including the printed letters of each winner, are in the [large-spacing table](data/spacing_large.csv). The [joint table](data/spacing_bounds.csv) combines the two searches.

## 2. A search without visiting every prefix

Every word of height \(t\) with phase \(f\) and terminal \(s\in\{0,1,2\}\) belongs to a [rectangle](coverage.md). Let \(V\) be the longest word with these coordinates, let \(V[A:B]\) be the shortest, and let \(m\) be the cut in \(V\) before the descendants of the terminal. Empty terminals are allowed. At positive height \(A\le m<B\). Every word in the rectangle is exactly one interval
\[
             V[i:j+1],\qquad 0\le i\le A,\quad B-1\le j<|V|.
\]
The driver \(v\) is \(V[i:j]\), excluding its final test letter. Both \(V_i\) and \(V_j\) must be 2.

For a list of \(D\) entering colors let \(g_w\) transport the list across the word \(w\). It is a permutation. Let \(e=2^D\) denote a list of \(D\) twos. Then
\[
       g_v(e)=e
       \quad\Longleftrightarrow\quad
       g_{V[i:m]}(e)=g_{V[m:j]}^{-1}(e).                         \tag{1}
\]
On the left in (1) are the first \(D\) evenness tests. This includes even driver lag. Each left value is computed once for an eligible \(i\). Each right value is computed once for an eligible \(j\). Matching the lists uses an exact array indexed by the binary phase, retaining **every** equal entry. A different split between the two endpoint ranges gives the same test. The length cutoff is applied before accepting a match. There is no probabilistic hashing.

The [program](spacing_boxes.cpp) uses \(D=16\). It tests every match a second time to 21 bits and then, where needed, through 24 or more. Beyond 24 it records all the physical distances through the last successful level. If all tests pass the configured ceiling, the program stops with an assertion. A ceiling cannot silently be mistaken for a failure.

## 3. Computing the lists

A depth-\(d\) packet is the expansion of one letter with \(d\) entering colors. For each such packet store the action on 16 colors. The last two bits change by xor with constants depending only on the lower 14 bits. This follows because the length after \(r\) expansions is independent of the last color used. One exact xor mask per 14-bit address therefore suffices. For inverse transport read the reversed packet between two complementations. The reversed word is the packet with the same seed and the complemented outgoing colors. The program checks this equality as strings and checks inversion of the action tables.

In a rectangle taller than \(d\), form the longest word through height \(t-d\) and track its shortest interval and central cut. Undo the digits to the left of the cut to obtain the entering colors at its left end. Each digit now expands to a packet. Add the longest possible external left and right guards, and use the obligatory guard lengths at the two endpoints of the shortest interval to update \(A,B\). The left guard sequence at a cut depends only on the entering colors there. The right sequence after a packet depends only on the corresponding outgoing colors. This is just the inverse derivative construction with one guard per side per step. For small rectangles the code writes out both sides directly.

Move inward from either end of the rectangle. At each packet, advance all existing candidates through the entire packet by the precomputed map. Insert the new candidates from its partial suffixes on the left, or its reversed partial prefixes on the right. A left candidate includes the starting 2. A right candidate omits the final 2. Record the actual letters for the longer test only when a pair passes (1) and the lag cutoff.

For a separate count of **all** words at each lag, add a tent for every rectangle. The lengths are the shortest length plus the sum of two integer offsets in independent intervals. Hence four changes to the second difference of the count array suffice. The two singletons of height zero are added separately. The required top height is the last one whose [minimum length](data/height_counts.csv) is no greater than the lag cutoff plus one. At cutoff 4,096 this is 18, because the least height-18 and height-19 lengths are 3,437 and 5,156.

## 4. Independent checks through lag 4,096

The rectangle search counts 169,184,053,854 words of odd length up to 4,097, including the two singletons. At every length the sum agrees with the independent count from strong words. With the two specified end letters and positive lag, 1,288,693 words pass the first 16 bits, 644,270 pass 17 and 5,181 pass 24. These numbers refer to **all** matching words, including ties.

For each lag through 2,048 the [prefix enumeration](initial_spacing.cpp) gives the same 17-bit count and, whenever the rectangle search finds a match, the same maximum height and number of maximizers. The first witnesses and ordered checksums at every lag reaching 24 also agree. The [ledger of matches](data/spacing_hits.csv) stores exact coordinates \((t,f,s,i)\) for every word passing 24, so none has to be inferred from a checksum. The [second reader](spacing_replay.cpp) constructs both guarded words independently and reads the driver **backward** starting in color 1. At each successful level it checks the recorded length, the return of all colors, and the odd final length that explains the next failure. The [Python check](verify_boxes.py) forms the minima, verifies their certificates and in extended mode checks the winning lengths from literal expansion down to a dictionary of 16 more levels. The overlap through height 27 agrees with the earlier search using a finite-state driver.

The exact results rest on the enumerations, together with the stated proofs of coverage and the exclusion of larger lags. Checking just a printed word supplies an upper bound. For example, this command checks the attaining million-digit pair and prints the beginning of its second copy.

~~~sh
python3 -B million_pair.py --digits 400575962 64
~~~

For any of the known minima the [general reconstruction](spacing_example.py) uses just the eight integers of the selected row of its embedded table. They give the height, width, separation, driver length and four rectangle coordinates. Rebuild the guarded word, extract the driver with a final 2, extend it legally on the right, and integrate. The decoder tabulates the lengths and exits for at most 17 entering colors so that only the two copies and any requested slice need to be written at full size. Check them both against a fresh generation of the prefix. For example, a direct check of all 8,622,645 digits of each of the two copies uses this command.

~~~sh
python3 -B spacing_example.py 8622645 --digits 5808219287 48
~~~
