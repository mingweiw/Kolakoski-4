# How close can two copies of the initial word be?

17 December 2026 · Proposed proof with finite certificates

Let \(W=221121\ldots\), \(K=1W\), and let \(U_n\) be the first \(n\) letters of \(W\). In a smooth row, two copies of \(U_n\) may occur far from the origin. Define \(G(n)\) to be the least positive distance between their starting sites in **any** smooth row. This differs from [the first positive return](prefix_repeats.md) of the prefix at zero in the specific classical word.

**Result.** The [distance table](data/spacing_bounds.csv) gives \(G(n)\) exactly for \(1\le n\le8\,622\,645\), with \(G(1)=1\) separately. For example,
\[
 \begin{aligned}
 G(n)&=21\,797\,637 &&(149\,531\le n\le224\,305),\\
 G(n)&=94\,756\,897 &&(224\,306\le n\le336\,449),\\
 G(1\,000\,000)&=400\,575\,962 .
 \end{aligned}
\]
The [rectangle search](spacing_rectangles.md) gives the larger entries after height 27. The same exact minima through length 66,430 are achieved somewhere in \(W\) and \(K\). Section 4 explains why the height-31 coverage calculation suffices through length 19,673. The [search for first occurrences](spacing_positions.md) locates the pairs, including the next three heights.

| Height \(h\) | Lengths \(n\) | Minimum driver gap | \(G(n)\) |
|---:|---:|---:|---:|
| 1 | 2–3 | 2 | 3 |
| 2 | 4–6 | 4 | 9 |
| 3 | 7–10 | 6 | 18 |
| 4 | 11–17 | 6 | 27 |
| 5 | 18–27 | 10 | 81 |
| 6 | 28–42 | 10 | 123 |
| 7 | 43–64 | 24 | 400 |
| 8 | 65–98 | 24 | 599 |
| 9 | 99–149 | 30 | 1,148 |
| 10 | 150–225 | 30 | 1,721 |
| 11 | 226–339 | 40 | 3,514 |
| 12 | 340–510 | 40 | 5,269 |
| 13 | 511–767 | 72 | 13,914 |
| 14 | 768–1,152 | 72 | 20,872 |
| 15 | 1,153–1,727 | 72 | 31,302 |
| 16 | 1,728–2,589 | 72 | 46,956 |
| 17 | 2,590–3,884 | 72 | 70,420 |
| 18 | 3,885–5,825 | 72 | 105,639 |
| 19 | 5,826–8,741 | 170 | 377,621 |
| 20 | 8,742–13,115 | 294 | 974,406 |
| 21 | 13,116–19,673 | 294 | 1,461,492 |
| 22 | 19,674–29,513 | 294 | 2,192,186 |
| 23 | 29,514–44,279 | 294 | 3,288,305 |
| 24 | 44,280–66,430 | 384 | 6,458,550 |
| 25 | 66,431–99,666 | 384 | 9,687,986 |
| 26 | 99,667–149,530 | 384 | 14,531,922 |
| 27 | 149,531–224,305 | 384 | 21,797,637 |

## 1. An exact reduction to a fixed phase

Use \(S(n)=\sum_{i<n}W_i\), and the thresholds \(b_0=1,\ b_{h+1}=S(b_h-1)+2\). Write \(I\) for integration in alternating run colors starting with 2. For a nonempty finite word \(v\) put \(l_i(v)=|I^i(v)|\). If \(b_h\le n<b_{h+1}\) then
\[
 \boxed{G(n)=\min_v l_h(v),\qquad
       v_0=2,\quad v2\text{ smooth},\quad
       l_0(v),\ldots,l_{h-1}(v)\text{ even}.}                      \tag{1}
\]
Here \(v2\) is concatenation. In particular every possible driver gap \(|v|\) for \(h\ge1\) is even. The minimum over \(|v|\) and the minimum over \(l_h(v)\) are two separate optimizations. In the table a single minimizing word attains both in each row.

In any bilateral smooth word each 22 begins a full run of twos. To match \(U_{b_{h+1}}\) it is necessary and sufficient to be at such a start and have the next \(b_h\) run lengths match \(U_{b_h}\). One can read off the first \(b_h-1\) lengths, then two sites decide the final run length. Conversely a match of \(b_h\) run lengths forces at least \(S(b_h)+1\) matching letters. More generally \(c\) matching run lengths force \(S(c)+1\) matching letters. Induction therefore upgrades each match of \(b_h\) letters to \(b_{h+1}-1\) letters, and identifies all possible starts with a seed 2 and \(h\) successive entering colors 2.

For two starts, project through the \(h\) rows and take the word from the first upper position up to but excluding the second. This gives \(v\). The distance at the next row is its digit sum. The color at the second image is the same exactly when the current distance is even. Iteration proves necessity in (1). Conversely extend the smooth word \(v2\) to a bilateral smooth row, and integrate it \(h\) times with color 2 at the first position each time. All joins at the other position have the required color by the evenness tests. The two copies occur at distance \(l_h(v)\). This also proves sufficiency for any finite smooth word containing such a pair by the extension property.

## 2. Searching all driver gaps

For each even lag \(d\), the [phase search](initial_spacing.cpp) extends every smooth word starting with 2 through length \(d+1\). While extending a prefix it keeps all its trimmed run derivatives. An added digit can complete a double or turn a trailing singleton into an internal run. Either operation adds one digit to the next derivative. Any triple rejects the extension. The initial singleton of a row stays trimmed on a change of digit. Thus exactly the smooth prefixes survive.

At each cut keep the first 17 entering colors after advancing from the all-2 list at zero. The first mismatch is the index of the first odd length. Only if all 17 match and a following 2 is legal does the program need to repeat transport at greater depth. The [ledger](data/initial_spacing.csv) gives the numbers of starting and ending candidates, the number passing 17 tests, the maximum number \(h\) of consecutive successful tests, and the number of maximizers. The recorded driver omits the final 2. For the ordered ties the checksum starts at zero, multiplies by \(1\,000\,000\,007\) and adds the binary value of the final at most 24 digits minus one per digit, modulo \(2^{64}\). No comparison uses this checksum.

Through lag 2,048 there are 3,267,315,986 eligible words. Of these 49,668 pass 17 tests. In the range through 1,024 only lags 384 and 756 reach 27, each with one word. The first driver reaching 28 has length 1,110. Up to lag 2,048 just one word reaches 32 and none reaches 33. A second enumeration, the [rectangle search](spacing_rectangles.md), reaches lag 4,096. The first word reaching 33 has lag 2,342 and the first reaching 36 has lag 2,658. None reaches 37. Thus in any marked smooth hierarchy **two seed-2 keys with 37 or more entering colors all equal to 2 have distance at least 4,098 in their row**. This implies the following bound for a stationary law \(\pi\) of keys and for arbitrary intervals of \(m\) consecutive positions,
\[
          \pi[2^{38}]\le 1/4098,\qquad
          \#\text{ such positions}\le\lceil m/4098\rceil .
\]
Here the exponent in the cylinder means repetition. If the [initial-key return criterion](key_initial.md) holds, the density \(1/\beta_0\) of the exact key satisfies this bound too. The finite calculation does not show that the density vanishes.

## 3. Converting exclusion to physical distance

The [physical search](spacing_distance.cpp) uses a separate finite-state driver and scores the distances \(l_h(v)\) themselves for all permitted lags through 512. The first 13 triple tests suffice through word length 513. Indeed a word of height 14 has length at least \(678+2=680\) by the [minimum-height calculation](circular.md). Equivalently for an accepted prefix a remaining derivative of length at least two after 13 steps would require at least this length by the same inverse argument, even if later derivatives had not yet been tested. A run of length at least three in that remaining derivative would violate this length bound as well. Runs, minimum distances and ties are in the [second table](data/spacing_distance.csv).

For the untested lags start with a lower bound \(D\) for the lag and let \(x_0=D\). Every word here starts in 2 and has no triple, so it contains at least \(\lceil |w|/3\rceil\) twos. This follows by using the initial 2 and then disjoint triples. In addition, use each available estimate \(Q|\Delta|\le |w|+C\). After \(j\) integrations the entire word is a string of complete tiles of any height \(k\le j\). Hence
\[
       x_{j+1}=\max\left\{\lceil4x_j/3\rceil,
        \ \max_{k}\left\lceil\frac{(3Q_k-1)x_j-C_{k,j}}{2Q_k}\right\rceil\right\}
           \quad\Longrightarrow\quad l_j(v)\ge x_j .              \tag{2}
\]
Every term is increasing in \(x_j\). The [input intervals](smooth_bound.md) and [fixed charges](fixed_cost.md) give the following constants.

| \(k\) | \(Q_k\) | \(C_{k,j}\) for \(j<k\) | \(C_{k,j}\) for \(j\ge k\) |
|---:|---:|---:|---:|
| 12 | 240 | 23,971 | 4,291 |
| 28 | 8,192 | 25,151,710 | 10,356,958 |
| 35 | 28,000 | 5,338,214,283 | 4,601,590,283 |

For each \(h\le27\), start (2) at the least possible lag greater than 512 according to the first ledger, or at the next even lag after its cutoff if no such lag occurs. The resulting \(x_h\) is strictly greater than the observed minimum in every row. For example at height 27 the next lag is 756 and \(x_{27}=36\,299\,627\). This proves global minimality. For higher \(h\) use (2) from the least possible lag overall. At \(h=28\) the [rectangle extension](spacing_rectangles.md) checks all lags through 4,096. For the remaining lags \(D=4098\) alone gives \(333\,172\,877\). The procedure applies at every larger height too.

## 4. When the same gap occurs in the classical word

Take a minimizing driver \(v\) and the longest prefix at this height. The span from the first copy to the end of the second is the smooth word
\[
                 I^h(v)\,U_{b_{h+1}-1}.
\]
Its trimmed derivative is \(I^{h-1}(v)\,U_{b_h-1}\). Indeed the first run is double, all joins are full and \(U_{b_{h+1}-1}\) is the expansion of \(U_{b_h-1}\) followed by just one more site, which is trimmed. After \(h\) derivatives the span is \(v2\). Thus its height is exactly \(h+H(v2)\). For the displayed minimizing drivers up to \(h=21\), this is at most 31. The [coverage by height](height_coverage.md) therefore supplies a copy in the classical word. Shorten both copies at their right ends to get all intermediate lengths. The bound on the height of the entire span is needed. Height 21 by itself describes just the repeated word.

## 5. Cross-checks

The [phase verifier](verify_spacing.py) recomputes the number of candidate words by second differences of the full complexity, and also by the older unrestricted return enumeration through lag 1,024. It reads the displayed drivers **backward**, beginning with colors all 1, to check the first failed parity using reversal. A separate full enumeration from a [canonical circle](circular.md) through lag 86 agrees on all fields, using 31,293 literal expansions. The [distance verifier](verify_distance.py) checks the tails by integer arithmetic, tests the displayed minimizing drivers by literal expansion in extended mode and repeats the minima through height 18 on the independent circle. Two finite-state driver depths and different decoder tables give identical outputs on the distance search. See the [commands](REPRODUCE.md#spacing-in-the-smooth-language).
