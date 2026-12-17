# First complete prefixes when every digit carries an address

17 December 2026 · Proposed proof with finite computation

At a site of a smooth hierarchy let \(z_h\) be the digit and the first \(h\) trits. It specifies the seed, entering colors and offset in the enclosing \(h\)-tile. Read these addresses at **every** site of a window of \(n\) digits. Call the result a marked word. Over the full smooth language, when have all such words appeared in the classical sequence?

Write \(F_h(n)\) for the latest of their first starting positions in \(W=221121\ldots\), indexed from zero. Thus \(F_h(n)+n\) digits are required, with the actual hierarchy used at the edges. The unmarked quantity \(F_0\) is given by the [ordinary first-arrival table](appearance.md).

**Result.** For the eleven natural window sizes \(n=D_h=2\cdot3^h\) here are the exact first complete prefix lengths in \(K=1W\). In each row \(W\) requires one fewer digit. The final column gives the increase over the unmarked answer in \(W\).

| \(h\) | \(n\) | First complete prefix of \(K\) | \(F_h(n)-F_0(n)\) |
|---:|---:|---:|---:|
| 1 | 6 | 156 | 131 |
| 2 | 18 | 1,434 | 744 |
| 3 | 54 | 45,017 | 14,640 |
| 4 | 162 | 967,204 | 7 |
| 5 | 486 | 26,190,586 | 2,955,968 |
| 6 | 1,458 | 319,465,520 | 25 |
| 7 | 4,374 | 9,399,612,477 | 31 |
| 8 | 13,122 | 282,156,056,212 | 2,429,953,125 |
| 9 | 39,366 | 6,648,202,802,882 | 94 |
| 10 | 118,098 | 88,240,223,661,967 | 107 |
| 11 | 354,294 | 3,013,927,390,737,719 | 147 |

The [integer table](data/marked_first.csv) also treats \(n=10^6\) at every depth from one to fourteen. In that experiment the same final height-31 cut sets every record. At depth 14 the first complete prefix of \(K\) has length **31,518,785,096,253,790**, an increase of 733 over the ordinary answer.

All these address patterns genuinely occur. In particular the extrema in the [smooth window calculation](circle_census.md) apply sharply to the classical words. A first complete prefix for the patterns need not be the first one attaining both extrema. We do not infer occurrence at unbounded heights.

## 1. The shortest marked word for a given cut

Assume \(n>2^h\) as in the table. List the letters of the driver at height \(h\) whose tiles touch a window. This driver word \(v\) has at least two letters. The marked word specifies the entire list, including both end letters and the entering phase at the first tile. Indeed every offset and tile type is visible, so moving across a tile boundary is detectable even when types repeat. Conversely, these data and the offsets of the endpoints recover all the marks.

Take the [cut code](coverage.md#1-a-code-that-decides-occurrence-away-from-the-ends) of \(v\), then append the \(h\) entering colors at the successive images of that cut. They are determined by the starting phase and the driver segment preceding the cut. This gives a combined code \((H,\phi,s)\), where \(H=h+H(v)\), and \(s\) is 0 for the empty terminal or 1 or 2 for a singleton. In a common smooth context at this cut, the possible driver words form nested intervals with independent extension at either end. They include the shortest one \(v_0\) using only compulsory guards. Every other one contains it with the same reference cut. For a fixed reference phase the colors throughout the interval are determined by alternating the run colors, also when moving to the left.

Integrate \(v_0\) literally through the remaining \(h\) steps. Keep just the **last site of its first tile** and the **first site of its last tile**, together with everything between. This gives the shortest marked word for the combined code, with the latest possible start. Indeed taking a longer driver or retaining more sites of either end tile can only enlarge this interval. Every such choice is realized at any compatible cut with three driver digits available at each end of the terminal, by the margin argument of the cut lemma.

In detail let \(T\) be the length of the whole literal image, \(A,B\) the lengths of the first and last tiles, \(g_*\) the distance from its start to the reference cut in this row. At reference position \(z\) the shortest marked word has length and start
\[
                      r=T-A-B+2,\qquad x=z-g_*+A-1.                \tag{1}
\]
Its first occurrence sets a lower bound at every longer length, by extending it on the right in the actual word. Any other marked word in this code has an occurrence starting no later than \(x\) if the reference cut is interior. Its first occurrence might of course be earlier.

## 2. A bound using only a small collar

Compare (1) with the shortest **ordinary** word of the combined code, of length \(m\) starting at \(z-g\). This is obtained by integrating the same \(v_0\) with compulsory guards in the last \(h\) stages. For some \(L,R\ge0\),
\[
                 r=m-L-R,\qquad x=z-g+L .
\]
Both trims are bounded by a number \(c_h\) independent of \(H\).

For the left trim, suppose the two current starts are \(u\le v\), ordinary and marked. They coincide before the last \(h\) steps. At the next step the ordinary start becomes \(S(u+1)-2\), since a guard is compulsory exactly at a 1. The marked start becomes \(S(v+1)-1\), the **last** child of the previous starting site. Here \(S\) denotes the cut map for the current row. The word from \(u+1\) up to and excluding \(v+1\) therefore undergoes literal integration with one preceding guard. Its new length is the new difference of starts. Starting empty, take the maximum possible length after \(h\) steps of this one-sided rule. This gives \(c_h\). Reversal bounds the right trim. The [verifier](verify_marked_first.py) finds
\[
 (c_1,\ldots,c_{14})=(1,3,6,10,17,27,42,64,98,149,225,341,514,773).
\]
The argument uses any sequence of colors in the maximum. It does not need every maximizing path to be compatible with the record.

## 3. Excluding all untested codes

Projection onto digits gives \(F_h(n)\ge F_0(n)\). Every possible winner has
\[
               m\le n+2c_h,\qquad z-g+c_h\ge F_0(n),              \tag{2}
\]
where \(z=S^H(p)\) for the first compatible \(p\ge3\). The right side of the window has no endpoint restriction in the infinite word. By the [ordinary height bound](appearance.md#2-omitting-most-of-the-codes-before-searching), the first test also gives a finite upper height. It is 29 in the \(h=11\) row and 31 in every million-site row.

For \(H\le12\) check every code. For each larger \(H\) the [earlier cut search](data/appearance_summary.csv) kept all omitted interior codes at \(D_{H+2}\), as well as every code with \(m\) below the first missing length \(m_{H+2}\). In each row of the present calculation one of the following holds at every such \(H\) under consideration.

* \(n+2c_h<m_{H+2}\), so (2) requires a retained code.
* \(F_0(n)>D_{H+2}\). Every discarded code has an interior cut at this prefix with the three margins. Thus all its driver intervals with their full literal images are available there, and it cannot win.

The existing [first hits](data/first_hits.csv.gz) suffice for (2). For an empty terminal use the earlier hit of the two seeds. At the largest natural window size only one code survives. The search expands the remaining few shortest driver words explicitly, tests \(r\le n\) and takes the largest \(x\) in (1). For every winning code the compatible cut at \(p\ge3\) is the **first** compatible cut, since none at \(0,1,2\) qualifies. The upper bound is therefore attained. When \(n>r\), take the actual continuation of this minimal pattern at its first start. Its first start cannot change.

The address sequence of \(K\) has one extra initial singleton at every height, followed by the address sequence of \(W\). None of the minimal record words even has the raw digits of the corresponding prefix of \(K\). Thus no new occurrence at zero can change the winning first start, which proves the one-site shift.

## 4. Checks

The [calculation](verify_marked_first.py) enumerates the collars and reuses the first-arrival searches. It checks that all heights and both pruning conditions are covered. With the extended option it generates the trits directly and scans all windows up to the answer through \(h=4\), storing the strings themselves. With the [query program](word_index.md) it also checks the terminal cuts, entering colors and digits of the minimal record patterns. Exhaustiveness for larger sizes depends on the two searches documented in the ordinary first-arrival proof.
