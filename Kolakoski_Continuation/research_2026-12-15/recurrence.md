# Exact recurrence lengths for words of up to 133 digits

18 December 2026 · Proposed computer-assisted proof for review

**Every interval of 1,104,098 consecutive digits in the classical Kolakoski word contains all 30,266 smooth words of length 133. Some interval of 1,104,097 digits misses one.** The same two statements hold for its tail starting with two twos. The upper bound holds in every smooth row.

Write \(K=122112122\ldots=1W\). A smooth row has only ones and twos, and this holds again at every level of taking run lengths. The finite smooth words are the factors of these rows. Equivalently one can test a finite word by removing exposed singleton runs at both ends at each differentiation. We use the [extension property and cut description](coverage.md). They let us work in bilateral rows even for an interval beginning at the first letter of \(K\).

For \(m\ge1\), let \(R(m)\) be the shortest length such that **every** interval of that length in **every** smooth row contains every smooth word of length \(m\), with the occurrence wholly inside the interval. Define \(R_K,R_W\) by requiring this only for intervals of \(K,W\), respectively. The [first appearance problem](appearance.md) tests just one interval at a given length. Here we vary the starting site too.

**Theorem.** For \(1\le m\le133\),
\[
             R_K(m)=R_W(m)=R(m)=g+m-1 ,
\]
where \(g\) is the entry for the range containing \(m\).

| Length \(m\) | Gap \(g\) | \(R\) at last length | Length \(m\) | Gap \(g\) | \(R\) at last length |
|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 39–40 | 97,887 | 97,926 |
| 2 | 9 | 10 | 41–50 | 97,896 | 97,945 |
| 3 | 10 | 12 | 51–56 | 103,756 | 103,811 |
| 4 | 40 | 43 | 57–58 | 105,500 | 105,557 |
| 5 | 41 | 45 | 59–61 | 278,749 | 278,809 |
| 6 | 43 | 48 | 62–63 | 290,141 | 290,203 |
| 7–10 | 180 | 189 | 64–66 | 345,422 | 345,487 |
| 11 | 1,241 | 1,251 | 67–88 | 345,472 | 345,559 |
| 12–13 | 1,247 | 1,259 | 89–97 | 970,734 | 970,830 |
| 14–16 | 1,255 | 1,270 | 98–99 | 1,060,123 | 1,060,221 |
| 17–25 | 6,573 | 6,597 | 100–103 | 1,060,186 | 1,060,288 |
| 26–28 | 24,707 | 24,734 | 104 | 1,103,938 | 1,104,041 |
| 29 | 27,005 | 27,033 | 105–133 | 1,103,966 | 1,104,098 |
| 30–38 | 27,013 | 27,050 |  |  |  |

For example \(R(25)=6\,597,\ R(38)=27\,050,\ R(58)=105\,557\) and \(R(88)=345\,559\). Each entry gives the smallest possible bound, including for the prescribed word alone. We have no proof of finiteness of all the subsequent values. See the [table of witnesses](data/recurrence.csv).

## 1. What to do when a key is absent

Let \(S(p)\) be the beginning of the run produced by site \(p\) in an integration. Put \(P(p)=S(p)-1,\ R_+(p)=S(p)+1\). Iteration always uses the map of the appropriate next level. Padding an interval \([a,b)\) gives \([P(a),R_+(b))\). This adds one letter at each end of the ordinary integration, including when the interval is empty. Write \(m_j\) for the shortest result of \(j\) paddings from the empty interval and \(M_j\) for the longest from a single letter.

Take a key \(t\) consisting of one digit and the next \(k-1\) colors at its ordinary run starts. It determines the whole padded singleton
\[
         B_t=[P^{k-1}(i), R_+^{k-1}(i+1))
\]
as a word, and the position of \(S^{k-1}(i)\) in that word. As in the [three-move proof](walk_padded.md), all occurrences of all words of length \(m\le m_{k-1}+1\) are covered by such blocks. Indeed consecutive blocks overlap by at least \(m_{k-1}\). Fix a word \(w\) of length \(m\), one key \(t\) and one offset \(s\) where \(B_t\) contains \(w\).

Set \(h=n+k-1\). At a cut \(p\) in the row \(h\) levels above the bottom, test the interval
\[
           I(p)=[P^n(p), R_+^n(p)).
\]
If it lacks \(t\), take the nearest two occurrences of \(t\) on the two sides of \(S^n(p)\), at sites \(i_-<S^n(p)<i_+\). We justify their existence in the finite searches below. Let \(G_t\) be the greatest distance
\[
                 S^{k-1}(i_+)-S^{k-1}(i_-)
\]
in all these missing cases, or zero if there are none. These distances also give the spacing of the two starts with the chosen offset \(s\), since the position of the ordinary mark in \(B_t\) is fixed.

**Placement bound.** This realization of \(w\) guarantees it in every interval of length
\[
                     \max(M_h-1,G_t+m-1).                         \tag{1}
\]
To prove this, given the left endpoint \(x\), take the unique \(p\) with \(P^h(p-1)<x\le P^h(p)\). We have
\[
                        R_+^h(p)-x\le M_h-1 .
\]
If \(I(p)\) contains \(t\), its entire \(B_t\) fits between \(x\) and \(R_+^h(p)\). If it misses, the copy at \(i_-\) ends no later than \(R_+^h(p)\). If the corresponding start of \(w\) is at least \(x\), this suffices. Otherwise that start is at most \(x-1\). The start from \(i_+\) is at least \(x\) and at most \(x-1+G_t\). This proves (1).

We minimize (1) over the keys realizing each word, then maximize over all the words. For a lower bound it suffices to find a single word whose occurrence starts have a large gap. When there is just one pair \((t,s)\) realizing the word, the covering argument shows that every occurrence arises from this pair. Thus consecutive occurrences of \(t\) at distance \(G_t\) give a block of \(G_t+m-2\) letters avoiding \(w\). It starts one site after the earlier start and ends one site before the last digit of the later copy. We also test this absence directly on the digits.

## 2. A finite calculation of the gaps

Here are the heights used in (1). The final column counts [representatives of missing pairs](data/key_omissions.csv.gz) of an input and a target. Each represents eight possibilities.

| \(k\) | Lengths tested | \(n\) | \(h\) | \(M_h-1\) | Representatives |
|---:|---:|---:|---:|---:|---:|
| 4 | 7–10 | 5 | 8 | 142 | 30 |
| 5 | 11–16 | 8 | 12 | 754 | 184 |
| 6 | 17–25 | 12 | 17 | 5,789 | 84 |
| 7 | 26–38 | 14 | 20 | 19,563 | 1,106 |
| 8 | 39–58 | 16 | 23 | 66,064 | 8,784 |
| 9 | 59–88 | 18 | 26 | 223,053 | 45,666 |
| 10 | 89–133 | 20 | 29 | 752,933 | 193,768 |

The first two cases use all the representatives with direct digit integrations. For the rest the [block traversal](walk_blocks.cpp) intersects sets of missing keys as in the [three-move calculation](walk_padded.md#3-eight-input-lists-at-once). It records each surviving pair at the specified step and continues through the first full success. The complete summaries agree with the [earlier traversal](data/walk_padded.csv). A representative has the last three input colors set to one. The eight transformations of those colors act on the final three colors of the target as well, and leave earlier colors alone. The action is valid even at \(k=4\), where precisely three colors remain after the last move.

The new traversal sorts the earlier bits in lexicographic order. On an input taller than the lookup table, it integrates the moving digit through the excess levels, then applies the resulting word to the suffix two letters at a time. In the backwards direction the digit being undone passed its copies in reverse order, using the color before the move. The tables compose the same single-letter permutations in that order. A bitmap with counts of earlier set bits locates nonempty masks until it becomes cheaper to keep their indices explicitly.

For every missing pair the [gap computation](key_gaps.cpp) places all possible smooth words of length 14 around the cut, with seven digits to either side. Their validity is checked by successive trimmed derivatives. The input fixes the full list of ordinary colors at the cut. It can be combined with each of these contexts since every smooth context extends and each integration orientation can be chosen freely.

In fact seven digits suffice on either side. In the first two integrations a padded singleton has maximum length eight. As in the placement argument, any seven digits therefore contain a padded expansion of an empty interval through two steps. Its further expansion through \(n\) steps contains every required key by the success at \(n+2\) or earlier. In our use of this observation, take an extension to two higher rows and apply the two integrations down to the seven-digit context. Alternatively the program verifies the two hits in every case, failing if either search reaches its full extent without a hit.

On the left integrate a suffix of the seven digits, with the ordinary cut at its right end. On the right use a prefix with the cut at its left end. The resulting intervals end at \(R_+^n(p)\) and begin at \(P^n(p)\), respectively. Extending either context outward cannot change any of the digits or colors already seen, so the first hit from the center settles that side. The calculation uses the entering colors at \(S^n(p)\) and advances them with each scanned digit, or undoes them scanning to the left. The ordinary length of each intervening digit after the final \(k-1\) integrations gives its contribution to the distance. All eight transformed lengths are computed separately, since equal hit offsets in the upper row need not mean equal distances below.

The [extrema by key](data/key_gaps.csv) store one maximizing context for every key missed somewhere. The seven-bit left and right words each use most significant digit first, encoding 1 as zero. The input and target use their earliest bit first at the least significant end. The two distances add to the reported gap. Searches with six letters on either side also completed with identical gaps at \(6\le k\le10\). At \(k=5\) some searches needed the seventh letter.

For \(m\le6\), a direct check scans the 512 padded singletons from eight integrations. These include every smooth word up to length 88 as a factor. For each target word the check takes the longest avoiding interval in each block, including both ends. All maxima plus one are at most 88, so this gives the exact universal answers.

## 3. Lower witnesses in the classical sequence

The [verifier](verify_recurrence.py) expands the contexts without using the digit permutation tables. For each range beginning at \(m\ge7\) it constructs the span from the first copy of the selected word through the end of the next copy. It checks the two offsets, tests the raw digits for any intervening occurrence, and computes the cut code of the span. A hash in the witness table covers the ASCII digits of that span without a newline. For the first six rows the hash covers just the avoiding interval.

The [appearance calculation](appearance.md#5-one-million-digits) already puts every smooth word of length up to 1,001,871 somewhere in \(W\). Four of the selected spans are longer. Here is how we check them without assuming recurrence.

* Take the trimmed derivatives of the span to its terminal digit. The resulting height, phase, terminal and left margin are in the witness table. In all four cases the height is 31.
* Reintegrate with just the compulsory flanks from the [cut lemma](coverage.md#1-a-code-that-decides-occurrence-away-from-the-ends). Each resulting shortest word has length at most 1,001,871. It has the same code and so occurs in \(W\).
* This occurrence gives a cut with the required phase and terminal. Comparing its first five colors with the first three cuts excludes driver sites 0, 1 and 2. There is therefore enough room on the left, and the full span occurs at this cut by the converse part of the lemma. The right side is infinite.

Thus the lower obstructions hold in \(W\), and hence in \(K=1W\). To use a gap \(g\) witnessed at \(m\) for any larger \(m'\), take a smooth right extension of the missing word to length \(m'\). The possible internal starts in the interval of length \(g+m'-2\) beginning one site after the first copy are exactly the same \(g-1\) excluded starts. Conversely a guarantee at the upper endpoint of a range implies the corresponding smaller ones by extending each desired word on the right. The [reproduction guide](REPRODUCE.md#exact-interval-thresholds) gives the full enumeration and the shorter checks using these endpoint comparisons.

The argument determines the worst interval length. It does not claim a sharp gap for every individual word or that every smooth row attains the worst case.
