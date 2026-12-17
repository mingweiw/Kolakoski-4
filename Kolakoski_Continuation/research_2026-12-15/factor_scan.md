# Which words have the largest normalized errors?

17 December 2026 · Exact finite calculation

We take **every length of ordinary smooth word** and every prefix of the two rows \(W=221121\ldots,\ K=1W\). We count starts in \([0,n)\), allowing a word to end after the cutoff. On any one word \(v\) of canonical probability \(p=1/d\), let \(C\) be its count and \(L\) the number of its even starts minus the number of odd starts. Consider the three [normalized scores](word_parity.md)
\[
       \frac{|L|}{\sqrt{1+np}},\qquad
       \frac{C-np}{\sqrt{1+np}},\qquad
       \frac{np-C}{\sqrt{1+np}} .
\]
They measure parity bias, excess and deficit. We use the canonical law as a reference without assuming that its predictions are limiting frequencies.

## Two records joined by one run expansion

For \(W\), take every cutoff \(1\le n\le 2^{34}=17,179,869,184\) and all word lengths. Here are the maxima, rounded to six places. As usual, 0 is even.

| Score | Maximum | Prefix \(n\) | Word length | \(d\) | \(C\) | \(L\) |
|---|---:|---:|---:|---:|---:|---:|
| Parity | 6.322841 | 4,535,907,956 | 9,149 | 1,162,261,467 | 14 | −14 |
| Excess | 7.013429 | 6,803,861,006 | 13,725 | 3,486,784,401 | 14 | −2 |
| Deficit | 5.272788 | 389,417,808 | 313 | 177,147 | 1,951 | −17 |

The first two records come from the **same fourteen occurrences** at consecutive heights. Put \(v=W[62045249:62054398]\). Each of its first fourteen starts \(p\) is odd. Form \(z\) by reading \(v\) as run lengths, starting with ones, and appending a 2 on each side. The runs starting at \(S(p)\) have exactly these lengths and colors. Thus \(z\) starts at \(q=S(p)-1\). Conversely, in any occurrence of \(z\) the first two letters locate the beginning of a run, and the last two locate the end of the final complete run. The run colors require an odd \(p\). This gives precisely the first fourteen starts of \(z\), from 93,067,620 through 6,803,861,005. Their canonical expected count through this last start is only \(6,803,861,006/3^{20}\), about 1.9513.

This is also visible in the codes below. The parity witness has seed 0, height 19, code 117165, shift 0. The excess witness adds \(2^{19}\) to the code and uses height 20. For the deficit witness use seed 0, height 11, code 1808, shift 11. The first start is 24,971. All three \(K\) maxima through \(2^{34}\) again use these same words with \(n\) increased by one and \(L\) reversed.

For this search the physical traversal reached \(H=37\), with 5,240 visits and 5,240 different codes there. A second scan by increasing root index agreed byte for byte on all 210 rows. The first 162 entries of the [210-row table](data/factor_scores.csv) agree exactly with the earlier calculation, described next. Replaying the 94 distinct records against the literal digits through site 6,803,874,730 verifies their scores. A separate check using the ordinary prefix index verifies all fourteen sum identities and the strings at all listed starts, or at the two extreme starts when the list is suppressed. None of these maxima alone justifies a growth law.

## The first 67,108,864 starts

For \(W\), taking the supremum through \(X=2^{26}\) gives the following maxima, rounded here. The parameters in the table determine their exact values. The length refers to a maximizing word. There can be others with the same counts.

| Score | Maximum | Prefix \(n\) | Word length | \(d\) | \(C\) | \(L\) |
|---|---:|---:|---:|---:|---:|---:|
| Parity | 5.268775 | 3,569,999 | 661 | 1,062,882 | 11 | 11 |
| Excess | 5.979754 | 58,201,041 | 1,505 | 9,565,938 | 22 | −2 |
| Deficit | 4.146811 | 57,353,998 | 131 | 19,683 | 2,690 | 4 |

For \(K\) at the same bound, in each row of this table add one to the cutoff and reverse the sign of \(L\), retaining \(d,C\) and the word. The scores change slightly. This rule for the maxima need not hold in general. At \(X=8\) the maximizing parity bias in \(W\) is attained by 221 with two even starts through \(n=7\), while in \(K\) the word 12 has three even starts through \(n=7\).

The 661-letter witness is \(W[17982:18643]\). Its first eleven starts are
\[
 \begin{gathered}
  17982,\ 51292,\ 503080,\ 1212368,\ 1334438,\ 1527218,\\
  1604004,\ 1693516,\ 2154488,\ 3335630,\ 3569998 .
 \end{gathered}
\]
They are all even. Its next start, \(5381219\), is odd. The trimmed derivative lengths are
\(661,438,292,193,128,84,54,35,22,14,8,4,1\), giving \(d=2\cdot3^{12}\).
The 1,505-letter witness starts at 574971. It occurs 22 times where \(np\) is about 6.084. The 131-letter witness first starts at 22436 and has about 224 fewer occurrences than the reference value. These finite maxima do not establish a rate of growth.

## How the search covers all lengths

The [table of maxima](data/factor_scores.csv) gives \(X=2^k\) and retains one extremizer through each \(X\). Use the [completion argument](completion.md) to reduce the parity and excess searches to bispecial words and right-special prefixes. Use the [minimum-count rule](class_counts.md) for deficit. The latter includes words absent from the row. For a fixed count between two starts the signed numerator is constant and the centered excess decreases after normalization. Thus check parity and excess just after a start, and deficit just before a start or at a requested cutoff.

For seed 0 begin with the empty word. For 1 and 2 begin with that digit. Read the low \(h\) bits of the code, least significant first. Bit \(b\) denotes padding digit \(1+b\). Integrate starting in \(2-b\) and add a digit of the adjacent run on each side. After all \(h\) steps discard the indicated shift on the left. For seed 3 use the right-special prefix \(A_h\) in \(W\) or \(1A_h\) in \(K\), as in the minimum-count rule. The value field is \(L\) for parity and \(C\) otherwise. We compare the squares \(L^2 d/(d+n)\) and \((Cd-n)^2/(d(d+n))\) by integer operations. A row with \(n=0\) represents the baseline one. This is a supremum for parity and excess at small cutoffs, approached by arbitrarily long prefixes with \(n=1\). For deficit we report the larger of one and its supremum.

The [scanner](factor_scores.cpp) has two traversals.

* In increasing physical order, generate the set \(E\) of sites that end a run, using a bit vector. A start \(j\) lies in the image of \(G(i)=S(i)-1\) precisely when it is in \(E\). Its parent is then the number of set bits through that position. Repeating recovers all labels and both possible seeds at each height. An ordinary run start \(j>0\) uses the set bit at \(j-1\), with the additional even-index test for \(A_h\).
* In increasing root order, generate the digits themselves in a bit vector. Iterate \(G\) by prefix counts of twos, recording the successive parities. Separately use \(S\) with even inputs for \(A_h\). Every individual word receives its starts in increasing order in both traversals.

At the stopping height \(H\) the program requires every visited code, even with the seed forgotten, to be distinct. It also checks that the only start of \(A_H\) is zero. A repeat at a greater height would already have given a repeat for the first \(H\) bits at a smaller or equal physical site. The only exceptional bispecial prefixes in \(K\) have height at most one. Hence higher levels have at most one start and cannot improve parity or excess. For deficit the search always includes all levels with \(d<X\). When \(d\ge X\), even zero occurrences give normalized deficit less than one.

For the initial run use \(H=28\). The forward and backward traversals gave identical files for all 162 rows. The [raw replay](factor_replay.cpp) independently builds the literal witness words and searches all of them together in the digits, using a trie with failure links. The [replayed positions](data/factor_starts.csv) give first and last starts, sum of starts modulo \(2^{64}\), signed count and unsigned count. Up to 32 occurrences the list is also included. The 72 distinct records passed this replay. The [Python checker](verify_factors.py) uses literal enumeration through \(2^{12}\) in extended mode. It extends both possible letters at every step, rejects triples in any derivative and stops a branch only when it has at most one occurrence and \(d\ge X\). This gives 420,189 word tests across the two rows and the small powers of two, including the checks of the first maximizing lengths of the prefix.

## Two optional speedups

Both switches leave the default calculation unchanged. For a compact rank table, store a 64-bit count every 65,536 sites and the difference at each 64-site boundary in 16 bits. The difference is at most 65,472.

The second switch skips some score comparisons, while still accumulating every count and last position. It uses the following sufficient test. Consider a hit at zero-based site \(j>2^{20}\) in \(W\), with height \(h\le16\), count \(g\) through that hit and signed sum \(s\). Let \(y\) be the largest power of two at most \(j\). Require
\[
 \begin{split}
   (|s|+1)^2d &\le 9(d+y),\\
   (|gd-j|+d+2^h+1)^2 &\le 9d(d+y).
 \end{split}
\]
Also require either \(d>2^{20}\) or the preceding hit plus one to exceed \(2^{20}\). A missing preceding hit is counted as zero in this test. Thus the gap before this hit cannot require testing any earlier cutoff.

For parity and excess, \(n\ge j\), the absolute signed count is at most \(|s|+1\) and a positive excess numerator is at most \(|gd-j|+d\), including the possible extra start in \(K\). For deficit, the previous count is at least \(g-1\). The upper end of the gap meets \(n\le j+2^h\), since the shift is bounded by the expansion of a singleton minus one, and \(K\) adds at most one. The positive part of the normalized deficit increases with \(n\) at fixed count. Bound it at \(j+2^h\), even for a cutoff earlier than \(j\). This explains both inequalities. Every score thus skipped is at most three.

Before writing any output the scanner checks that each of the six maxima already exceeds three through \(2^{20}\) when going beyond that cutoff. Nothing through this cutoff is filtered. Checking the inequalities takes two interval tests using precomputed integer square roots. For these tests \(gd\le2^{36}\cdot2\cdot3^{16}<2^{63}\). The interval widths fit in 64 bits and unsigned subtraction tests both ends. The final open gaps and the special prefixes are tested as before. Both traversals with both switches agreed with the original search at cutoffs \(2^k\) for \(k=18,20,21,22,26\), including all smaller rows in each output.
