# Counting all adjacent changes without listing all words

17 December 2026 · Finite calculations and proposed proof of the algorithm

At length 100,000 the probability of unequal neighbors in a uniformly chosen smooth word, using a uniform linear pair, is
\[
     \frac{114242898860353448}{99999\cdot1713660526850}
        =\frac23+3.6048173\ldots\cdot10^{-8}.
\]
The [table](data/bulk_changes.csv) gives exact integers for 411 lengths, including every length through 300. Use \(D(n)=3A(n)-2(n-1)P(n)\) as in the [individual bound](bulk_pointwise.md). The probability excess over two thirds is \(D(n)/(3(n-1)P(n))\).

| Length \(n\) | Words \(P(n)\) | Changes \(A(n)\) | Residual \(D(n)\) |
|---:|---:|---:|---:|
| 32 | 782 | 16,152 | −28 |
| 48 | 2,154 | 67,520 | 84 |
| 100 | 13,810 | 911,548 | 264 |
| 1,000 | 6,867,214 | 4,573,591,528 | 81,012 |
| 10,000 | 3,515,336,926 | 23,433,250,238,492 | 42,869,328 |
| 100,000 | 1,713,660,526,850 | 114,242,898,860,353,448 | 18,532,114,044 |

The only negative values among the rows are at \(2,5,14,20,23,29,32\). The data concern finite smooth words, with one vote per word. They do not establish convergence of the change probability.

## 1. An interval of suffix lengths

The formula (2) in the [proof](bulk_pointwise.md) reduces the calculation to two sums over nonempty right-special and strong words. The last four columns of the file are
\[
 \sum_{\mathcal R}(n-2-S(v))_+,\qquad
 \sum_{\mathcal B}(1+|b|)(n-3-S(b))_+
\]
and the respective numbers of strictly positive terms. The unweighted sum on strong words used in \(P(n)\) is calculated at the same time.

Fix a pair \(12\) or \(21\) and a list of \(h\) entering colors. Integrate the pair \(h\) times, always padding each end by the opposite digit from the adjacent run. Denote the resulting strong word by \(F\). At each step use the entering color at the first run of the full word. In parallel keep a prefix \(U\), initially the entire pair. For this prefix first integrate in the same phase as the corresponding part of the full word, then prepend the new left pad and delete the last digit of the integrated prefix. This operation on \(U\) is the [shifted tile rule](bulk_windows.md). More explicitly, with entering color \(c\), a digit 1 emits \(3-c\), a digit 2 emits \(3-c,c\), then the color flips.

**Lemma.** As the pair and list vary at a fixed \(h\), the suffixes
\[
                      F[j:]\qquad (0\le j<|U|)
\]
give exactly once all right-special descendants obtained by \(h\) integrations from any of \(1,2,12,21\). The remainder \(A=F[|U|:]\) is the padded descendant of the empty word after \(h\) steps, with each such descendant attained twice.

At \(h=0\) the four suffixes are the four seeds. A right-special word must end with a singleton, and its derivative is right special unless empty. For each nonempty parent it has two choices of run color, a compulsory right pad and either one or two choices at the left. For a suffix beginning at position \(j\) the possible new positions start at the digit sum of \(F[:j]\) in the padded image and occupy the next \(F_j\) indices. They are consecutive without overlaps. The two choices of full phase give both entering colors there. The last possible start plus one is exactly the new size of \(U\). The same rule at the boundary of \(A\) keeps both pads of its own image. At the first step with empty input these are the last two opposite digits, giving either initial pair as the full phase varies. At later steps the phase on this subword differs from the full one by a known flip. This proves the assertion inductively. The number of integrations and seed are recovered by taking derivatives to the last nonempty word, so different levels have no duplication.

## 2. Counting positions within a tile

For a shifted tile \(V\), record its size \(l\), sum \(s\), sum of prefix sums
\[
                 M(V)=\sum_{j=0}^{l-1} S(V[:j]),
\]
and the exit phases. For consecutive tiles \(V,W\), the new mass is \(M(V)+M(W)+S(V)|W|\). At each padded stage there are two final digits beyond the shifted image, the last run color followed by its opposite. A separate table integrates these tails with all future additions. This recovers \(|F|\) and \(S(F)\).

Set \(z=n-2-S(F)\). For an entire first tile \(V\) of \(U\), the sum needed is
\(\sum_{j<l}(z+S(V[:j]))_+\).
It equals \(lz+M(V)\) if \(z>0\), and is zero if \(z+s\le1\). Otherwise split into subtiles, incrementing \(z\) by the sums of the pieces already passed. At any depth at most one piece straddles the threshold. This gives both the answer and the number of positive terms.

The [program](bulk_counts.cpp) tabulates these quantities through a chosen depth, and integrates the short upper part literally. It processes groups of entering phases for the lower part together. In the last phase, exchanging digits leaves the size fixed, replaces \(s\) by \(3l-s\) and \(M\) by \(3l(l-1)/2-M\). This handles the two orientations together. An optional second implementation, selected by `--raw`, keeps all four original seeds separate and computes the missing table entries recursively.

A fully included level needs only the first two moments of \(|F|\) and \(|A|\). Indeed every length \(|A|+1,\ldots,|F|\) occurs once per group, and digit exchange makes the average sum at each length \(m\) exactly \(3m/2\). These moments come from the [padded histograms](data/strong_levels.csv). To exclude a whole level, bound the sum at length \(m\) from below by
\[
 L(m)=\max\left(\left\lfloor4m/3\right\rfloor,
       \left\lceil(719m-23971)/480\right\rceil,
       \left\lceil(24575m-25151710)/16384\right\rceil\right).
\]
The first bound follows by grouping triples. The others use the [smooth interval bounds](smooth_bound.md). Complementation gives the upper bound \(3m-L(m)\). At \(h=30\) the shortest possible \(A\) has length 667,952. Since \(L(667953)+2>10^6\), all later levels are also excluded for the program's input range.

## 3. Reproduction

Use Bash and GCC with assertions enabled, in this directory. The table at depth 21 takes about 235 MB of working memory. Exact final sums use signed 128-bit integers.

```sh
g++ -std=c++17 -O3 -UNDEBUG bulk_counts.cpp -o bulk
./bulk 21 $(seq 1 300) $(seq 310 10 1000) $(seq 1100 100 3000) \
  $(seq 3500 500 10000) 15000 20000 30000 40000 50000 75000 100000 \
  < data/strong_levels.csv > counts.csv
cmp counts.csv data/bulk_changes.csv
python3 -B verify_bulk.py --table counts.csv --extended
```

The [checker](verify_bulk.py) enumerates the language and its extensions directly through length 48, compares right-special suffixes to the four-seed construction through eight integrations, and checks the individual identity and signs against the histogram of strong lengths in every row. Independent table depths 4, 9 and 15 agreed on lengths 1 to 250, 400, 500, 700 and 1,000. Depths 12, 17 and 20 and separate-seed recursion at depth 16 also agreed on a second set through 15,000. Separate-seed recursion at depth 20 independently reproduced all eight columns for the 411 tabulated lengths through 100,000.
