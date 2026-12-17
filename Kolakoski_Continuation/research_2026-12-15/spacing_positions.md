# First occurrences of closest pairs in the classical sequence

17 December 2026 · Finite computation and proof of the reduction

Let \(U_n\) denote the length-\(n\) prefix of \(W=221121\ldots\), and let \(K=1W\). We ask when the [smallest possible distance](initial_spacing.md) \(G(n)\) between two starts of \(U_n\) in **any** smooth row actually occurs in \(W\).

**For every \(n\) from 1 to 66,430 the minimum occurs in both \(W\) and \(K\).** The [positions table](data/span_first.csv) gives the first pair at this distance for every \(n\ge2\) in this range. Positions below are numbered from zero in \(W\). Add one for both starts in \(K\). For \(n=1\) the first pair in \(W\) is at 0 and 1.

| \(n\) | Minimum distance | First start | Second start |
|---:|---:|---:|---:|
| 5,826–8,741 | 377,621 | 54,130,941,720,635 | 54,130,942,098,256 |
| 8,742–13,115 | 974,406 | 550,926,804,356,823 | 550,926,805,331,229 |
| 13,116–19,673 | 1,461,492 | 2,192,601,649,180,657 | 2,192,601,650,642,149 |
| 19,674–29,513 | 2,192,186 | 8,112,176,647,452,031 | 8,112,176,649,644,217 |
| 29,514–44,279 | 3,288,305 | 47,514,301,592,537,277 | 47,514,301,595,825,582 |
| 44,280–66,430 | 6,458,550 | 58,482,253,374,161,489 | 58,482,253,380,620,039 |

For the next three rows, through \(n=224\,305\), the closest possible pair is absent from the first \(70\,845\,651\,614\,717\,477\) digits of \(W\) in the sense that no **complete** such span fits. A row with −1 for the first position supplies a lower bound on that position, conditional on an occurrence. This finite search leaves open occurrence farther on.

## 1. Encoding an entire span

Within one row \(b_h\le n<b_{h+1}\) of the [minimum table](data/spacing_bounds.csv), a match of \(b_h\) letters forces a match of \(u=b_{h+1}-1\) letters. Thus the set of possible pairs is constant. If \(v\) is the minimizing driver, their entire span at the longest length is
\[
                      I_2^h(v)\,U_u .
\]
Its first \(h\) trimmed derivatives undo the expansions to \(v2\). Take every minimizing driver. Except at \(h=2\) there is just one through the heights tested here. At that height the drivers are 2112 and 2211, and both are tested.

Use the [cut description](coverage.md) of \(v2\), of height \(t\), phase \(\phi\), terminal \(s\), and mark after the first \(g\) symbols. Put \(w=(v2)[0:g]\), \(\ell_i=|I_2^i(w)|\). The required cut has height \(H=t+h\), left margin \(L=\ell_h\), the same terminal and phase
\[
       F=\phi+\sum_{i=0}^{h-1}\big(1-(\ell_i\bmod 2)\big)\,2^{t+1+i}.       \tag{1}
\]
Indeed each further expansion starts in 2 at the left end. At the mark the color is toggled according to the number of preceding runs. The [encoder](spacing_targets.py) also checks (1) by reading the literal span back through all its derivatives. The [targets](data/spacing_targets.csv) include both the full phase and the letters of \(v\).

Write \(S(p)=\sum_{i<p}W_i\). At driver position \(p\) test \(W_p=s\), dropping the test if \(s=0\), and the \(H\) color bits \(1-S^i(p)\bmod2\) with the subtraction applied to the parity, for \(0\le i<H\). The span begins exactly at
\[
                          S^H(p)-L .                               \tag{2}
\]
Require (2) to be nonnegative. The [boundary rule](appearance.md) handles the first three cuts as well. A start in the nonnegative ray is sufficient because the right continuation is infinite and the required guards on the left lie inside the ray. Conversely the trimmed derivatives of any actual occurrence recover such a cut. Since \(S^H\) increases strictly, the first admissible cut for each target gives its first occurrence. If targets tie, compare starts after subtracting their own left margins. The initial 1 of \(K\) cannot start \(U_n\).

## 2. Finding the matching cuts

The [scanner](span_scan.cpp) walks from zero through the first interior visit to each target of height at most 26. It records matches with \(p<3\) separately. Beyond height 26 it scans \(0\le p<109\,582\,353\,888\), using height-31 [checkpoints](word_index.md). For \(H>31\) it first requires only the low 31 colors and the seed condition.

At a block of four driver letters the first entering color is known. The two final bits of the shorter transport can be stored as flips independent of their own initial values. For each possible four-letter block, the program tabulates 27-level transport and flags every starting phase that can encounter a target prefix at any of the four offsets. To form the flags, undo the preceding letters in reverse order with colors complemented before and after. Thus no potential match can be skipped. For a flagged segment the program repeats transport through all 31 levels with actual lengths and tests every offset. The full traversal needed 2,102 such segment replays. As a control it also recovered every one of the 39 previously enumerated positive visits to the all-2 key of height 31 in their original scan range.

For a projected hit, the next color is determined by the parity of \(z=S^{31}(p)\). To advance the test, replace \(p\) by \(S(p)\) and read \(S^{31}\) again from the [extended index](long_index.md). Stop on a wrong bit, after all \(H\) colors pass, or on leaving the directory. This is justified by \(S^{31}(S(p))=S(S^{31}(p))\). A position beyond the directory cannot give an image smaller than its endpoint. For a driver ordinal beyond the scan we use monotonicity from the first unscanned ordinal as a second lower bound. Subtract the left margin before comparing the two bounds with any reported start.

## 3. Replays

For \(h=23\), the required height is 33 and both extra bits require **odd** cuts. The successful driver is 73,419,759,399. Its images at heights 31, 32 and 33 are 21,117,467,366,001,747, 31,676,201,055,471,591 and 47,514,301,594,078,548. Subtract 1,541,271. The entire span contains 3,332,584 digits.

For \(h=24\), the required height is 36 and either seed works. There are 50 projected matches. Of these 46 fail a further parity test and three extend beyond the directory before the test ends. The one success has \(p=26\,775\,568\,246\), \(S^{36}(p)=58\,482\,253\,376\,584\,086\) and \(L=2\,422\,597\). It gives a span of 6,524,980 digits. The next height needs an odd cut at that same level and fails here.

The [verification script](verify_spans.py) combines the [hit list](data/span_hits.csv) with [integer queries](data/span_queries.csv). With the binary specified it recomputes the queries and reads every reported span directly, comparing **all** its letters with the driver expansion followed by the initial block. The computations stop at fixed finite cutoffs. They give no asymptotic frequency of such pairs.

To extract the two examples with a final newline, run the following from the research folder after building the reader.

~~~sh
build/word_index --data data/word_index_long.bin digits 47514301592537277 3332584 > pair44279.txt
build/word_index --data data/word_index_long.bin digits 58482253374161489 6524980 > pair66430.txt
sha256sum pair44279.txt pair66430.txt
~~~
