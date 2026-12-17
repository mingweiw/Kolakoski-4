# The first repeated block anywhere in a prefix

15–16 December 2026

Use zero-based indices and allow overlaps. Set \(W=221121\ldots,\ K=1W\). For \(X=W,K\) put
\[
 I_X(n)=\min\{b:\exists a<b,\ X[a:a+n]=X[b:b+n]\}.
\]
This is the **initial non-repetitive complexity**. Exactly \(I_X(n)\) consecutive length-\(n\) windows at the beginning are distinct, and the next one repeats. Equivalently the first prefix length containing a repeated length-\(n\) word is \(n+I_X(n)\). A different statistic is the [first return of a specified block](nearby.md). Here neither occurrence is prescribed.

**The first repeated billion-digit block.** In \(W\) the two starts are
\[
       3\,484\,264\,169\,199\,252,\qquad 5\,026\,978\,404\,986\,403 .
\]
The second copy finishes at prefix length \(5\,026\,979\,404\,986\,403\).
There are **1,091,958,409** consecutive matching letters at these starts.
This is the longest repeated block anywhere in the first
\(D_{33}=11\,118\,121\,133\,111\,046\) digits. The two starts in \(K\)
are one greater. For each word the table contains 89 exact plateaus,
covering every length up to this maximum. Section 5 gives a direct
comparison of the digits. Minimality uses the exhaustive search and
stopping proof in Sections 1 and 2.

~~~sh
python3 -B first_repeat.py 1000000000
python3 -B first_repeat.py --prefix 11118121133111046
~~~

**The first repeated million-digit block.** In \(W\) the two starts are
\[
                   307\,998\,676,\qquad 9\,364\,630\,211 .
\]
In \(K\) add one to both. A [compressed text file](data/repeated_million.txt.gz) contains the million digits with no terminal newline. The copies actually match for **1,079,965** digits. Their neighbors on the left differ, and the first letters just beyond them differ. This is the longest repeat anywhere in the first \(D_{21}=2\cdot3^{21}=20\,920\,706\,406\) letters.

~~~sh
python3 -B first_repeat.py 1000000
python3 -B first_repeat.py --prefix 20920706406 --word K
~~~

The [step function](data/first_collisions.csv) gives \(I_X(n)\) and one earlier start for each indicated interval of lengths. With the prefix option the program returns the largest \(n\) for which \(n+I_X(n)\) fits, zero if necessary. Use the [two positions](first_repeat.py) literally. For instance the first million-digit duplication in \(W\) finishes at **prefix length** \(9\,365\,630\,211\). The position of its last digit is one less.

## 1. Which candidates are sufficient?

Let \(S(x)=\sum_{i<x}W_i\), \(P(x)=\max(0,S(x)-1)\), \(R(x)=S(x)+1\). At index \(t\) write \(\theta_h(t)\) for the parities of \(t,S(t),\ldots,S^{h-1}(t)\). For \(h\ge1\) consider two indices \(t<p\) with identical \(\theta_h\). If the digits \(W_t,W_p\) agree, put \(l=1\). Otherwise put \(l=0\). For \(t>0\) keep the candidate
\[
   a=P^h(t),\qquad b=P^h(p),\qquad n_*=R^h(t+l)-a.                 \tag{1}
\]
It works for every length from 1 through \(n_*\), clipping to \(D-b\) when working in a fixed prefix of length \(D\). Indeed integration at each step allows a maximal flank of one extra digit on both sides. They agree by the orientations at the cuts. The core is the common digit if \(l=1\), or the empty word at the common phase otherwise. The shift of the copies is \(S^h(p)-S^h(t)\).

To see why this covers **all** repetitions, take any two equal nonempty words of length at least two and trim runs until the first singleton or empty interval. By the [cut lemma](coverage.md) and [return formula](nearby.md) the terminal cuts correspond to some such \(t,p,h\). Their literal images are strictly before the exclusive endpoints of the blocks. The starting positions of both occurrences can only be as far left as the iterates of \(P\), and their endpoints can only be as far right as the iterates of \(R\) on the two terminal ends. The maximal choice in (1) contains the original occurrences, including when they came from a gap and the digits also agree. Thus for the original length, (1) furnishes a second start at least as early. For \(K\) away from its origin add one to both starts.

At \(t=0\) in \(W\) only a singleton is possible. All nontrivial prefixes start with the complete double 22, and retain the first letter at every derivative step. For this case take
\[
               a=0,\qquad b=S^h(p),\qquad n_*=R^h(1)
\]
with the same-digit requirement. For \(K\) an initial block of length at least three repeats exactly when the corresponding \(W\) prefix of length one less repeats at the same shift. A later 22 must have previous digit 1. Thus the origin candidate for \(K\) has the same \(a,b\) and one more letter. Deal with lengths one and two directly in both words.

To assemble the table, sort candidates by \(b\). Keep a new interval whenever the available length increases. If several candidates have the same \(b\), one of maximal length suffices. The preceding proof gives equality with the true minimum once we verify the scan limits.

## 2. Why we may stop the scan

The proof uses the [cut totals](data/pair_spans.csv), the [colliding pairs](data/initial_pairs.csv) and the [length checks](data/collision_checks.csv). For each \(h\), test consecutive \(p\) from 0 while
\[
                  S^h(p)<D,\qquad p<24\cdot2^{\lfloor h/2\rfloor}.
\]
The constant 24 is a search parameter. Nothing about an expected number of pairs or a random distribution enters the proof.

* If the physical cutoff is reached first, every possible second cut at that height in the prefix has been considered. The program checks where the next cut lies.
* If the index limit is reached, denote the last scanned physical cut by \(x\). Every untested second cut is at least \(x+1\). As that cut is **strictly before** the end of any occurrence with this terminal history, any omitted second copy must finish at a prefix length greater than \(x+1\). For \(W\), let \(U_h\) bound the length of every word with terminal height \(h\). Check that the candidates already find a duplicate of length \(U_h\) finishing by \(x+1\). Then they also find one at every shorter length by this time, so no omitted pair could improve an answer. Use \(U_h+1\) for \(K\), to include its special beginning.
* At the final tested height the scan through the physical cutoff is complete and there are **no pairs**. Higher coincidences within the prefix are therefore impossible. Matching lists remain matched after deleting their last coordinates, and \(S^h(p)\) can only decrease as \(h\) decreases.

For \(U_h\) take the largest length of a padded pair at generation \(h\) as in [the lookup bound](nearby.md). The [strong tree](data/strong_levels.csv) gives these through 30. Subsequently use
\[
       U_{h+1}=\left\lfloor\frac{(3\cdot8192+1)U_h+25151710}{2\cdot8192}\right\rfloor+2 .
\]
Every padded pair is smooth and [extendable](complexity.md). Apply the [height-28 discrepancy estimate](smooth_bound.md) to its digit sum and add two flank letters. No extension of the measured tree by extrapolating observed ratios is needed.

## 3. Computing the lists efficiently

A key records the digit minus one in bit zero. The next \(h\) bits record entering colors minus one, starting at the lowest available bit. A 1 in that list denotes even parity. Every height uses the same driver \(W\).

[The pair scanner](initial_pairs.cpp) calculates the shorter columns directly by iterated run decoding. For higher levels the [two-height count pass](wide_counts.cpp) already sees the position \(S^N(q)\), the key at \(q\) and its width for every cut in the prefix \(D_N\). The [additional columns](highcuts.hpp) take the subsequence \(q=S^j(p)\), concatenating the \(j\) upper colors at \(p\) with the \(N\) colors at \(q\). This gives exactly \(\theta_{N+j}(p)\) and the physical position \(S^{N+j}(p)\). The event lists are nested since \(S^{j+1}(\mathbb N)\subset S^j(\mathbb N)\). They are generated from the raw driver and small integration tables, checking the digit at the junction. The marker files are temporary native binary pairs of unsigned 64-bit integers, key followed by physical position.

Sorting each column by phase and then index gives every pair, including opposite seeds. At a match we compute the whole possible left flank by reading in reverse with all entering colors flipped. On the right we compute both the gap reach and, if available, the singleton reach. The [pair table](data/initial_pairs.csv) stores these three lengths measured from the literal cut. At the origin the formal left flank must be dropped as in Section 1.

## 4. An independent check of the million-digit example

There is a short way to audit the most interesting plateau. From the strong tree, a terminal height through 29 allows at most 848,359 digits in \(W\). Compute just two columns out to \(D_{21}\) by summing **actual digit streams**, without an integration dictionary. There are 109,093 cuts at height 30 and 72,717 at height 31. The latter have no equal phases, so all higher cuts are excluded. At 30 there are exactly two pairs.

| \(t,p\) | Digits | Left reach | Right reach used | Total |
|---:|:---|---:|---:|---:|
| 1,610 and 48,820 | equal | 322,717 | 757,248 | 1,079,965 |
| 1,611 and 48,821 | different | 411,000 | 368,810 | 779,810 |

Only the first pair can supply a million digits. The cut positions there are \(308\,321\,393\) and \(9\,364\,952\,928\). Subtracting the left reach gives exactly the two stated starts. This also proves uniqueness of the **maximal** repeated pair of this length in \(D_{21}\).

[The raw program](raw_early.cpp) does the two column scans and can generate the actual repeated letters independently. [The checker](verify_collisions.py) uses integer arrays, reconstructs both maximal intervals literally from the entering colors, checks the stored million letters, and accepts the independent files via its columns option. The extra single position in the stop argument below makes the requested initial list inclusive of its last cut.

~~~sh
mkdir -p /tmp/kola-literal
build/raw_early 30 109093 --next 109094 > /tmp/kola-literal/literal30.csv
build/raw_early 31 72717 --next 72718 > /tmp/kola-literal/literal31.csv
build/raw_early --compare 307998676 9364630211 1079965 > /tmp/kola-literal/exact.txt
python3 -B verify_collisions.py --columns /tmp/kola-literal
~~~

The two copies have flanks 1 and 1 around the first, 2 and 2 around the second. The smaller [smoke test](smoke.py) checks a new set of marker files against all published pairs in the common range. The checker independently recomputes full low columns and searches literal words for small lengths. The largest columns still require rerunning their generator for a full check of completeness.

## 5. A billion-letter comparison

At height 48 in \(D_{33}\) just one pair has the same phase. The two
indices \(12\,295\,585,\ 17\,739\,709\) have opposite digits. The
corresponding cuts are \(3\,484\,264\,775\,847\,919\) and
\(5\,026\,979\,011\,635\,070\). Their matched gap extends 606,648,667
places to the left and 485,309,742 places to the right. The full phase
scan at height 49 gives no pair. The [complete checks](data/collision_checks.csv)
also cover all the smaller heights. The second start above is earliest
for every length from 727,971,879 through 1,091,958,409.

[window_stream.cpp](window_stream.cpp) reconstructs this word directly
from the common phase (even key 413449094700372). Begin with an empty
word and a mark between sites. At each step the prescribed color is the
one that would start the run at the mark. Flip it according to the
parity of the distance to the left end. Expand the word, add one opposite
site on the left and one on the right, and move the mark according to
the sum of the digits to its left plus one.

As a separate check we used [checkpoints at heights 30 and 31](data/billion_cuts.csv)
from the [first-arrival calculation](appearance.md). The generator
regenerates the driver from the initial 22, skipping whole groups using
a table at depth 16. At each checkpoint it starts an independent stream
on the bottom row. Each required tile is expanded in raw bytes, checking
its length and exit phase. Neither the common gap nor the proposed
derivative height is used for this part. The comparison reads both
windows at both heights and the padded gap in blocks. All five streams
agree for 1,091,958,409 bytes. The flanking digits are 2 and 1 for the earlier window, 1 and 2
for the later one. This tests the witness, independently of the
argument that the search has no missing candidate.

~~~sh
make OUT=build build/window_stream
python3 -B verify_billion.py --bin build/window_stream
~~~

The [saved digests](data/billion_checks.csv) use SHA-256 of ASCII digits
with no newline. The checker compares bytes before hashing. Its
**--output** option can regenerate a 1.1 GB text copy. With no **--bin**
the checker only verifies consistency of the published records. To check
the supplied cut rows against the full regenerated checkpoint list, add
**--cuts series/32.cuts series/33.cuts** to the full comparison. The checkpoints
themselves are verified by the long replay, and the compact comparison
assumes those starting phases and coordinates.
