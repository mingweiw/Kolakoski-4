# The shortest smooth word missing from a classical prefix

15 December 2026

Here \(W=221121\ldots\) and \(K=1W\). Use **windows wholly inside the indicated prefix**, starting at zero. A smooth word has no triple at any step of taking the run lengths and removing exposed ones at the two ends. The question is finite. The first length at which some smooth word is missing from a prefix is distinct from the question of whether some smooth word is absent everywhere.

**Finite result.** In the first \(D_{33}=11\,118\,121\,133\,111\,046\) letters **every smooth word through length 668,428 occurs**. Exactly one word is missing at length 668,429, for both starting conventions. Its first 32 digits are 21221211211221221121221211211221. Its code and SHA-256 are in [the table](data/coverage.csv). The [first-arrival calculation](appearance.md) locates it in a longer prefix.

| \(N\) | Prefix length \(D_N\) | First missing length | Counted through length |
|---:|---:|---:|---:|
| 12 | 1,062,882 | 203 | 301 |
| 16 | 86,093,442 | 692 | 1,019 |
| 20 | 6,973,568,802 | 3,512 | 5,155 |
| 24 | 564,859,072,962 | 17,435 | 26,082 |
| 28 | 45,753,584,909,922 | 88,252 | 131,975 |
| 31 | 1,235,346,792,567,894 | 297,624 | 445,321 |
| 32 | 3,706,040,377,703,682 | 445,792 | 667,953 |
| 33 | 11,118,121,133,111,046 | 668,429 | 1,001,871 |

The selected rows agree for \(W\) and \(K\). The [sampled profiles](data/coverage_profile.csv) list additional lengths. At level 33 the [compressed window counts](data/window_law.csv.gz) also specify the number missing at every intermediate length. The [sampling comparison](sampling_test.md) explains why coverage can differ sharply from that of independent draws.

## 1. A code that decides occurrence away from the ends

Let \(S(i)=\sum_{j<i}W_j\). Reading digit \(W_i\) produces a run of this length at position \(S(i)\), in color \(2-(i\bmod2)\). For a fixed cut \(p\) and height \(h\), its color list gives the first run colors at
\[
                 p,\ S(p),\ \ldots,\ S^{h-1}(p).
\]
Store these colors, minus one, in bits 1 to \(h\), beginning with the least significant of those bits. This even integer is called the phase. Adding \(W_p-1\) in bit zero gives the key of the literal tile.

**Cut lemma.** Starting from a nonempty smooth word \(v\), take the trimmed derivative until first reaching a singleton or the empty word. Write \(h\) for the number of steps and \(s=1,2\) or \(0\) for the terminal digit or empty. There is one intrinsic phase \(\phi\) of length \(h\) with the following properties.

* Every occurrence of \(v\) in \(W\) yields a cut \(p\) of phase \(\phi\) and, if \(s>0\), digit \(W_p=s\).
* Every such cut produces \(v\), provided three driver letters are available on either side of the terminal interval. If this interval plus the margins has its entire literal \(h\)-fold expansion in the search region, then the occurrence is inside that region.

Here an interval \([a,b)\) has literal expansion \([S(a),S(b))\). The cut in the lemma is the left end of the terminal interval. It need not be the left end of any earlier derivative of the word.

**Proof.** At each step of trimming an occurrence, the retained runs are complete and internal or double. In reverse, a nonempty parent occupying \([a,b)\) yields an interval
\[
                          [S(a)-l,S(b)+r),                    \tag{1}
\]
with \(l,r\in\{0,1\}\). The unit flank on either side is compulsory if the corresponding parent digit is 1 and optional if it is 2. For the empty parent the only inverse words of length greater than one are \(12,21\), with both flanks present. In an actual occurrence of such an unequal pair the change of color is exactly at a run boundary.

Read the derivative history backwards. Start with gap \(g=0\) from the current left edge to the literal image of the terminal cut. The color of the first core run is the first letter of the child if \(l=0\) and its second letter otherwise. For the empty core take the right-hand letter. Flip this color if \(g\) is odd. This is the next bit's color at the literal cut. Update the gap by
\[
                        g'=l+\sum_{i<g}u_i,                     \tag{2}
\]
where \(u\) is the current parent word. All of this is read from \(v\). In particular the code does not depend on the occurrence. Conversely if the list of colors and the terminal digit match, the same flank choices reproduce the word inductively. A margin of three letters expands to at least four sites, losing at most one to (1). This proves both assertions.

All formal codes occur in the **full smooth language**. Start with the indicated terminal and choose any smooth context giving the three margins. For instance use \(221121221\), with the cut at index 3 for digit 1 or 4 for digit 2 or the empty interval. At each step adjust the first color of the whole context by the parity of the number of preceding letters so that the literal cut gets the prescribed color. Use (1). Literal integration preserves smoothness since the trimmed derivative is a factor of the input. This construction requires no assumption about the orbit of \(W\).

## 2. All words in a code form an integer rectangle

For fixed \((h,\phi,s)\) use only compulsory guards. Let \(m\) be the resulting length and \(l_0\) the final left gap from (2). Always taking guards instead extends the left end by \(A\) sites and the right by \(B\). Then all words of the code have the following description, with no repetitions:
\[
        (x,y)\in\{0,\ldots,A\}\times\{0,\ldots,B\},\qquad
        |v|=m+x+y.                                               \tag{3}
\]
In the largest realization, delete \(A-x\) letters at the left and \(B-y\) at the right.

To see this, use the common smooth context of Section 1. Left choices are independent of right choices after the first step. For a start \(a\) the possible next starts range from \(S(a)-1\) through \(S(a)-{\bf1}_{W_a=1}\), using the digits of the current context in this formula. The next input start \(a+1\) has smallest output start exactly one beyond this range. The possible right ends likewise run from \(S(b)+{\bf1}_{W_{b-1}=1}\) through \(S(b)+1\), with consecutive disjoint ranges as \(b\) varies. Check the first step separately if the parent is empty. This proves the interval and independence assertions. Different choices lead to different raw words because the derivative history recovers all guards.

Thus the number at length \(n\) in this code is
\[
 (n-m+1)_+-(n-m-A)_+-(n-m-B)_++(n-m-A-B-1)_+.                 \tag{4}
\]
Equivalently this is the number of lattice points on a diagonal of the rectangle. In [the profile proof](profile_corners.md) the same four-corner calculation is organized by padded integrations.

**Edge corrections.** For a compatible cut with \(z=S^h(p)\) the minimal interval is \([z-l_0,z-l_0+m)\). To fit inside \([a,b)\), keep just the lower-left subrectangle with
\[
           x\le z-l_0-a,\qquad y\le b-(z-l_0+m).                 \tag{5}
\]
A negative upper bound gives the empty set. The union of these subrectangles over the compatible cuts is the part present. Apply (4) to the disjoint rectangles remaining. No independence assumption between positions is involved.

Formula (5) is also exact at the left edge. Extend a finite smooth driver segment to the left by [smooth extendability](complexity.md), then expand around the same literal cut. The expansion to its right from the old origin agrees at all levels. Therefore every interval surviving the clipping is valid. Use \(a=0,b=D_N\) for \(W\), where \(D_N=2\cdot3^N\). For \(K\) append one site at coordinate \(-1\) carrying digit 1 before \(W\), and use \(a=-1,b=D_N-1\). This extra site reproduces itself in every row by \(S(-1)=-1\). It is a singleton run. If a window of length at least two begins there, it loses this run in the very first derivative, so its terminal cut is still nonnegative. Single digits are checked directly.

## 3. How far the code list is needed

The interior obtained by deleting one letter on each side of a shortest inverse evolves by **padded** integration at each subsequent step. Indeed an end digit 1 has a guard and loses it, leaving one letter from the core run. An end digit 2 has no guard and leaves one of the two copies. After the first step the interior is empty or one letter. Consequently after another \(j\) steps it contains some \(j\)-fold padded expansion of the empty word. To see containment for the singleton case, the padded integration of a subinterval is a subinterval of the padded integration of the entire word, with the appropriate entering color. Extra optional guards can only enlarge the length by (3).

Write \(b_j\) for the least length of a \(j\)-fold padded expansion from the empty word, with \(b_0=0\). These are the minima in [the strong tree](data/strong_levels.csv) with row index \(j-1\) for \(j\ge1\). They strictly increase. Therefore
\[
                       H(v)>h\quad\Longrightarrow\quad
                       |v|\ge b_h+2.                            \tag{6}
\]
The search at height \(h\) is exact through \(b_h+1\). The full counts \(P(n)\) in this range come independently from the [strong-word identity](complexity.md).

## 4. Scanning the prefix

Let \(t\) be the number of complete \(N\)-tiles ending by \(D_N\), and put \(M=S^{N-h}(t+1)\). Here \(0\le N-h\le2\). The scan covers the driver indices \(0,\ldots,M-1\) at height \(h\), ending at \(S^N(t+1)>D_N\). It also checks \(S^N(t)\le D_N\). Equality is allowed. A possible empty-terminal occurrence still needs at least one site to the right of its literal cut, so no later cut has to be tested.

Reserve the first three and last eight driver letters. Every other driver letter has the three required margins even after excluding the last, possibly clipped, \(N\)-tile, which spans at most four \(h\)-tiles. There is room also for the one-site shift in the \(K\) convention. Record the keys of the interior letters in a bit vector. A singleton code is missing there when its key is missing. An empty code is missing there when both seeds at its phase are missing. Only these missing codes need (3) and (5).

**Going down a level.** A key \(u\) occurs as a first child if either \(2u\) or \(2u+1\) occurs. For the second child, the digit is the same as for the first child, and the first child's outgoing phase must be the desired phase. Invert the one-letter permutation at that digit and call the resulting first-child key \(r\). The only possible parent is \(2r+1\). Thus testing these three parents gives exactly the missing set in the expansion of the interior. Repeat until this set is empty. Expand the reserved edges as well when needed. Once all keys occur at a level, every lower key occurs by first-child projection.

The [scanner](coverage.cpp) reads the sparse cuts of [the prefix sweep](long_scan.cpp), regenerates the upper driver, and expands it through at most two levels. The transition on each lower tile returns its length and outgoing colors. Different stretches between cuts can be evaluated in parallel order in one thread. Only one thread updates the bit vector. The last two entering colors each flip only their own bit of the outgoing vector. The last color preserves length and the penultimate one changes it by the discrepancy of the preceding level. This permits a table of \(2^{h-1}\) eight-byte entries. All packing bounds and totals are checked. The first and last batches handle the edge sites explicitly.

For the original scan all stored cut positions and phases are checked. In the projection mode a cut from a higher scan at the same driver index gives the required low phase bits. All physical positions are recomputed from summed widths. A final partial segment need not have a stored phase at its right end. Its final tile has to straddle \(D_N\) in the specified convention, and the last begin and the number of upper tiles are compared with [the separate global counts](data/global.csv).

## 5. Verification and data

* [Missing codes](data/missing.csv.gz) gives \(N,h,\phi,s,m,A,B\) in that order for every interior omission. The [scan summaries](data/coverage_scans.csv) and [reserved edges](data/coverage_edges.csv) complete the input to the calculation.
* [The primary results](data/coverage.csv) give the first absent length, number absent at this length and one witness per prefix and starting convention. The SHA-256 is of ASCII digits without a newline. The [largest-prefix witness](data/first_gap.txt.gz) has one trailing newline after decompression.
* [The sampled profiles](data/coverage_profile.csv) give full counts, numbers missing and their total canonical mass with an integer denominator. Each word contributes \(3^{-h}\) if the terminal is empty or \(3^{-h}/2\) otherwise by the [cylinder formula](renyi.md). Equations (3)–(5) and the missing table determine the counts at every intervening length as well.
* [The Python check](verify_coverage.py) tests the code against independent inverse derivatives, verifies small keys from literal prefix sums, compares short windows with exhaustive smooth-word extension, applies the edge corrections, and reconstructs and differentiates the witnesses.
* [The second C++ program](verify_ranges.cpp) checks **every** missing class. It starts with a nine-letter smooth window, integrates the top levels literally, then follows the four moving endpoints by integrating six neighboring letters at each step. It inverts the forward permutations by enumeration. This is a separate check of the lengths and offsets computed from [sums of individual flank widths](coverage.hpp). It does not redo the large presence scan.

## 6. Forward census at the next prefix

At \(D_{34}=33\,354\,363\,399\,333\,138\) the [forward scan](cover32.cpp) uses height 32. The low bit of a key is the driver digit minus one. The remaining 32 bits are the entering colors minus one, the earliest first. The regular directory gives the first 31 colors at its checkpoints. The parity of the corresponding physical position supplies the last one. The extended directory locates the endpoint by \(S^{32}(i)=S^{31}(S(i))\).

For this census the retained driver indices are \([3,77\,309\,439\,677)\). The last cut before the endpoint is at \(33\,354\,363\,399\,320\,703\) and the next is at \(33\,354\,363\,399\,447\,738\). The three reserved keys on the left and the five on the right all occur in the retained range. Of \(2^{33}\) possible keys, **8,588,874,482** occur and **1,060,110** are [absent](data/missing34_forward.csv.gz). There are 64 phases missing both seeds. For each, the second-child test in Section 4 supplies a parent. Thus all lower keys occur.

The [short check](verify_missing34.py) verifies the file digest, strict order, reserved keys and pair count. It inverts each relevant run recursively to test the second-child sources, independently of the scanner's action table. It takes the list of omissions as input. A complete reverse pass and the subsequent conversion to missing words remain unfinished. No first missing word at \(D_{34}\) is inferred from this census.
