# Long equal and complementary pairs beyond the original cutoff

17 December 2026 · Exact finite computation

Use \(W=221121\ldots,\ K=1W,\ D_N=2\cdot3^N\) and zero-based starts. For every prefix ending by
\[
                       L=38\,034\,907\,565\,647\,191
\]
the [extended table](data/higher_collisions.csv) gives the maximum repeated length, both with and without a restriction to odd shifts, and the maximum length of a complementary pair. It includes the inverse question of the earliest second start for a fixed length. These results extend the [original search](first_collisions.md) through \(D_{33}\).

| Pair type | At \(D_{34}=33\,354\,363\,399\,333\,138\) | At \(L\) |
|---|---:|---:|
| Equal | 1,573,498,001 | 1,623,772,380 |
| Equal at odd displacement | 1,573,498,001 | 1,573,498,001 |
| Complementary | 2,360,241,976 | 2,360,241,976 |

The table applies to both words. For the final column the following starts are for \(W\). Add one to each for \(K\). The later start is the earliest possible for the indicated maximum length.

| Pair type | First start | Second start |
|---|---:|---:|
| Equal | 31,403,830,206,389,568 | 33,608,198,751,889,680 |
| Equal at odd displacement | 4,252,014,117,134,328 | 19,554,331,616,354,023 |
| Complementary | 6,378,021,174,187,939 | 29,331,497,432,707,422 |

Thus any [parity decision from the following letters](complement_criterion.md) would require at least **1,573,498,002 letters**. This lower bound leaves the existence of such a rule open.

~~~sh
python3 -B first_repeat.py --extended --prefix 33354363399333138
python3 -B first_repeat.py --extended --kind odd 1573498001
python3 -B first_repeat.py --extended --kind complement --word K 2000000000
~~~

## 1. From phases to maximal intervals

Write \(S(x)=\sum_{i<x} W_i\). The [phase list search](phase_front.md) records pairs of terminal cuts \(t<p\) at height \(h\), with common entering colors, and physical positions \(x=S^h(t),\ y=S^h(p)\). Every such pair used here is positive. Start with the empty cut, integrate through those colors and at each step include one site on either side. Write \(l,g\) for the resulting distances left and right of the literal cut. If the seeds agree we may instead start with the common letter, giving the same \(l\) and a greater right extent \(r\). These three widths are computed by [the flank program](phase_widths.cpp) and listed in [the data](data/phase_widths.csv).

The two earliest possible starts for these cuts are \(x-l,y-l\), with common length \(l+g\) for opposite seeds or \(l+r\) for identical seeds. Indeed the [cut characterization](nearby.md) supplies the phase constraint and the reverse derivative adds at most one letter on either side per step. Every shorter length is possible at the two starts. For an odd shift require \(y-x\) odd. For complementary words [the derivative argument](opposite_words.md) requires that same odd shift one level earlier. Extend its entering colors by the color at \(x\), use the new widths and replace \(x,y\) by \(S(x),S(y)\). In \(K\) the two displayed positive-index starts move one place to the right.

For the largest complementary example the height-49 cuts \(10\,003\,374,46\,002\,674\) have opposite seeds. The two physical cuts differ by an odd number. Their left and right extents are 618,718,713 and 954,779,288. At height 50 the left and right extents in the complementary expansion are 928,076,738 and 1,432,165,238. Their sum gives 2,360,241,976.

## 2. Why the finite cutoff suffices

Let \(U_h\) bound the length of an arbitrary height-\(h\) word by the largest padded expansion from a two-letter unequal pair. The [original bounds](first_collisions.md) use the exact strong tree through generation 30 and then the interval recurrence
\[
 U_{h+1}=\left\lfloor\frac{(3\cdot8192+1)U_h+25\,151\,710}{16384}\right\rfloor+2.
\]
Thus \(U_{46}=838\,435\,126,\ U_{47}=1\,257\,705\,400,\ U_{48}=1\,886\,636\,401\). Allow one extra site for \(K\). The original records already exceed \(U_{46}+1\) for equality and \(U_{47}+1\) for complementarity. It suffices to add driver matches from height 47 onward. The verification merges the old records with the longer candidates and checks that the older records stay unchanged.

One must also bound what could have been missed **inside** each higher row. The [last-cut table](data/phase_caps.csv) gives, for a scan of \(m\) positions, \(Y_h=S^h(m-1)+1\). An omitted pair has later terminal cut at least \(Y_h\). That cut lies inside the later copy of the actual repeated word. In the complementary case the terminal cut is moved by \(S\), so it is at least \(4\lfloor Y_h/3\rfloor\) by absence of triples. The same lower bounds work with the additional initial digit in \(K\).

* For \(48\le h\le55\) these lower bounds reach or exceed \(L\). At height 55 no pair remains within the scan. Higher matches would need a surviving pair there, or an omitted cut which only moves farther right.
* At height 47 one has \(Y_{47}=25\,356\,605\,036\,827\,544\). An equal block at an odd displacement has already reached \(U_{47}+1\) by then. For a complementary pair, length \(U_{48}+1\) has already appeared by \(4\lfloor Y_{47}/3\rfloor\). In either case every shorter length has also appeared. Thus any newly omitted match at this height is too late to improve a record.

The [record verifier](verify_higher.py) checks these inequalities for each of the six tables. For every candidate it clips the length to the available prefix. Keeping the earliest second start for each attainable length gives a list of constant ranges. The inverse for a prefix of size \(N\) uses the last range whose first length plus its second start is at most \(N\), then clips its last length at \(N\) minus that start.

## 3. Reading both copies

The [streaming check](verify_long_pairs.py) starts at two entries of the [height-31 directory](long_index.md), selected by physical coordinates. It reads the digits on both sides, compares them in order and checks the neighboring letters. The [digests](data/long_pair_checks.csv) are SHA-256 of ASCII digits with no line breaks. The comparison itself is byte by byte, complementing one stream where required. The seven checks cover 11,180,752,746 digits on each side. The two records in common with the earlier calculation have the same digests as before. This is a check on the witnesses. Exhaustiveness comes from the phase search, the terminal height bound and the range argument above.
