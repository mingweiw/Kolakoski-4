# A run boundary surviving every derivative

16 December 2026 · Proposed classification for review

Use the full bilateral smooth shift \(X\) and shift orbits as in the [agreement graph](tail_network.md). A cut between letters is **persistent** if it is a run boundary, the induced cut in the run-length row is a run boundary, and this continues at every level. No translation is made between tests except passage to the corresponding cut. This is a restriction on the location inside the row. A branching ray instead asks whether a one-sided continuation is unique.

**Theorem.** All rows with a persistent cut, marked there, are parametrized without repetition by infinite binary lists of colors. A shift orbit has at most two such cuts. The following cases exhaust the marked lists.

1. An eventually constant list gives two persistent cuts in the orbit. The orbit differentiates in finitely many steps to the classical bilateral
   \(\omega=W^R\,1\,W\), with \(W=221121\ldots\). These are exactly the orbits with two persistent cuts.
2. A list eventually periodic of **least** period three gives just one persistent cut. The orbit has a partner agreeing on one tail, and none agreeing on the other.
3. Every remaining list gives just one persistent cut and **no partner on either tail**, even allowing arbitrary translations and all smooth rows.

All the orbits of case 1 have partners on both sides. The lists in case 2 eventually repeat a rotation of \(122\) for a left partner and a rotation of \(112\) for a right partner. Equality of two rows throughout counts as no partner. In particular there are only countably many orbits having both a persistent cut and any distinct asymptotic partner.

## 1. The marked parametrization

Let \(I_i\) integrate in alternating colors beginning with \(i\). Write \(\bar i=3-i\), with the same bar on a list operating entry by entry. For a list \(\alpha\) read from the observed row towards its ancestors, define the ray
\[
                R(i\beta)=I_i R(\beta).
\]
It is unique. Even if two input rays have no common initial digit, their integrations in the same orientation share the first digit. More generally a common initial word \(w\) gains at least one site, as the runs for the next two digits have the same first color. Existence follows by starting at arbitrary finite depth with any infinite ray and passing to the limit on each prefix. The marked bilateral row is
\[
               R(\bar\alpha)^R\ \big|\ R(\alpha).
\]
The two inner colors are opposite. Differentiating at the bar preserves it and removes the first instruction. This constructs all derivatives and proves smoothness. Conversely the first digit on the right at each successive cut recovers exactly the list. These maps are continuous in both directions since each finite number of operations reads a finite neighborhood.

For two different persistent cuts, differentiate the interval between them. Its positive integer length never increases, so it eventually stays constant. From then on every digit of each such interval must be 1, since integration preserves its length. Two consecutive digits cannot both remain 1, since their two singleton runs have opposite colors. Hence the eventual distance is one. This excludes three cuts. For a remaining single digit 1 at all deep levels, the color on its left cut must always be 1 and that on the right cut always 2.

The constant list \(2^\infty\) produces \(R(2^\infty)=W\), and \(R(1^\infty)=1W\) by the defining recursion. Thus either constant list gives \(\omega\), at one of the two cuts around its central 1. A persistent parent cut has exactly one persistent image on each specified integration, and every persistent child cut comes from one in the parent. This gives both directions of case 1. The [classical triple](classical_orbit.md) gives partners at both ends, and the existence of a partner at a given end is preserved under every integration.

## 2. A persistent cut and a left split

Suppose a different orbit agrees sufficiently far left, and align this pair. Mark the cut \(p\) just before the first difference and the persistent cut \(q\) of the row under study. The distance \(l=q-p\) is signed. On integration the first difference is displaced one site past its corresponding run start. The persistent cut moves exactly to the corresponding start. Thus with \(S(i+1)-S(i)\) equal to the digit at \(i\) on this row, the new separation is
\[
                   l'=S(q)-S(p)-1 .                               \tag{1}
\]
The same two marked cuts can be followed at every ancestor. Indeed a distinct partner stays distinct by the [tail argument](tails.md#1-one-common-tail).

If \(l\le0\), its image is at most \(l-1\). If \(l\ge6\), its image is at least \(l+1\) since each triple has a 2. Thus \(1\le l\le5\) at all sufficiently deep ancestors. For the intervening word \(u\) the operation in integration order is
\[
                    u\longmapsto I_c(u)[1:] ,                       \tag{2}
\]
where \(c\) is the color used at the split. Keep each arrow on a directed cycle of the graph of words without triples of lengths one through five. The complete result is

| Words in order | Departing colors at the split | Corresponding colors immediately right of \(q\) |
|---|:---:|:---:|
| 2 | 2 | 1 |
| 21 | 2 | 2 |
| 112, 211, 121 | 112 | 221 |

For the last column, toggle the starting color if the length of \(u\) is odd. For example \(I_1(112)=1211\) yields 211. All three cycles are disjoint, so the infinite ancestry is eventually on one of them. The first two possibilities give precisely the two cuts already described. Reading the last column of the third in the opposite time direction gives repetitions of a rotation of 122. This proves necessity.

For sufficiency take any position in the third cycle and extend it periodically into the past. At every step assign to the left of \(p\) the reversed [branching ray](classical_orbit.md#individual-left-branching-rays) with the history of colors at that split. Put the indicated word \(u\) between the two cuts. Put \(R(\alpha)\) on the right with the history in the last column at \(q\). These rows integrate exactly into each other. One digit from the expansion of \(u\) is added to the left ray, (2) gives the next center, and the right ray follows its own recursion. This constructs a smooth row with the required branching and persistent cut. Uniqueness at \(q\) identifies the row. Both properties persist through arbitrary further orientations, proving sufficiency for all finite initial portions of the list.

Reversal interchanges the tails and complements the list at the persistent cut. The two nonconstant period-three necklaces are different. This proves that a single-cut orbit cannot have both kinds of partner and completes the classification.

## 3. A restriction on automatic words

Suppose the classical word were automatic in an integer base. **Every row in a minimal subsystem of its bilateral hull with a persistent cut would then have no asymptotic partner anywhere in the full smooth shift.**

Indeed the exceptional rows above become periodic on orbits under run differentiation, of period dividing three, after finitely many derivatives. Minimality passes to the derivative, since run starts have bounded gaps and the return map at them is minimal. For an automatic hull the minimal systems carry unique invariant probabilities. For example decompose the constant-length presentation into closed primitive classes after powering. Their primitive subshifts are uniquely ergodic, as are their codings. Every minimal subsystem arises this way, by the block argument below.

To see the last assertion directly, in a long segment of a minimal subsystem count a word typical of its ergodic probability using large aligned substitution blocks copied from the original sequence. The limiting laws of these blocks are mixtures of the primitive class laws. Indeed after descending \(j\) powered levels a uniformly chosen child lies in the transient set with probability tending uniformly to zero as \(j\to\infty\). With \(j\) fixed, the remaining depth tends to infinity, so the primitive child blocks converge in frequencies to their laws and joins have negligible mass. First discard the two partial blocks using segments much longer than the blocks. Thus the ergodic probability belongs to the convex hull of the primitive laws and equals one of them. Its support is the minimal set and is uniquely ergodic there.

A minimal row returning on orbits after three derivatives therefore gives a period dividing three for an ergodic law. The [automatic obstruction](automatic.md) rules this out. In detail, the uniform estimate for the widths at a suitable depth \(t\) forces the geometric mean of the three digit means to equal the common speed \(r\), by expanding a typical interval \(3t\) times. Each mean is rational and \(r\) is an algebraic integer, so \(r^3\) would be an integer. The interval bound \( (3-1/8192)/2\le r\le(3+1/8192)/2\) puts \(r^3\) strictly between 3 and 4. This proves the restriction. Nothing in it presupposes that the full set of smooth rows occurs in the classical sequence.
