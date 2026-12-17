# What can bounded letters contribute?

16 December 2026 · Proposed proof for review

Use the phase graphs, laws on minimal supports \(Y_j\), period \(s\), maps \(M,T\), eventual image \(V\) of dimension \(b\), and loop count \(m_1\) of [the cycle calculation](cycle_rank.md).

Suppose a second substitution, powered if needed, has a primitive class of \(g\) letters with growing outputs. The class reaches only its own letters and letters with bounded outputs. Its limiting law is the one on \(Y_0\). Assume that gaps of bounded letters between successive growing images have uniformly bounded **output** length. These hypotheses are justified in [the application](twelve.md).

**Proposition.**

1. If the class reaches no bounded letter with nonempty iterated output, \(b\le g\). If there is at most one bounded letter, \(b\le g+1\).
2. For \(s=1\), no matter how many bounded letters there are, one can delete from the spectrum on \(V\) a subset of
   \[
                                  1,\ -1,\ i,\ -i                    \tag{1}
   \]
   leaving at most \(g\) eigenvalues with multiplicity. Each deletion is allowed at most once, and the complex pair is kept or deleted together. If \(m_1=1\) the deletion of \(+1\) is unnecessary.

The proof of part 2 uses a small list of central words that can survive repeated differentiation between two infinite coincidences.

## 1. A graph for the second substitution

Write \(U_a(n)\) for the \(n\)-th output from a growing letter. Long words in the support can be covered by intervals of concatenations of these \(g\) words separated by bounded gaps. More precisely, use higher outputs of the class and discard the bounded initial and final gaps. For fixed \(n\) every factor of the support appears in such concatenations since it has positive limiting probability.

Here the growing words and the joins used can be taken inside the support. For a direct justification, any fixed finite subword of an output of a class letter occurs inside the outputs of all sufficiently high iterates of every class letter by primitivity. At a fixed such level these occurrences have positive lower density in the iterates, by the bounded gaps. This gives the assertion, also for joins that occur inside an iterate. In this situation the support is minimal. Indeed any word of positive limiting probability occurs in a fixed iterate and then has bounded gaps throughout higher output words by the same argument. Initial and final gaps in this argument may also be bounded directly by the bounded-gap proof for the presentation, or by embedding each iterate between two further growing letters using primitivity.

Choose \(n\) large. Both the phase at either end of \(U_a(n)\) and all the keys in it are determined by that word. At each site there is enough context on at least one side, by [two-sided recovery](cycle_rank.md#1-edges-vertices-and-laws). A gap word with a given entering phase also determines its edge path. For an edge path write \([u]\) for its vector of key counts, specifying the phase when needed.

Whenever a finite graph of blocks with specified paths covers the factors in this way, \(V\) is contained in the span of the vectors of its cycles. In fact, let a rational weight vanish on those vectors. Total weights on walks of the finite graph are bounded since one can remove closed walks. At two partial end blocks the extra cost is bounded for fixed \(n\). The weight therefore vanishes on \(V\) by [the bounded-sum lemma](cycle_rank.md#5-testing-the-dimension-by-bounded-sums). Duality proves the containment.

With no bounded outputs there are just \(g\) block vectors. With a single bounded letter of nonempty output at this level, use vertices given by phases at block boundaries. Each long block is one edge. The short letter contributes at most one edge per vertex, since it has a fixed output and the phases update deterministically. An empty word needs no edge. The graph can be taken connected since the blocks occur inside iterates of a primitive class and any finite collection of internal joins reappears in one iterate. At \(v\) vertices there are at most \(g+v\) edges, giving cycle dimension at most \(g+1\). This proves part 1.

For general gaps take instead a graph with two formal endpoints per long block, the growing edges from start to end and one edge from the end of \(a\) to the start of \(b\) for each occurring join with gap word \(u\), including the empty word. Choose an unbounded subsequence of \(n\) on which the finite list of joins is constant and the growing words converge at both ends to half-infinite rays. For every join we obtain a bilateral row in \(Y_0\)
\[
                             L_a\,u\,R_b,                           \tag{2}
\]
where \(L_a\) is the limiting left ray from the end of block \(a\) and \(R_b\) the right ray from the start of block \(b\). For sufficiently large \(n\) on the subsequence the gap vectors coincide with those of (2).

Project the cycle space of this graph onto the \(g\) growing edge coordinates. Its kernel consists of balanced chains of gaps alone. These are spanned by alternating circuits in the bipartite graph of joins, with the two signs alternating around a circuit. For example, clear denominators, reverse the edges with negative coefficient and trace directed cycles. Thus \(V\) is contained in a sum of a space of dimension at most \(g\) and the span of the signed gap vectors of circuits of (2).

## 2. Tightening the joins

From here \(s=1\). A circuit gives an even cyclic list of bilateral rows with successive pairs sharing alternately a left ray and a right ray. Each row is read from its left matching cut to its right matching cut. Sum the path vectors with alternating signs. Allow signed paths, negating the vector in the reverse direction if the left cut lies to the right of the right cut.

Moving a shared cut within its coincidence does not change this sum. The common digits have common keys by using the side on which the rays agree. There is only one possible relative alignment on either shared ray for two given shift orbits. A second alignment would force an eventually periodic ray, contradicting [bounded powers](macro_repeats.md).

If consecutive rows lie on the same shift orbit, align them by their common ray. They agree everywhere. Move the two cuts on their other sides out along those common tails to one matching cut, possible by going sufficiently far. The two paths cancel. The neighboring rows now match on that side and the pair can be deleted. A final two-row circuit of identical orbits gives zero by uniqueness of alignment. Repeat until all adjacent orbits differ.

For every remaining match on the left choose the cut just before the first difference. For a right match choose the cut just after the final difference. Under one integration the left cut moves to **one letter after** the corresponding run start. Indeed the first two differing parent digits 1 and 2 give the same initial color but the next child digits disagree. The right cut moves to **one letter before** its run start by the reversed argument. Here the shared phase at the cut comes from the matched side. The same reasoning works for signed paths.

Differentiate the rows repeatedly. The pairs still give distinct orbits sharing the required side, by the invertibility on shift orbits in [§1 of the cycle calculation](cycle_rank.md#1-edges-vertices-and-laws). The tightened cuts transform exactly by the preceding rule on reintegration. If \(h_n\) is the signed circuit vector after \(n\) differentiations, then
\[
                              h_n=M h_{n+1}.                       \tag{3}
\]
Indeed the two single letters removed from each expanded path cancel across its two matches. Their keys agree using the enlarged common rays. The identity for signed paths follows by subtraction at the two endpoints.

Let \(l\) be a signed distance between the tightened cuts in a single row. On integration the distance becomes the signed digit sum along that path minus two. If \(l\le0\) the result is at most \(l-2\). Thus sufficiently far back every distance is positive, since otherwise a fixed original distance would have to be arbitrarily negative. At \(l\ge9\) the new length is at least \(l+1\) by the absence of triples. This too is impossible arbitrarily far back. We need only lengths 1 through 8.

## 3. The persistent central words

For each row at these high levels, call the word between its cuts the central word. Its update is integration starting with the left cut color, followed by deletion of one site at either end. The central words at all sufficiently high ancestor levels are on recurrent transitions of this finite graph. Indeed an infinite backward path in a finite graph eventually stays in a single strongly connected component, since the component graph is acyclic.

The complete recurrent list, with the colors used on departure in the same order as the words, is
\[
\begin{array}{c|c}
 \text{successive words, cyclically}&\text{colors}\\\hline
 122,\ 221&11\\
 212&2\\
 1122,\ 1221&22\\
 2211,\ 1221&11\\
 11221,\ 12211&22\\
 11212,\ 21121,\ 21211,\ 12112&1212
\end{array}                                                        \tag{4}
\]
The two cycles meeting at \(1221\) may be concatenated there. [The exact check](rank_tests.py) tries both colors on every binary word of length at most eight without triples and retains each transition whose target can reach its source. There are 12 words and 13 transitions.

The left and right phases at the two cuts are determined by their respective color itineraries. In detail, on integration the two maps on phases at tightened cuts are
\[
       F_L(i\psi)=\psi g_i,\qquad F_R(i\psi)=\psi g_{\bar i}^{-1}.
\]
At each endpoint there are infinitely many ancestors under this deterministic map on lists in a finite set. Thus its trajectory is periodic. One can see this by repeating a phase among the ancestors and applying the map forwards. The maps are injective on their periodic points. The forward sequence of first colors specifies the phase uniquely, since inverting either step with the first color specified adds a symbol to a known prefix. The infinite sequence of colors in the ancestor direction fixes that forward sequence too, by periodicity. Conversely any specified periodic itinerary defines formal phases by this inverse-prefix construction, without needing a prior occurrence in the support.

For a row of even central length the two color itineraries agree. For odd length they are complements. Neighboring rows have the same itinerary at their common end. Consequently a circuit uses at most one pair of complementary itineraries. We now treat the possibilities in (4).

**Neither constant nor alternating.** Only the two cycles through \(1221\) can occur. A color change marks \(1221\) at the change, and the intervening choices are then determined. Equivalently the other words \(1122,2211\) lie between two equal colors in integration order, and the change fixes which every-other site is \(1221\). Thus the same itinerary gives just one path on each row and the signed sum vanishes.

**Alternating.** Only the last line of (4) remains. For each of the two starting colors there are two paths with the same endpoints. Their differences span a space on which \(M^2=-I\). Indeed the two differences can be written, with the left phases prescribed by the itineraries, as
\[
          [11212]-[21211],\qquad [21121]-[12112].
\]
The first maps to the second, the second to the negative of the first. The removed flanks are identical within each difference, by the endpoint formulas. Thus this space costs at most the simple pair \(i,-i\).

**Constant.** Write \(L_i,D_i\) for phases with constant itinerary \(i\) under \(F_L,F_R\), respectively. Set
\[
 a=[122]_{L_1},\qquad a'=[221]_{L_1},\qquad e=[212]_{L_2},
 \qquad l=[1]_{L_2},\qquad d=[1]_{D_2}.
\]
The subscript is the entering phase. One has \(L_2g_1=L_1\) and \(D_2g_1=D_1\). For example \(L_2=\sigma L_2\,g_2\), so \(\sigma(L_2g_1)=\sigma L_2\,g_2=L_2\), proving the first identity by uniqueness. The second follows in the same way from \(\sigma D_2=D_2g_1\).

The following table gives all possible vectors. Each transition in a periodic line of (4) carries the corresponding endpoint phases. This can also be checked by starting at the indicated \(L_i\) and updating through the word. Its exit transforms by \(F_R\) along that cycle with the indicated first color, so uniqueness gives \(D_j\).

| Start | End | Words | Vectors |
|---|---|---|---|
| \(L_1\) | \(D_2\) | \(122,221\) | \(a,a'\) |
| \(L_1\) | \(D_1\) | \(1221,2211\) | \(a+d,a'+d\) |
| \(L_2\) | \(D_2\) | \(1122,1221\) | \(l+a,l+a'\) |
| \(L_2\) | \(D_1\) | \(11221,12211,212\) | \(l+a+d,l+a'+d,e\) |

These identities hold in the formal vector space on all keys, so an unused auxiliary path creates no assumption of occurrence. In a balanced chain the \(l\) and \(d\) parts at shared ends cancel after writing \(e\) as \(l+(a+a')/2+d\) plus its residual. The common \((a+a')/2\) cancels too. Only the following two differences remain
\[
                    a-a',\qquad e-l-(a+a')/2-d .
\]
The first maps to its negative, and the second to itself, directly by (4) and flank cancellation. If \(212\) is absent the second is unnecessary. If present at these levels it gives \(B=1^\infty\) at the middle digit. Indeed its phase \(L_2g_2\) starts in 1 and is fixed by the list shift since \(\sigma(L_2g_2)=(\sigma L_2)g_2^2=L_2g_2\). This forces \(m_1=2\) by [the loop argument](cycle_rank.md#3-reversal-and-the-two-possible-loop-counts).

## 4. Passing to the spectrum

Let \(E\) be the formal space spanned by the four displayed differences from the alternating and constant cases, omitting the \(+1\) difference when \(m_1=1\). The identities above make it invariant with at most the simple eigenvalues (1). By (3) every original circuit vector lies in \(E\), since this holds sufficiently far back and \(M\) acts on formal keys by the same child rule. Section 1 now gives \(V\subseteq F+E\) for some space \(F\) of dimension at most \(g\). The intersection \(V\cap E\) is invariant and has codimension at most \(g\) in \(V\). Taking the spectrum on the quotient proves part 2.

## 5. With one bounded letter there is no extra dimension

There is a useful strengthening of part 1 of the proposition. **For any cycle length \(s\), if at most one bounded letter is accessible, then \(b\le g\).** The issue is whether the extra cycle allowed by the small graph in §1 can really contribute.

First note a property of the *formal* join graph with two endpoints per growing block. The image of every cycle with all growing coordinates zero stays bounded under \(M^{sn}\), \(n\ge0\). To see this for any \(s\), use the limiting rows (2) at level 0, and tighten the cuts as in §2. The same proof differentiates through the successive supports, then returns to level 0. The signed vectors are now regarded in the formal space of all keys and \(M\) always acts by the same formula. Once the central lengths are between 1 and 8 in the remote ancestry, the words and colors again follow (4). The finite set of phases to use at the tightened cuts is the union over the supports. Thus §3 puts the circuit vector in the same formal space \(E\) of dimension at most four, including the \(+1\) difference if necessary. Since \(M^4\) is the identity there, this proves the boundedness. In particular it holds for the gap vectors of the join graph at every sufficiently large chosen level, since those vectors agree with the limiting ones by §1. This argument does not require that the whole formal space occur in any one support.

Use a level on that subsequence where the sole short output, if nonempty, is \(u\). Form the small graph on phases again, with one edge per growing block and one per actually used transition by \(u\), including intermediate phases inside gaps consisting of several such blocks. For \(v\) vertices there are at most \(g+v\) edges. The formal join graph maps into this graph by sending each join to its short path. All cycles keep their key-count vectors under this map. The image of the formal cycles in key-count space contains \(V\), by §1.

If \(b>g\), the small graph must have cycle dimension exactly \(g+1\), every vertex must have one outgoing short edge, and the formal cycles must map **onto its entire cycle space**. Indeed the dimension of the latter is at most \(g+1\) by connectedness, and the further map to key counts already has image of dimension at least \(b\) on the indicated subspace. Follow short edges alone to get a nonempty directed cycle. Any formal preimage has zero growing coordinates, because each growing block has its own edge and no join uses such an edge. The key vector of this directed short cycle therefore has bounded iterates.

This is impossible. The vector is nonnegative and nonzero. Every key grows except possibly \(B=1^\infty\), since a first child eventually starts in 2 unless the entire list consists of 1's. The single edge \(B\) goes from phase \(B\) to \(A=2^\infty\), so no nonzero vector on this edge alone is a cycle. This proves the strengthening.

The [reversal calculation](reversal_rank.md) uses this bound also in the case of two supports.
