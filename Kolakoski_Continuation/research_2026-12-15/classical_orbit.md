# Recognizing the classical orbit inside the full Kolakoski shift

16 December 2026 · Proposed proof for review

Write \(X\) for the space of all two-sided smooth rows on \(1,2\), \(H\) for shift, \(J\) for complementation, and \(W=221121\ldots\) for the two-start fixed word. Set
\[
                    \omega=W^R\,1\,W ,
\]
with the isolated central 1 at index zero. This is the classical bilateral row, using the convention in [Mitchell–Walton–Whittaker](https://arxiv.org/abs/2611.06878v2). We distinguish two of the orbits in \(X\) without referring to their digits.

**Theorem.** An orbit in \(X\) has at least two distinct partner orbits agreeing with it on both tails at relative shifts differing by two in absolute value if and only if it is the orbit of \(\omega\) or \(J\omega\).

The two partners may use different alignments. More explicitly, for each of them there must be integers \(p,q\) with \(|p-q|=2\) such that it agrees with the specified row at displacement \(p\) far enough to the left and at displacement \(q\) far enough to the right.

Indeed [the common-tail classification](tails.md) gives exactly two triples with this lag. In each triple only the row with the short center has two such partners. The first has center \(212\) between the reversed and forward copies of \(Q=W[1:]\), so it is \(\omega\). The other is its complement, by integrating with opposite orientation.

A shift-commuting homeomorphism preserves the alignments of matching tails, since both it and its inverse have a finite window rule. Thus it must permute this pair of orbits. The [full automorphism theorem](symmetry.md) determines the map even on the rest of \(X\), without any hypothesis concerning the language of \(\omega\).

## All the one-sided triples

The one-sided part of [the proof](tails.md#1-one-common-tail) gives more information. Every left-asymptotic class with three distinct orbits eventually differentiates to the classical triple
\[
                   Z_r=Q^R u_r Q,\qquad
        u_0=212,\quad u_1=11221,\quad u_2=12211.                    \tag{1}
\]
Here the center starts at zero in each row. The same assertion holds on the right, by reversal.

We can label all the triples explicitly. At a marked cut in a bilateral row, integrate and retain the start of the run immediately to the right of the cut. For a list of colors \(\theta=(i_1,\ldots,i_n)\), repeat \(n\) times with these successive first colors at the retained cut. Use the final cut as origin. Write \(Z_r(\theta)\) for this operation on (1) marked at the start of \(u_r\).

* At level zero there is one triple. At each level \(n\ge1\), the left triples are indexed by all lists \(\theta\) of length \(n\) starting with 1. Their three orbits are represented by \(Z_r(\theta)\), \(0\le r\le2\).
* Right triples at that level use lists \(\eta\) starting with 2 and are marked at the **end** of each original center. With \(g_u\) the update of the color list on reading \(u\), the member \(Z_r(\theta)\) belongs to the right triple indexed by \(\eta=\theta g_{u_r}\). Thus the orbits in left triples are precisely the orbits in right triples, although in general the assignments differ.

To justify the labels, observe first that each orbit has exactly two preimages under differentiation on orbits. Integrate in the two possible orientations. They are complementary and cannot be translates since that would imply periodicity. A choice of marked cut gives a well-defined indexing of the two. The three roots in (1) integrate with color 2 at their left cuts back to the same three orbits, with the last two interchanged. The other orientation gives three new orbits. They are distinct from the first three by the same two-preimage observation, since the three roots permute under differentiation. Therefore every orbit obtained by starting with the other orientation first returns to the three roots after exactly \(n\) differentiations. At fixed \(n\) the representatives for distinct \((r,\theta)\) with \(\theta_1=1\) give different orbits, again by the two-preimage rule. The left rays agree at the specified alignment because the colors are common. This accounts for every left triple by differentiating to the first return and then integrating back, using the common orientation on the left at each step. For the right triples each initial center has odd length, so color 1 at its start gives color 2 at its end. The update formula at the right cut is exactly the decoder definition. It is bijective on lists, completing the description.

At every level each orbit is thus an edge in a bipartite graph on left triples and right triples. It is essential to keep all three edges even when some have the same endpoints. The graph is intrinsic to \(X\) by its two tail relations.

## Individual left branching rays

Call a left-infinite ray branching if both choices of next digit occur in rows of \(X\). Read it outwards from the cut, starting with the last common digit. The space of such rays is parametrized bijectively and continuously by all infinite binary lists \(i_1,i_2,\ldots\). If \(P\) denotes the outward ray, the rule is
\[
              P(i_1,i_2,\ldots)=i_1\,I_{\bar i_1}P(i_2,i_3,\ldots).
\]
Indeed take two extensions disagreeing at the cut. Differentiating the maximal left agreement gives the indicated parent ray, since the first common child of the differing run lengths was the final common digit. Conversely, start with any actual branching pair, for example two of (1) differing at the first central site. Integrate successively with the first \(n\) prescribed colors in reverse order at the successive tightened cuts. The first \(n\) outward digits are determined by the prescription. A compactness limit realizes the prescribed ray, with both possible next digits. Reading the first digit and then the runs after it recovers the parent ray. This proves uniqueness and continuity in both directions.

An itinerary eventually equal to 2 gives the earliest split of a triple. An itinerary eventually equal to 1 gives the later split. For the constant tails this follows from (1), where the two cuts have successive colors 2 and 1 at every ancestral stage. For their finite continuations, integration at either split is possible with either color and preserves the order and distinctness of the cuts. Conversely every triple comes from (1), so these exhaust the possibilities. In particular an individual left ray has at most three complete extensions to a two-sided smooth row. An itinerary not eventually constant gives exactly two extensions in a two-orbit left class. The same results hold for right rays by reversal.
