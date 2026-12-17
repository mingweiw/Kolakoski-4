# Which shortest circles come from Euler circuits?

16 December 2026 · Proposed proof for review

The [circular construction](circular.md) assigns every smooth word its exact canonical frequency through a prescribed length \(n\). It traces an Euler circuit on the phase graph. At some lengths **other shortest circles exist**. Here we give a graph for all of them in the upper part of each size range. It has just \(2^h\) vertices, with \(D_h=2\cdot3^h\) the period being counted. Allowing a single additional kind of triple in an upper row changes one matrix by rank one.

Let \(b_j,B_j\) be the least and greatest lengths of a padded \(j\)-fold integration of the empty word. Take
\[
                   h\ge1,\qquad B_{h-1}+2\le n\le b_h+1 .          \tag{1}
\]
We make no assumption that this interval stays nonempty at arbitrarily large heights. Write \(T_h\) for the number of phase-graph tours and \(C(n)\) for the number of all shortest exact circles, counting up to rotation. We distinguish the two letters and the direction of reading.

## 1. Constructing the graph

A vertex \(v=(a,\phi)\) gives a digit \(a\) and \(h-1\) entering colors \(\phi\), top first. Passing the digit through the decoders changes the list to \(g_a\phi\). Let
\[
 S(v)=(a,g_a\phi),\qquad D(v)=(3-a,g_a\phi).
\]
These permutations specify whether the next digit stays or changes. Here \(D\) denotes an arrow.

Calculate \(\ell(v)\) by padded integration from \(a\) for \(h-1\) steps with the supplied colors at the **literal image of the original cut**. Add two to the resulting length. Specifically, with the current cut \(i\) in a word \(w\), flip the supplied color if \(i\) is odd to get the starting color of the integration. The next cut is \(1+\sum_{j<i} w_j\), starting at zero. Call \(v\) protected if \(\ell(v)\le n\). Let \(f\) be the number of unprotected vertices.

Form a directed graph with these outgoing arrows at \(v\).

* Give \(D(v)\) one arrow if \(v\) is protected, two identical arrows otherwise.
* Give one special arrow to \(S(v)\) if \(S(v)\) is unprotected, and to \(D(S(v))\) otherwise. The latter arrow records two steps, a stay followed by a forced change.

A special arrow remains distinguishable from an ordinary arrow even when their endpoints agree, as can happen at height one. Use all multiplicities in the out-Laplacian \(L\), the diagonal of outdegrees minus adjacency.

**Theorem.** In range (1) every shortest exact circle is obtained by an Euler circuit of this graph, expanding the special arrows as indicated and then performing the remaining \(h-1\) run integrations. This is a bijection up to rotation if permutations of identical ordinary arrows are ignored. For any vertex \(z\),
\[
  \boxed{\qquad C(n)=\det L_{\widehat z,\widehat z},\qquad
                   T_h\le C(n)\le 2^f T_h .\qquad}                \tag{2}
\]
In particular all shortest circles arise from the original phase graph when \(f=0\). The number \(f\) is also the number of padded singleton integrations through \(h-1\) steps with length greater than \(n-2\), counting orientations. The adjustments at the cut give a bijection of the color choices, since each adjustment uses only earlier choices.

## 2. What the lower rows determine

Take a finite top word \(u\) with at least two letters, prescribe colors at one of its cuts and integrate \(j\) times using only compulsory guards. These are the shortest inverses from the [cut argument](coverage.md). At either exposed end a 1 requires one site of an adjacent run, while a 2 requires no such site. After deleting the two ends of the new interval, what remains is exactly a padded integration of the **interior** of \(u\). Either kind of end leaves one copy of the corresponding color inside. The observation includes empty interior.

It follows that for any three letters with the same middle digit and colors at the cut just before it, the shortest raw length after \(h-1\) steps is precisely \(\ell(v)\), independent of both neighbors. The whole interior follows the prescribed integrations of the central digit. At each level the position of its cut in that interior obeys the update in §1. This assertion holds for a triple of identical letters as well. If additional guards are used, the shortest lift is contained in the result. The same containment holds for the shortest lift of a subinterval, since any new necessary guard at the subinterval's edge is supplied by an adjacent run or an existing guard. This last fact follows one integration at a time.

Suppose a shortest exact circle is given. Its periodic extension has smooth windows of all lengths up to \(n\). It admits \(h-1\) cyclic readings of complete runs with lengths in \(1,2\). Indeed at the first row \(j\le h-2\) to have a triple, lift the triple by \(j\) shortest inverses. This gives a forbidden raw factor. Its length is at most \(B_{j+1}+2\), since the interior is a padded expansion of a singleton and a singleton fits inside \(12\) or \(21\). Padded integration of a subinterval stays inside padded integration of the containing interval, with appropriately chosen orientation. Thus the forbidden factor has length at most \(n\). A constant row is excluded by the same argument. At \(h=1\) there is no preliminary differentiation.

Read the digit and \(h-1\) entering colors at each site of the resulting top circle. Each state \(v\) has exactly one outgoing stay and two outgoing changes. In fact the shortest lifts of \(aa\) and \(a(3-a)\) both have length at most \(B_{h-1}+2\), since their interiors begin empty. Their heights are \(h\), with terminal digit 2 and empty terminal respectively. Their counts \(D_h p\) are one and two. As in the [circular counting proof](circular.md), each occurrence corresponds to the pair with the specified colors. At this stage we need only the lower \(h-1\) valid integrations. The pair \(aa\) is counted even if it occurs in a longer constant stretch of the top row.

Both \(S,D\) are bijective, so there is also one incoming stay and two incoming changes at each vertex. At a protected vertex there cannot be two successive stays through it, by lifting the resulting triple. Of its three visits, one therefore has a change followed by a stay, one a stay followed by a change, and one two changes.

### Sufficiency of these tests

Conversely take a closed walk with these stay and change counts and no successive stays through any protected vertex. Its indicated \(h-1\) integrations are cyclic since the colors are restored. There are three copies of every \(h-1\) edge, so the length is \(D_h\) and all shorter edge counts are obtained by projection. This already gives the required counts for smooth words terminating by height \(h-1\).

For a smooth word of height \(h\) and length at most \(n\), take \(h-1\) derivatives. The top word has height one. The possibilities are an unequal pair, an equal pair with zero, one or two opposite guards, or \(bab\) with \(b=3-a\). All top occurrences counted here have prescribed lower phases. On any specified chain they can be transported between neighboring sites by the phase permutations or their inverses.

The pairs have the counts just imposed. When three consecutive letters of a top word are required, its middle vertex is protected by the containment argument, since its shortest lift fits in the raw word. Thus each permitted triple has exactly one occurrence with the specified colors by the three visit counts. For \(baab\) the two middle vertices are protected, so the one stay automatically has both required changes. These are exactly the prescribed counts for all the lifted words. As in Theorem 1 of the preceding paper, their probabilities exhaust the total. This proves sufficiency without requiring the entire top circle to pass another derivative.

## 3. The contraction and the count

A stay landing at a protected vertex \(v\) must be followed by an ordinary change to \(D(v)\). Replace those two steps by the special arrow, bypassing \(v\). There is precisely one incoming stay at every vertex, so the operation removes exactly one outgoing change at each protected vertex. These contractions are disjoint. They are reversed uniquely by expanding the special arrows. The uncontracted walk can be recovered from the raw circle by the first \(h-1\) cyclic readings of complete runs. This proves the asserted correspondence.

The graph is balanced. When all vertices are protected it is the original phase graph on \(h\) bits, since the two choices from the current first color give runs of length one or two. Relaxing protection replaces an arrow by a two-edge path, so the graph stays strongly connected. The [last-exit counting formula](circle_entropy.md) for distinguishable arrows multiplies a Laplacian cofactor by \(\prod_v(\deg^+(v)-1)!\). Every factor 2 for a vertex of degree three is exactly canceled on forgetting the labels of its two identical ordinary arrows. No periodicity correction is needed because the resulting raw circle has least period \(D_h\). This proves the cofactor formula.

To relax the protection of \(w\), put \(u=S^{-1}(w)\), \(d=D(w)\). Replace \(u\to d\) by \(u\to w\to d\). The Laplacian changes by
\[
                         (e_w-e_u)(e_w-e_d)^{\mathsf T}.
\]
Let \(Lz=e_w-e_u\) for the old Laplacian, fixing one entry to zero. Balance implies the omitted equation as well. The matrix determinant lemma applied to the cofactor gives the divisor-to-dividend ratio in the order new over old as
\[
                            1+z(w)-z(d).
\]
If \(w=u\) the ratio is one. Otherwise the maximum principle puts a maximum at \(w\) and a minimum at \(u\), since at all other vertices \(z\) is an average of its successor values and the graph is strongly connected. The sum of all outgoing differences at \(w\) equals one. One of these differences is \(z(w)-z(d)\) since \(w\) still has its ordinary change. The ratio thus lies in \([1,2]\). This proves (2) and allows the exact count at intermediate sets of protected vertices.

## 4. Comparison with the word graph

For instance at \(h=5,\ n=25\) four vertices are unprotected. The phase tours give 231,211,008 circles. There are **1,220,902,912** shortest exact circles in all. At \(h=4,\ n=16\) all 9,216 shortest circles arise from phase tours.

[The small graph program](circle_graph.py) computes the mask and cofactor. [The independent word graph calculation](count_circles.py) first constructs one exact sample and counts its length-\(n\) windows, then uses only that window graph. The [tables](data/circles.csv) include the first and last length in each tested period range, also when (1) fails at the first length. In that case only the word graph is being used for the full count.
