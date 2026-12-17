# Automorphisms of the full Kolakoski shift

16 December 2026 · Proposed proof for review

The [stabilized theorem](stabilized.md) proves the same conclusion for **every positive power** of the shift. It supplies a second proof here via signed alternating cycles and two permutation tests.

Let \(X\) consist of all two-sided rows over \(1,2\) whose successive run-length derivatives are defined at every depth over the same alphabet. Let \(H\) shift a row by one site, with \((Hx)_i=x_{i+1}\), and let \(J\) interchange 1 and 2.

**Theorem.** Every shift-commuting homeomorphism of \(X\) is a translation, possibly followed by complementation. In particular
\[
              \boxed{\ \operatorname{Aut}(X,H)
                   =\{H^a J^\epsilon:a\in\mathbb Z,\ \epsilon=0,1\}
                   \ \cong\ \mathbb Z\times C_2 .\ }                 \tag{1}
\]
This concerns the **full** Kolakoski shift as in [Mitchell, Walton and Whittaker, arXiv:2611.06878v2](https://arxiv.org/abs/2611.06878v2). No orbit is assumed dense. In particular we do not assume that the classical sequence contains every smooth word. We make no priority claim.

Here is the strategy. The triples of orbits that agree on one tail form a family of finite bipartite graphs. A local rule preserves a distinguished matching at all high levels. After contracting that matching the directed graphs have only eight automorphisms per component. Displacements around closed walks reduce the possibilities to two. A single component at a sufficiently high level sees every pattern needed to determine the local rule.

## 1. The graphs of triples

We use only the one-sided part of [the common-tail theorem](tails.md#1-one-common-tail) and [the explicit indexing](classical_orbit.md#all-the-one-sided-triples). For convenience, put
\[
      u_0=212,\qquad u_1=11221,\qquad u_2=12211,\qquad Q=W[1:],
      \qquad W=221121\ldots .
\]
At level \(n\ge1\) the left vertices are the lists \(\theta\in\{1,2\}^n\) starting in 1, and the right vertices the lists starting in 2. Each vertex represents three distinct shift orbits with matching left, respectively right, tails. All such triples are accounted for by these levels and the single triple at level zero. Each orbit is one edge. The three edges from \(\theta\) have targets
\[
                              \theta g_{u_r},\quad r=0,1,2,         \tag{2}
\]
in text order for the run-decoding permutations \(g_u\). They are the \(n\)-fold integrations \(Z_r(\theta)\) of \(Q^R u_r Q\), marking the cut immediately before \(u_r\) and giving it the successive first colors \(\theta\). At the other end of the integrated center one has the colors (2). Retaining the propagated cut as origin aligns the three members on the left. For alignment on the right use the propagated end of the center as origin.

A homeomorphism \(\Phi\) commuting with \(H\) has a finite window rule, by continuity of the digit at the origin and compactness. Take a common radius \(R\) for it and its inverse. It preserves left and right matching of orbits and induces an isomorphism of the disjoint union of the bipartite graphs, preserving the two sides. No commutation with run differentiation is being assumed.

### A distinguished matching

At a left vertex, the edge with \(r=0\) is the one that splits first from the other two as the common left ray ends. At level zero this follows from the three centers. The first split and the later split of the pair \(r=1,2\) move on each integration to one site after their respective run starts. Their order is preserved. The analogous statement at a right vertex follows by reversing the rows.

The distance between the two splits tends uniformly to infinity with \(n\). On the left the intervening single digit at the root is 1. At the first step with orientation 1 the intervening word becomes the single digit 2. At each step the length changes to the sum over the intervening word. More precisely, delete the first letter of the integrated intervening word and append one child from the next run. From the single 2 this gives a pair of unlike digits and then length three. Once length is at least three, the gain at length \(l\) is at least \(\lfloor l/3\rfloor\). This is uniform. By reversal the same holds on the right, where the initial end color 2 gives first color 1 when going out to the left.

For a pair aligned on the left, \(\Phi\) changes the first differing index by at most \(R\), by using the rule in each direction. Differences between those indices within a triple are independent of the common shift. Consequently at every sufficiently high level the \(r=0\) edges must map to distinguished edges.

Contract these edges, retaining the direction from left to right on the other two. The directed graph on the left lists has its two outgoing arrows given by
\[
            P_1=g_{u_1}g_{u_0}^{-1},\qquad
            P_2=g_{u_2}g_{u_0}^{-1}.                              \tag{3}
\]
For now these are just labels we can use to describe the graph. Its isomorphisms are initially allowed to interchange the two arrows at any vertex.

## 2. Phase group facts

We recall the few group facts needed, to separate the argument from the more general [closed group calculation](phase_group.md). For a list \(i\psi\), the first digit is the first integration color. The permutations are given at every finite depth by
\[
          (i\psi)g_a=\bar i\,(\psi g_i^a),\qquad
          Y=(g_1,g_2),\qquad g_a=Y^a F ,
\]
where \(F\) flips just the first bit. A pair denotes the two sections of a root-fixing action. Thus \(Y=g_2g_1^{-1}\), \(F=Y^{-1}g_1\). Write \(K_j\) for the group they generate on depth \(j\). It is a finite 2-group, since the full binary tree group is one by recursion. Every section belongs to the appropriate smaller group.

The two flips at the first and second places of a list act as translations on the first two bits. They are independent on the generators \(g_1,g_2\), giving \((1,1),(1,0)\). Any two elements with independent images in these two bits generate \(K_j\) for \(j\ge2\). Indeed a proper subgroup would lie in a subgroup of index two, by the elementary maximal-subgroup property for finite 2-groups. Every homomorphism to \(C_2\) is a linear combination of those two flips since the group has two generators.

The root stabilizer contains \(Y\) and \(FYF\), so projects onto the whole smaller group on either subtree. Iteration shows that the stabilizer of any prescribed prefix projects onto the whole group of the remaining depth at that prefix. It also proves level transitivity. At depth three \(K_3\) has order eight and acts regularly. For example a root-fixing pair at this depth comes from the generators \(Y,FYF\) of the root stabilizer, acting as two commuting involutions there, and transitivity gives equality. The generation follows by moving all \(F\)'s past the powers of \(Y\).

Here is a useful explicit action in a single subtree. Put \(Z=FYF\) and
\[
        h=(Y Z^{-1}Y)^2=(1,y),\qquad y=(Y^3 F)^2 .                 \tag{4}
\]
Indeed the first section before squaring is \(g_1g_2^{-1}g_1=F\), the second \(g_2g_1^{-1}g_2=Y^3F\). Conjugating by \(F\) exchanges the sections.

For a signed word \(g\) in the generators let \(A(g)\) be its signed digit sum and \(B(g)\) its alternating sum, using the alternating product rule of [the group calculation](phase_group.md#1-conventions-and-coordinates). At the first two places the flips are the length parity \(e(g)\) and \(A(g)\bmod 2\). With subscripts for sections in input colors 1 and 2, respectively, the relations are
\[
    2A(g_1^{\rm sec})=3A(g)-B(g),\qquad
    2A(g_2^{\rm sec})=3A(g)+B(g),\qquad
    B(g_1^{\rm sec})+B(g_2^{\rm sec})=3(A(g)\bmod 2).               \tag{5}
\]
For positive words the section words are the two integrations, so these follow by addition and subtraction. For signed words the concatenation rule gives them as well. Equivalently use inversion of a section at the output bit for the inverse action. They imply that the action to depth \(2l\) determines \(A\bmod 2^l\). In fact adding the first-color formulas for the two sections gives
\[
     9A(g)=2\left(A(g_{11}^{\rm sec})+A(g_{21}^{\rm sec})\right)
                         +3(A(g)\bmod2),
\]
so induction applies. Here and below the sum of a prescribed **word** may be used exactly; congruence suffices when only a finite action is specified.

For \(Y\) we have \(A=B=1\) and \(e=0\), and for \(F\) both sums are zero. Thus \(y\) in (4) has \(e=0,A=6,B=0\). It fixes the first two bits and flips the third at every input, since the two immediate sections have \(A=9\).

### Permutations commuting with the full finite group

For \(j\ge3\) the centralizer of \(K_j\) on its \(2^j\) lists has order eight. There are at least eight commuting permutations. Apply the same element of the centralizer of the regular action of \(K_3\) to the **last three bits** above each prefix of length \(j-3\). This commutes because every three-bit section belongs to \(K_3\). On the other hand a permutation centralizing a transitive group is determined by the image of any one point, and that image is fixed by the stabilizer of the point. If a candidate image differs earlier than the final three bits, take the common prefix. In its subtree apply (4) or its exchanged version, keeping the original branch fixed while moving the other point. This is possible by the projection property. It leaves at most eight images, proving the claim. Denote the resulting group by \(D_j\).

## 3. Rigidity of the directed graphs

The arrows (3) fix the first three bits. For each prefix
\[
                             111,\ 112,\ 121,\ 122                 \tag{6}
\]
their sections have independent images in the first two bits of the remaining list. This is a direct computation through depth five. Both section actions flip the first bit and they differ on the second. Thus for \(n\ge3\) there are exactly four connected components, one above each prefix, strongly connected since the arrow permutations generate a transitive finite group there. Each has \(2^{n-3}\) vertices, counting just the left vertices before contraction. For \(n\ge5\) the two targets from any vertex are distinct. The first few smaller levels are finite and do not affect the argument. The component sizes show that at sufficiently high levels the bipartite isomorphism induced by \(\Phi\) preserves the level, even before identifying its matching.

**Graph lemma.** At \(n\ge6\) the automorphism group of each directed component, with arrow labels forgotten, is precisely \(D_{n-3}\) acting on the remaining bits. At \(n\ge10\) the four components are pairwise nonisomorphic.

Here are the finite bases. Details of how to reproduce them appear in §6. At levels 6, 7, 8 each of the four directed components has eight automorphisms. At levels 10, 11, 12 each of the six pairs of distinct components has zero isomorphisms.

For the first induction put \(D=D_{n-3}\) in the full automorphism group \(G\) of a component. It is exactly the subgroup preserving the two labels, by generation of \(K_{n-3}\). Suppose \(n\ge9\). An element normalizing \(D\) acts on the quotient by the \(D\)-orbits. The quotient, using just adjacency, is the component at level \(n-3\) with the same prefix, since the orbits vary the last three bits freely. By induction the quotient automorphism preserves both labels. Since the two quotient targets at each vertex are distinct, the original automorphism preserves both labels too. We have proved \(N_G(D)=D\).

It follows that \(D\) is a Sylow 2-subgroup of \(G\). Otherwise it would have strictly larger normalizer inside a 2-group containing it. This uses the standard normalizer property of finite \(p\)-groups, obtained by induction on passing to the quotient by the center when the center is already inside the subgroup. Every vertex stabilizer in \(G\) is itself a 2-group. Fixing a vertex leaves at most a swap on its two successors. After fixing these it leaves at most independent swaps on their successors, and so on. Strong connectivity exhausts the graph. Each such stabilizer is contained in a conjugate of \(D\), which acts freely. Hence every stabilizer is trivial. The group order divides the number of vertices, a power of two, so \(G=D\).

An isomorphism between distinct components would now carry the orbits of their full automorphism groups to one another and descend by three levels. This proves nonisomorphism for all \(n\ge10\) from the three stated base levels.

Thus at a sufficiently high level \(\Phi\) acts on each component by a permutation \(d\) commuting with both labeled arrows. It carries each orbit of \(Z_r(\theta)\) to the orbit of \(Z_r(d\theta)\), with all three indices \(r\) preserved. In this notation \(d\theta\) means the image of the vertex, and \((d\theta)P_j=d(\theta P_j)\).

## 4. Displacements of the two alignments

For each \(\theta\), all three representatives transform with the same shift \(t(\theta)\),
\[
              \Phi Z_r(\theta)=H^{t(\theta)} Z_r(d\theta).          \tag{7}
\]
Indeed the three source rows agree on their left tails at the given alignment. The same holds at their images before shifting, and an eventual periodic ray is impossible.

Let \(L_n(u,\theta)\) be the length of \(u\) after the \(n\) integrations. The two rows at the source and target of an arrow \(P_j\), \(j=1,2\), have their right tails aligned when shifted by the lengths of \(u_j\) at \(\theta\) and of \(u_0\) at \(\theta P_j\), respectively. Define their displacement difference
\[
      c(\theta,j)= L_n(u_j,\theta)-L_n(u_0,\theta P_j).
\]
By (7) and uniqueness of the right alignment,
\[
         c(d\theta,j)=c(\theta,j)+t(\theta)-t(\theta P_j).          \tag{8}
\]
Give a reversed arrow the negative of its forward displacement. The sum of displacements on every closed walk is unchanged by \(d\).

For a signed word \(w\) in \(P_1,P_2\), let \(w|_v\) be its section at the first \(n-1\) bits \(v\) of the starting vertex \(\theta\), expanding the expression in decoder words as in (3). The displacement sum along this walk equals
\[
                                  A(w|_v).                         \tag{9}
\]
Indeed on a positive word of digits the section at depth \(n-1\) reads the word after \(n-1\) integrations, whose digit sum gives the next length. Taking an inverse uses the negative length starting at the other endpoint. Concatenation gives (9) by the section rule.

We claim that \(d\theta\) agrees with \(\theta\) through depth \(n-1\). By the graph lemma they can differ only in the last three places. Suppose the first difference occurs in the third or second place from the end. On the common prefix choose a stabilizing element with section \(h^2=(1,y^2)\) from (4), exchanging the two subtrees if necessary so the original vertex is on the identity side. This choice can be made by a signed word in the two arrows **to depth \(n+5\)** on the same component. Indeed their sections at (6) generate the full finite group at every further depth, and the prefix projection property applies in that group.

It fixes both vertices at depth \(n\), since \(y^2\) fixes the first two bits. At their prefixes of length \(n-1\) the two sums in (9) are different modulo eight. On the identity side it is zero. On the other side it is \(A(y^2)=12\) for a difference at the penultimate bit, or 18 for a difference one place earlier, by (5) since \(B(y^2)=0\). The six available bits of section action determine the residues, so no equality of infinite group words is required. This contradicts (8) on the closed walk.

The only possibilities for \(d\) are now the identity and the flip of the last bit. That flip commutes with every arrow, and the arrows act transitively, so agreement with either possibility at one vertex suffices. Lengths never depend on the final color, so (8) also makes \(t\) constant on this component. Flipping the last color complements the whole row, leaving the marked cut unchanged. Hence for the entire component, with a single \(t\) and \(\epsilon\),
\[
                      \Phi Z_r(\theta)=H^t J^\epsilon Z_r(\theta).
                                                                         \tag{10}
\]
We have \(|t|\le R\) by comparing the first difference of the left-aligned rows \(r=0,1\) before and after (10). Complementation does not move that difference.

## 5. A single sufficiently high component suffices

For any \(k\ge1\) and \(n\ge k+3\), the rows of just one component with prefix (6) contain, collectively, **every length-\(k\) factor in \(X\)**. In fact just the rows with \(r=0\) suffice.

Take an occurrence in any bilateral smooth row and project it upwards through \(n-3\) run-length derivatives. At each step use all the runs meeting the window, including partially met end runs. If there are \(l\) such runs the window length was at least \(l+\lfloor l/3\rfloor-2\), since the word of run lengths has no triples. At \(l\ge9\) this is strictly greater than \(l\). Hence after \(n-3\) steps the covering word has length at most eight. A direct check shows that the row \(Z_0(\alpha)\) for each of the four three-color prefixes \(\alpha\) contains all 34 smooth words of length eight already within its first 159 sites starting at the mark. Thus it contains the covering word. The remaining \(n-3\) choices of color at the mark can prescribe **any** desired orientations at that occurrence, because transporting the colors to a fixed cut acts by a permutation. This copies the desired window in a member of the component.

Choose \(k=2R+1\) and \(n\) sufficiently large for (10) and this covering. Equation (10) holds also on all translates of the rows in question. Both rules have radius at most \(R\), and every allowed input to those rules occurs there. This proves their equality on the full \(X\). Conversely translations and complementation preserve \(X\) and act distinctly by aperiodicity. This proves (1).

Since reversal conjugates \(H\) to \(H^{-1}\), the same proof determines every homeomorphism conjugating the shift to its inverse, by composing (1) with reversal.

## 6. Finite checks

Run [the verifier](verify_symmetry.py) with the Python standard library.

~~~sh
python3 -B verify_symmetry.py --extended
~~~

It uses the decoder recursion for the three edges in (2) and independently compares the permutations against literal integrations. The component prefixes and the two section flips are checked on the actual permutations. The regular depth-three action is constructed and its eight commuting permutations checked directly on the directed graphs.

The base graph checks use an exhaustive directed isomorphism test. Give the vertices of two graphs a common initial color. Refine each color by the two multisets of predecessor and successor colors, using the same assignment of new colors on both graphs. A color multiplicity difference rules out an isomorphism. When refinement stops, a discrete coloring gives one candidate, checked on every edge. Otherwise select a vertex in a smallest nonsingleton color class of the first graph. Try every vertex of that color in the second graph, giving each proposed pair a fresh common color before refining again. This partitions all remaining isomorphisms without any assumption about labels. The largest base graphs have 512 vertices each. The infinite conclusion uses the normalizer and displacement arguments above.
