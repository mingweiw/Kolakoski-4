# When a continuous transfer for a local statistic must be local

16 December 2026 · Proposed proof for review

On the full bilateral smooth shift \((X,H)\), call a function **local** if it depends on finitely many coordinates. Write \(C_{\rm loc}(X,A)\) for the local functions with values in a group \(A\). For an additive statistic \(f\), a transfer is a solution \(u\) of
\[
                         f=u-u\circ H.                              \tag{1}
\]
It makes sums of the statistic telescope. The question here is whether allowing arbitrary continuous \(u\) can give more solutions than a finite-window search.

**Theorem 1.** For any local real or circle-valued statistic there is a finite test for (1) with a continuous transfer. If such a transfer exists, **every continuous transfer is local**. The same holds for \(H^{2^b}\), \(b\ge0\). For discrete abelian coefficients the finite test works for every positive power \(H^k\).

In the circle case use addition modulo 1. In fact the conclusion also applies to compact Hausdorff abelian groups. Nothing in the assertion gives the same rigidity for a merely measurable solution. The [alternating-sum question](mod8.md) for the canonical law uses that weaker notion.

**Theorem 2.** For each \(k\ge1\) the group
\[
     C(X,\mathbb Z)/\{u-u\circ H^k:u\in C(X,\mathbb Z)\}
\]
is free abelian of countably infinite rank. The successive groups in the construction below have ranks \(k\,2^h+1\), \(h\ge0\), with split injections. The construction also gives the positive cone as a union of images of explicit finite cones of integer edge weights. In particular, the classes of the two single-digit indicators for \(H\) generate a direct summand \(\mathbb Z^2\).

The main input for the continuous real case is **one triple of smooth rows** with common tails. A small determinant and a finite 2-group argument then test all heights at once.

## 1. A finite test on the phases

Use the graphs and marked partitions of [the flow calculation](phase_flows.md). For a power \(k\), work with
\[
     \widehat H(x,r)=(Hx,r+1),\qquad r\in\mathbb Z/k .
\]
Put \(\widehat f(x,0)=f(x)\) and \(\widehat f(x,r)=0\) for \(r\ne0\). A solution of \(f=u-u\circ H^k\) gives the transfer \(U(x,0)=u(x)\), \(U(x,r)=u(H^{k-r}x)\) for \(0<r<k\). Conversely sum the transfer equation over \(k\) steps at residue zero. The resulting correspondence also identifies the two quotient groups of local additive statistics. Indeed summing any statistic over those \(k\) steps is onto, and if the result has a local transfer, extension from residue zero by the transfer equation gives a local transfer for the statistic itself.

Choose \(h\) so the statistic is known on marked \(h\)-tiles with their residues. Its window radius suffices. The graph \(G_{h,k}\) has vertices \((v,r)\), and for each \(e=(a,v)\) one edge with each starting residue
\[
               (v,r)\longrightarrow(vg_a,r+L_e).
\]
Let \(w(e,r)\) sum the statistic over successive offsets using their actual residues. It is a finite calculation. The test is simply
\[
              w(e,r)=F(v,r)-F(vg_a,r+L_e)                           \tag{2}
\]
for a function on the vertices. Propagate \(F\) along a spanning tree, then check the remaining edges. Any solution gives a local transfer. At an interior mark subtract the sum up to the mark, excluding that mark, from the value at the starting vertex. The edge equation makes this agree across a cut. At the next graph, the new edge weights are the sums over child paths.

Conversely a local transfer implies (2) at **some** higher level. At a sufficiently high cut, its phase and residue determine the whole window used in the transfer, on both sides. Sum the equation across an edge. We next show that (2) then already holds at the chosen starting level.

## 2. Descent along a path with cancelling projection

Omit the added residue temporarily. In \(G_{h+1}\) there is the following path allowing backwards traversals. The label on each arrow is its seed.
\[
  \bar a\,v \ \xleftarrow{\ 1\ }\ a\,(v g_a^{-1})
     \ \xrightarrow{\ 2\ }\ \bar a\,(v g_a)
     \ \xleftarrow{\ 1\ }\ a\,v .
\]
After dropping the initial color, the middle edge gives two successive edges of digit \(a\). The other two cancel these in reverse traversal. The projection therefore cancels even as a formal path. Including residues by adding lengths forward and subtracting them backwards returns to the starting residue. In particular a potential for weights pulled up from below must have equal values at the two vertices over the same lower vertex. It descends, and each lower edge is the projection of a single edge of seed 1, so (2) follows. This proves the finite test with local transfers, for any abelian coefficients.

The graphs are connected. Start at height zero, where either label advances the residue by 1. The cancelling path connects the two vertices in every fiber, and every edge lifts after a possible switch within its starting fiber. The same construction gives an integer linear section for the projection on signed circulations. Choose one lift of each vertex and replace each lower edge by a path between the chosen lifts, using switches at its ends. The projected vector of counts of that path is the specified edge. This proves the section assertion on cycles.

For integer coefficients the quotient of edge weights by gradients on \(G_{h,k}\) is the integer dual of its circulation group. One can see this by setting all tree weights to zero and using the fundamental cycles on the other edges. Its rank is
\[
           k2^{h+1}-k2^h+1=k2^h+1.
\]
Every edge weight occurs by placing it at offset zero of that edge and using zero on the remaining offsets. The map to the next quotient is the dual of the split projection just proved. Taking the increasing union therefore gives a free abelian group with the indicated ranks. A positive class means one with a representative taking nonnegative values. Such representatives give nonnegative edge weights at a sufficient level and the offset-zero construction gives the converse. This proves Theorem 2.

For a discrete group, even without commutativity, the same cancelling path gives a finite test for cohomology of two local cocycles. For example, to solve
\[
          a(x)=u(x)b(x)u(Hx)^{-1},
\]
use products in text order over a tile in place of sums, and test this equation at the endpoints with those products. Backwards traversals use inverse products. At a sufficiently high level a continuous solution is local by compactness, and both projected products cancel along the switch. Descent and reconstruction are as above. For a finite group one can try every root value, then propagate and check. For an infinite group this reduces to a finite system of group equations without asserting algorithmic decidability in that group.

## 3. What a continuous transfer implies on three paths

Assume now \(k\) is a power of 2, including \(k=1\). Write \(S\) for the vertex set of \(G_{h,k}\). Let \(A,B\) be the two forward permutations of \(S\), acting in text order. They generate a 2-group. In fact the phase permutations act on a binary rooted tree of finite height, whose automorphism group is a 2-group. The kernel of the action on phases is contained in the additive group of translations modulo \(k\) at each phase.

Use the [classical triple](classical_orbit.md) with centers \(212,11221,12211\), between the same left tail and the same right tail. Integrate three times, each time beginning with color 1 at the start of the center. The center lengths before these integrations are respectively
\[
             (3,5,5),\qquad (5,7,7),\qquad (6,10,10).
\]
Thus all three exit colors agree at each step, so both tails remain common. We obtain the following centers and their count vectors.
\[
\begin{array}{c|c|rr}
      &\text{word}&\#_1&\#_2\\ \hline
 W_0&12212112        &4&4\\
 W_1&122112112122112 &8&7\\
 W_2&122112122122112 &7&8
\end{array}
\]
Integrate these three rows a further \(h\) times with any prescribed list \(v\) at the left cut of their centers. Take any initial residue \(r\). Write \(s=(v,r)\). For a word \(W\), let \(sW\) denote the vertex after following it, and \(w(W,s)\) its edge sum. Use inverse traversals with negative weights for formal inverses.

If there is a continuous transfer \(U\) for the statistic on the extended space, then there are functions \(F,G\) on \(S\) such that
\[
           w(W_i,s)=F(s)-G(sW_i),\qquad i=0,1,2.                    \tag{3}
\]
Indeed at the left cuts with the same \(s\), the three integrated pasts agree as paths of \(h\)-tiles all the way to the left. Their successive statistics agree there because we chose a sufficient height. Hence any difference of transfer values at the cuts is unchanged on shifting backwards. It goes to zero by continuity and agreement of the pasts. This gives \(F\). For the right cuts compare rows with the same **exit** vertex, choosing separate entering vertices if necessary. The common right driver tail now gives identical future paths, so the same argument forward gives \(G\).

Set \(P_i=W_i W_0^{-1}\) for \(i=1,2\). Equation (3) gives
\[
               w(P_i,s)=F(s)-F(sP_i).                               \tag{4}
\]
The two words have signed count vectors \((4,3),(3,4)\). Their determinant is 7.

## 4. Why the two equations suffice

For arbitrary edge weights, write \(D w\) for the ordered pair of arrays \(w(P_i,s)\) over \(s\in S\). This is a square integer matrix of size \(2|S|\).

**Lemma.** \(D\) has odd determinant.

Reduce the weights modulo 2. Lift the two permutations to permutations of \(S\times\mathbb F_2\), adding the edge weight to the extra bit in each move. The lifted permutations generate a finite 2-group, since the kernel over the old group is again a group of translations. In any group of this kind generated by two elements, the two words \(P_1,P_2\) in those elements generate the whole group. Otherwise they lie together in a maximal proper subgroup, which is the kernel of a nontrivial map to \(\mathbb F_2\). Their count matrix is invertible modulo 2, so this would make both original generators map to zero. This is impossible. If \(D w=0\) then both lifted words preserve the extra bit at every vertex, so their generators do too. All weights vanish modulo 2. This proves the lemma.

For real coefficients, subtract from \(w\) the vertex gradient of \(F\) in (4). The result lies in the kernel of \(D\), which is zero over the reals. This proves (2) and gives a local transfer. Every continuous transfer then differs from this one by a constant, since [every continuous \(H^k\)-invariant function is constant](stabilized.md#2-a-continuous-eigenfunction-must-be-constant). For the extended system apply this first on residue zero.

For the circle use \(d=|\det D|\). The adjugate matrix gives \(d(w-\nabla F)=0\), so \(d\widehat f\) has a local transfer. Consequently \(dU\) is local by the same invariant-function result. Each of its finitely many values has only \(d\) preimages in the circle, so \(U\) has finite range and is local by continuity. Now §2 applies without any multiplication. For a compact Hausdorff abelian group compose with every continuous character to the circle. Each cycle sum in (2) vanishes under every character, hence is zero by separation of points by characters. Reconstruct locally and use the same separation on the remaining invariant difference. This completes Theorem 1.

## 5. Two applications and a limitation

At \(k=1,h=0\) the two edges are loops. Thus **no nonzero assignment of real or circle weights to just the two digits** is a continuous coboundary. For instance this holds for the signed discrepancy in the reals and for the constant \(1/2\) in the circle. For a general local statistic one works at a finite height. A single nonzero cycle sum there disproves the existence of a continuous transfer, even if the driver spelling of that cycle is not smooth.

The argument also tests continuous circle eigenfunctions of a positive integer local roof over \(H\), meaning a return time \(\ell(x)\) before leaving site \(x\). The tower visits \(0,\ldots,\ell(x)-1\) then moves to \((Hx,0)\). For eigenvalue \(\exp(2\pi i t)\), (1) on the base uses \(-t\ell\) modulo one. The modulus of a nonzero continuous eigenfunction is a positive constant by invariance on the base. Thus the eigenvalues are exactly the roots of unity of order dividing the gcd of the cycle sums of \(\ell\) at any sufficient height. The gcd is positive since there is a directed cycle and the roof is strictly positive. Conversely the base solution extends along each tower by multiplication by the eigenvalue.

The use of the 2-group in §4 is for continuous transfers with nondiscrete coefficients. The argument there makes no assertion for powers having an odd prime factor. Also the results on \(X\) need not hold on the orbit closure of the prescribed sequence alone.

## 6. A version with a finite group of linear parts

There is an extension useful when the increments themselves are read in a moving coordinate system. Suppose \(B(x)\) is a local invertible linear operator on a finite-dimensional real vector space, with all values in a common finite 2-group. Let \(c(x)\) be local. Every continuous solution of
\[
                       U(Hx)=B(x)U(x)+c(x)                         \tag{5}
\]
is local. Existence is tested by multiplying the affine updates along each \(h\)-tile, using any common sufficient height, and requiring the resulting maps to carry one assignment of vertex values to itself along every edge.

First take permutation matrices. Attach to each edge of \(G_h\) its affine map \(T_e\) obtained by composition in travel order. Inverse edges carry inverse maps. As in §3 the same starting values \(F(s)\) and ending values \(G(sW_i)\) work for each path \(W_i\). Indeed differences between two solutions transported over the same word have unchanged Euclidean norm. Thus the compositions along \(P_i\) carry \(F(s)\) to \(F(sP_i)\). Change coordinates by subtracting \(F\) at each vertex. The new translations along both \(P_i\)'s vanish.

The map from the new edge translations to the two arrays of path translations is again a square integer matrix, linear for fixed linear parts. Modulo two, act on a vertex with a vector of bits, using the affine edge updates with the proposed translations. The two generators belong to a finite 2-group. Over the vertex group the kernel is contained in a product of affine groups with translation vectors in characteristic two and linear parts in the given 2-group. The same generator argument as in §4 shows that if both words preserve the zero section then both generators preserve it. Hence this new matrix again has odd determinant. All edge translations after the change of coordinates must vanish, giving the asserted assignment and a local solution by transport to the offsets.

For any continuous solution the difference from the local one satisfies the homogeneous equation. Its orbit under the finite group of matrices is a continuous invariant into the metric quotient. It is constant, since distances to fixed orbits are continuous invariant real functions. The difference therefore has finite range and is local. Finally an arbitrary real representation of a finite group embeds equivariantly in a permutation representation. Use the tuple of all group translates of a vector, with coordinates in a fixed basis. Applying the permutation case there proves locality in the original space. Equivalently, the common-endpoint values from the embedded solution already lie in the embedded subspace.

For a finite check, [the verifier](verify_phase_flows.py) constructs the three centers by literal integration and tests the scalar matrix \(D\) modulo two on all 66 graphs with \(h+b\le10,\ k=2^b\) in its extended mode. The largest matrices have order 2,048. The proof for arbitrary sizes uses the generator argument independently of these tests.
