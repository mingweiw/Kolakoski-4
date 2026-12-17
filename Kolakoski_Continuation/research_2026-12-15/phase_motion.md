# How close can a phase permutation be to the identity?

16 December 2026 · Proposed proof for review

Let \(m_h(g)\) be the fraction of the \(2^h\) entering lists changed by the action of \(g\). Let \(m(g)\) be the probability of changing a fair infinite list, equivalently the increasing limit of \(m_h\). Use the [closed decoder group](phase_group.md) with the alphabet \(1,2\). Write \(A\) for the digit sum and \(B\) for the alternating sum. We compare the ordinary Hamming distance on permutations with the 2-adic norm \(|a|_2=2^{-\nu_2(a)}\), with \(|0|_2=0\).

**Theorem.** For each \(a\in\mathbb Z_2\),
\[
             \min_{A(g)=a} m(g)=\min_{B(g)=a}m(g)=|a|_2.            \tag{1}
\]
The same minimum holds on finite lists of any length \(h\ge 2\nu_2(a)+2\) when \(a\ne0\). The finite result can equally be stated with just the residue of \(a\) modulo \(2^{\nu_2(a)+1}\). In that version a positive finite input always attains it.

There is a limitation to arguments using just the parity equations and length estimates for smooth words. Even requiring that **all** section lengths be positive integers and **all** successive ratios be uniformly very close to \(3/2\), one can attain (1) up to a constant and have arbitrarily high probability of fixing a fair infinite list. We construct such elements below in the closed group. They do not purport to be smooth words. For what does follow about actual words, see the [prefix criterion](prefix_motion.md).

## 1. A lower bound inside every cylinder

Write \(A_v,B_v,e_v\) for the sums and the root flip of the section at \(v\). The section equations are
\[
   A_0+A_1=3A,\qquad A_1-A_0=B,\qquad
   e_0=e_1=A\bmod2,\qquad B_0+B_1=3e_0.                            \tag{2}
\]
Subscripts \(0,1\) are the entering colors \(1,2\). If \(A\) is odd, all lists change already at height two. Assume \(\nu_2(A)=r\ge1\). Then, for either \(j=0,1\),
\[
                         A_{0j}+A_{1j}=9A/2 .
\]
In each column \(j\) at least one of the two entries has valuation at most \(r-1\). Thus by induction at least half the four sections move at least a fraction \(2^{1-r}\) at remaining height \(2r\). A flip earlier on the path only increases the fraction moved. This gives \(m_{2r+2}\ge2^{-r}\).

A useful stronger bound holds when the two valuations differ, including the case of just one nonzero sum. Write \(r=\min(\nu_2(A),\nu_2(B))\). The two parities agree, so \(r\ge1\). Both child digit sums \((3A\pm B)/2\) now have valuation \(r-1\). Hence
\[
                  m_{2r+1}(g)\ge 2^{1-r}.                         \tag{3}
\]
Together these inequalities prove the two lower bounds in (1).

## 2. Exact extremizers and independent support tests

Take \(A=a\ne0\), \(B=3a\) or \(-3a\), \(e=0\). For odd \(a\) such a triple exists and has movement one. For even \(a\) put the identity in one subtree and an element with triple \((0,3a,0)\) in the other. This gives precisely the two choices of sign. The latter element can be made from two subtrees each with digit sum \(9a/2\), zero flip and opposite alternating sums \(\pm3(9a/2)\). Repeat until the sum is odd. The exact section rule proves existence at every stage. Movement is halved each time, giving equality. For a prescribed \(B=b\) take \(a=b/3\) in the 2-adics and use the plus sign. The case of zero needs only the identity.

For \(r=\nu_2(a)\) one can choose \(2^r\) elements with the same digit sum \(a\) whose moved sets partition the infinite lists. Indeed, at the even step take a partition at \(9a/2\). Pair each element with its conjugate by the root flip to get the opposite alternating sum, and choose either the left or right subtree for the pair. The conjugated supports again form a partition. In the odd case the single moved set is the full space. This gives the worst-case single-sum lower bound of the [probe theorem](phase_probes.md) without lattice costs. A query can detect at most one member of this family along the identity transcript. All also have nonzero alternating sum modulo \(2^{r+1}\).

Positive words realize any finite image. Passing to the closure in (1) matters because a different word may be needed at each height.

## 3. Nearly balanced integer labels

Here is a more restrictive construction. At a vertex \(v\) assign a positive integer length \(n_v\), with \(n_{v0}=n_{v1}=A_v\), \(e_v=n_v\bmod2\). Fix \(0<\epsilon<1/4\). There are arbitrarily large \(n=n_{\varnothing}\) and elements of the closed group for which at **every** vertex
\[
            \left|A_v/n_v-3/2\right|\le\epsilon,\qquad
                m(g)\le C_\epsilon/n.                              \tag{4}
\]
One can even take the errors exponentially decreasing with \(|v|\). The construction enforces the exact section equations (2), ordinary positivity and the parity of both sums. In particular the numbers of ones and twos on each of the two parity classes can be made nonnegative integers. What is missing is the order of the individual letters and its consistency under integration.

Take any large \(r\), put \(n=2^{r+1}M\) with \(M\) a large fixed odd integer, and set \(A=3n/2\). The initial valuation is \(r\). We specify sums down the tree. Start an active step at depth \(2j\), using \(H=r+1+j\). The current digit sum \(a\) has valuation \(l<H\). While \(l\ge1\), choose \(B_v\) so that
\[
           (3a+B_v)/2\ \equiv\ 2^H\pmod {2^{H+1}},
           \qquad |B_v|\le2^{H+1}.                                \tag{5}
\]
This uses a representative of \(2^{H+1}-3a\bmod 2^{H+2}\). By (2) the other child sum has valuation \(l\). Both are even. Give both children alternating sum zero. Their respective two child sums are thus \(3/2\) times their own. The grandchildren constitute two identical pairs, with valuations
\[
                        H-1\quad\text{and}\quad l-1 .
\]
Within each pair choose opposite signs for the next alternating sums, exchanging which child gets the high valuation when needed. In (5) the high child may therefore be either child. This ensures (2) between the siblings and makes the next active step possible.

When \(l=0\), abandon the active construction on that pair of equal sums. For these odd sums choose opposite alternating sums \(1,-1\), since the entering flip there is zero. Below any abandoned node simply continue (2) with small alternating sums. More explicitly, once the two child sums have been determined, their parities agree if the parent's sum is even. Give these children alternating sums zero if they are even and \(1,-1\) if odd. If the parent's sum is odd the child sums have opposite parities. Give the odd child alternating sum 1 and the even child 2. All of these choices are permitted for either parent flip.

We justify uniform control of the sizes. At a vertex of depth \(i\) we always have
\[
                         |B_v|\le 4\cdot2^r\,2^{i/2}.
\]
For the ordinary sums \(a_i\) along any path, writing \(q_0=3/2\), we have
\[
 \left|\frac{a_{i+1}}{q_0^{i+1}}-\frac{a_i}{q_0^i}\right|
     \le \frac{2\cdot2^r}{q_0}(\sqrt2/q_0)^i .
\]
Since \(\sqrt2<q_0\), taking \(M\) sufficiently large gives \(a_i\ge M2^r q_0^i\) everywhere. The relative error in the ratio to the next level is then bounded by
\(2 M^{-1}(\sqrt2/q_0)^i\). This proves the length assertion and ensures the ordinary integer sums are positive. The two parity classes of the \(n_v\) hypothetical digits have counts \(\lceil n_v/2\rceil,\lfloor n_v/2\rfloor\) and sums \((A_v+B_v)/2,(A_v-B_v)/2\). By increasing \(M\) these sums are strictly between the respective counts and twice those counts, so the elementary count constraints hold too.

The labels give an actual member of the closed decoder group. To see this directly, truncate at any depth, realize the triples at the bottom by the [coordinate rule](haar_sections.md#1-haar-sections-with-prescribed-data), and combine upward by (2) and the exact section theorem. The choices higher in the tree have the specified coordinates. Compactness gives a single element with the entire labelling.

On a uniform infinite list there is no motion while the construction stays active. Each active step takes two bits and with probability \(1/2\) drops the valuation by one. The other choice resets it to \(H-1=r+j\). These coin choices are fresh given the past, as the two alternatives have equal numbers of grandchildren. The probability of hitting zero before any reset is \(2^{-r}\). The probability of resetting at step \(j\) and then reaching zero before another reset is at most \(2^{-1-r-j}\). Summing over the last reset gives
\[
               m(g)\le 2^{-r}+\sum_{j\ge0}2^{-1-r-j}
                          =2^{1-r}=4M/n .
\]
Every section has positive digit sum, hence nonzero movement by (1). The fixed set therefore has **empty interior**, even though its probability tends to one.

More generally one may use \(H=r+C+j\) with fixed \(C\ge1\). The same argument, increasing \(M\), gives \(m(g)\le(1+2^{1-C})2^{-r}\). Thus even the leading coefficient in the valuation bound cannot be uniformly increased on this class of nearly balanced labels. At the same time there are uncountably many choices of labels by varying the continuations below abandoned nodes. The countable group of finite input words cannot supply them all.
