# Which maps of a maximal orbit extend to the decoder group?

16 December 2026 · Proposed proof for review

Use the [closed group \(\Gamma\) of run decoders](phase_group.md) for two positive symbols \(p,q\) with \(p\) odd and \(q\) even. First and second colors are bits 0 and 1. Throughout this note \(s=p+q,\ d=p-q\), both odd. The group may use limits of products. No claim about an arbitrary **single finite word** follows from being such a limit.

In the [maximal-orbit description](rotation_trees.md) the odd coordinates of a color list are free. For any binary labeling \(f\) of the vertices of the full binary tree, let \(\mathcal T_f\) be the set of lists
\[
            x_1,\ x_1+f(\varnothing),\
            x_2,\ x_2+f(x_1),\ \ldots,\
            x_i,\ x_i+f(x_1\ldots x_{i-1}),\ \ldots
\]
where additions of bits are modulo two. A vertex \(u\) records earlier free bits, and the corresponding address of length \(2|u|\) is determined. Let \(B\) be the automorphism group of the binary tree on the free bits. Write \(\epsilon_u\) for the local flip of \(\varphi\in B\) at input \(u\), so \(\varphi(ui)=\varphi(u)(i+\epsilon_u)\).

**Extension theorem.** A specified \(\varphi\) between the free bits of \(\mathcal T_f\) and \(\mathcal T_b\) is induced by an element of \(\Gamma\) if and only if
\[
        \boxed{\qquad \epsilon_u+\epsilon_{u0}+\epsilon_{u1}
                                  = f(u)+b(\varphi(u))
                           \quad\text{for every }u .\qquad}          \tag{1}
\]
Consequently the groups induced by the setwise stabilizers of the different \(\mathcal T_f\) are conjugate in \(B\). After identifying \(\mathcal T_f\) with the zero labeling by one fixed decoder, the portraits of the stabilizer obey
\[
                            \epsilon_u=\epsilon_{u0}+\epsilon_{u1}.  \tag{2}
\]
Through \(r\ge1\) free bits this subgroup has order \(2^{2^{r-1}}\). Every label tree occurs as the infinite maximal orbit of some element of \(\Gamma\). The tree with all labels zero is just one of them.

## 1. Necessity

For a decoder element \(g\), let \(e(g)\) be its first flip and \(A(g),B(g)\) its 2-adic digit sum and alternating digit sum, in the conventions of [the group proof](phase_group.md#1-conventions-and-coordinates). The second flip is \(\ell=A(g)\bmod2\). The action adds constants to the two bits, so each pair of complementary choices has a complementary image. At all descendants we may repeat this analysis on sections. In particular \(g\) sends any \(\mathcal T_f\) to some \(\mathcal T_b\).

At the root \(e(g)=\epsilon_\varnothing\) and \(b(\varnothing)=f(\varnothing)+e(g)+\ell\). The two first sections have digit sums adding to \(sA(g)\). The parities of those sums are the next two free flips \(\epsilon_0,\epsilon_1\), regardless of the second bits chosen. Hence \(\epsilon_0+\epsilon_1=\ell\). Apply this argument at every vertex of the source tree to get (1).

## 2. Sufficiency with the 2-adic constraints included

Write \(\ell_u=\epsilon_{u0}+\epsilon_{u1}\) as a bit. We will arrange that the section at each retained vertex has first flip \(\epsilon_u\) and 2-adic sum \(a_u\) of parity \(\ell_u\). The alternating sum there is left free. For the following calculation suppress the vertex subscript, use \(a_0,a_1\) for the two retained child sums, and put \(x=(-1)^{f(u)}\).

For first sections \(X,Y\), seek coordinates
\[
\begin{array}{c|ccc}
           &e&A&B\\\hline
   X       &\ell&r&c\\
   Y       &\ell&sa-r&s\ell-c .
\end{array}
\]
The retained grandchildren are the sections of \(X,Y\) at bits \(f(u),1-f(u)\), respectively. By the exact section formulas their desired sums require
\[
        2a_0=sr+xd c,\qquad
        2a_1=s(sa-r)-xd(s\ell-c).
\]
They are solved by
\[
        r=\frac{a_0-a_1}{s}+\frac{sa-xd\ell}{2},\qquad
        c=\frac{2a_0-sr}{xd}.                                     \tag{3}
\]
All divisions are legitimate in the 2-adics. In particular the second numerator in the expression for \(r\) is even.

Choose each \(a_u\) **independently modulo four**. Its parity is already fixed. The two possible residues make \(r\bmod2\) in (3) take the two different values, since the child sums are already fixed modulo two. Choose the residue giving \(r\bmod2=\epsilon_{u0}\). Then \((sa-r)\bmod2=\epsilon_{u1}\) and \(c\bmod2=r\bmod2\), so all the first-level coordinates are admissible. Any lifts of the chosen residues may be used.

To see that this arithmetic suffices, start at a finite bottom level with arbitrary elements of prescribed flip and sum. Working upwards, the retained section of \(X\) is already built, with flip \(\epsilon_{u0}\), sum \(a_0\) and some alternating sum \(b_0\). For its unused sibling take the same flip, sum \(sr-a_0\) and alternating sum \(s\epsilon_{u0}-b_0\). The last two numbers have the same parity. Such an element exists by surjectivity of the [triple coordinates](haar_sections.md#1-haar-sections-with-prescribed-data). The two sections fit together by [the section theorem](phase_group.md#2-an-exact-description-of-the-two-sections), and the first equality above ensures \(B(X)=c\). Choose its flip to be \(\ell\). Proceed identically for \(Y\), giving \(B(Y)=s\ell-c\). The pair \(X,Y\) now fits together with parent flip \(\epsilon_u\) and sum \(a\).

This constructs an element realizing the requested action through every prescribed finite depth. By compactness a single element realizes it at all depths. The calculation needs both the freedom of the unused sibling and the exact 2-adic compatibility. The first two parities alone would prove only necessity.

## 3. Orbits and orders

Equation (1) can always be solved given two labelings. Choose the first flip arbitrarily, and at each vertex choose one child flip freely. The other is fixed by (1). Thus \(\Gamma\) acts transitively on labelings and on their finite truncations. For \(f=b\), the labels in (1) need not cancel if \(\varphi\) moves \(u\). This distinction changes the stabilizer coordinates.

More precisely, define a fixed change of coordinates on the free bits of \(\mathcal T_f\) as follows. Use (1) to map it to \(\mathcal T_0\), by some \(\psi\in B\) induced by a decoder. **In these coordinates** the stabilizer condition becomes (2). In the original coordinates the exact condition is
\[
         \epsilon_u+\epsilon_{u0}+\epsilon_{u1}
                              = f(u)+f(\varphi(u)).
\]
Thus the stabilizer groups in the original coordinates are conjugate. The order in (2) follows because the \(2^{r-1}\) flips in the last visible generation determine all earlier ones by summation, and any such choice extends.

For the zero labeling, a stabilizer element with first flip 1 acts transitively at every depth on the free bits. Indeed the sum of the flips at any generation is 1 by (2). If the parents are visited in one cycle, one turn flips the next bit, doubling the period. The same holds after changing back to \(\mathcal T_f\). A transitive action on the first \(r\) free bits gives periods \(2^r\) on the corresponding prefixes of both lengths \(2r-1\) and \(2r\). Thus the entire set is the infinite maximal orbit by the count of its prefixes. This proves the realization assertion.

Conversely every binary automorphism \(\varphi\) occurs starting at a specified \(\mathcal T_f\) if the target is not specified. Formula (1) defines its unique target labeling. At a given resolution \(r\), the target through \(r\) pairs uses the free flips through generation \(r\) inclusive, one generation beyond those needed for the permutation of the visible free bits. This accounts for the extra bit in passing between the two descriptions.

[The distribution calculation](tree_conditioning.md) uses these facts for a random decoder. For the prescribed word the available input permutations form a much smaller family.
