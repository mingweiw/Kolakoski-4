# A limitation of the subgroup test at all depths

16 December 2026

A calculation with 53 images in [the alternating-sum test](phase_potentials.md) and [the joint test](pair_phases.md) gave a finite obstruction to strengthening the tests by the same method. There was a possibility that these particular image data could never occur for actual closed subgroups of the phase group. This note resolves that lifting question. We work with \(\{1,2\}\) only.

**Result.** Both diagrams below can be realized by closed subgroups of the full generated phase group, using the two actual section images of the root stabilizer, up to conjugacy. A repeated child in a row denotes two section images with the same label.
\[
 \begin{array}{c|cc}
   \text{parent}&\text{four labels}&\text{five labels}\\\hline
 P& U,V& U,V\\
 V& P,P& P,P\\
 U& D,D& E,E\\
 E& \text{absent}& D,D\\
 D& P,P& P,P
 \end{array}                                                       \tag{1}
\]
For each subgroup the pair image on the root stabilizer consists of **all** 2-adic pairs described here:
\[
 \begin{array}{c|cc|c}
 \text{label}& A & B &\text{swaps}\\\hline
 P& \mathbb Z_2& B\equiv3A\bmod8 & \text{none}\\
 D& 2\mathbb Z_2&8\mathbb Z_2&\text{none}\\
 E& 2\mathbb Z_2& B\equiv A\bmod4 &\text{none}\\
 U& 4\mathbb Z_2&8\mathbb Z_2& A\in4\mathbb Z_2,\ B\in8\mathbb Z_2\\
 V& 2\mathbb Z_2&8\mathbb Z_2& A\text{ odd},\ B\equiv3\bmod8
 \end{array}                                                       \tag{2}
\]
The swaps column also gives the exact image for elements outside the root stabilizer. Our \(D,E\) are \(D_0,D_1\) in the five-state example of the joint test.

Thus no label in either diagram has \(B=0\bmod16\) throughout its root stabilizer. The four-label chain with fair choices between its children is mixing and spends exactly \(3/5\) of its time at subgroups that fix the root. The five-label version attains all five equal-weight optima of the joint test. These examples concern closed subgroups and their incidence rules. **No realization as the subgroups of horizontal ergodic components of the smooth shift is asserted.** In particular the labels alone need not store the whole component or determine its unique parent.

## 1. An operation on closed subgroups

Use [the exact section theorem](phase_group.md) with \(s=3,d=-1\). The identity element is denoted by \(1\). We use lower-case \(u,v\) for sections with sums \(r=A(u),t=A(v)\). The two sections can occur together, with either parent flip, precisely if
\[
          e(u)=e(v),\qquad B(u)+B(v)=3e(u).
\]
The parent's sums are then
\[
                     A=(r+t)/3,\qquad B=t-r .                    \tag{3}
\]
In particular \(r=(3A-B)/2,\ t=(3A+B)/2\). Recall that \(Y\) fixes the root and has \(A(Y)=B(Y)=1\), and \(F\) is the flip with both sections trivial. Take \(X=Y F Y^{-1}\), an involution with \(e(X)=1,A(X)=0,B(X)=2\). Conjugation by \(X\) negates \(B\) on root-fixing elements and preserves their \(A\).

Start with any closed subgroup \(H\) of the type required for \(P\) in (2), including fullness of the indicated image. We build the other subgroups, and finally a new \(P\)-type subgroup \(\mathcal T(H)\). All conditions on sections below are imposed inside the actual group.

**The subgroup \(D(H)\).** Take all root-fixing elements whose sections belong to \(H\) and \(X^{-1} H X\) respectively. Equivalently use the pair \(u,X^{-1}vX\) with \(u,v\in H\) and \(B(u)=B(v)\). This projects onto both groups, since one may take \(v=u\). Equality of the sums \(B\) is possible for any \(r,t\) with \(r\equiv t\bmod8\), by the full \(P\)-type image. Formula (3) now gives precisely the \(D\) row of (2).

**The subgroup \(V(H)\).** Choose \(z\in H\) with \(A(z)=3,B(z)=1\), possible since \(1\equiv3\cdot3\bmod8\). Take a root swap \(w\) with sections
\[
                              X,\quad X^{-1}z.
\]
Both sections flip the root. Their \(B\)'s are 2 and 1, so \(w\) exists, with \(A(w)=1,B(w)=3\). Its square belongs to \(D(H)\), with sections \(z,X^{-1}zX\). Also \(w\) normalizes \(D(H)\). For example conjugating the pair \(u,X^{-1}vX\) by \(w\) in the order \(w(\cdot)w^{-1}\) gives
\[
                          v,\quad X^{-1}zu z^{-1}X .
\]
Here \(B(zuz^{-1})=B(u)=B(v)\), since these elements fix the root. This is an inclusion, and \(w^2\in D(H)\) gives equality. Hence
\[
                        V(H)=D(H)\ \cup\ D(H)w
\]
is a closed subgroup with root stabilizer \(D(H)\). Its swap image is the stated one by the product rule for \(B\). Different choices \(z'\) give the same coset, since \(w' w^{-1}\) has sections \(1,X^{-1}z'z^{-1}X\) with \(B(z'z^{-1})=0\).

**The optional subgroup \(E(H)\).** Take all root-fixing elements with both sections in \(D(H)\). The section condition is just that their \(B\)'s add to zero. Either projection is full, by pairing with the inverse. The two digit sums can be any even pair \(r,t\) by taking both \(B\)'s zero. Equation (3) gives precisely \(A\) even and \(B\equiv A\bmod4\).

**The subgroup \(U(H)\).** Choose once and for all \(Z=D(H)\) for the four-label diagram or \(Z=E(H)\) for the five-label diagram. Use all elements whose two sections lie in \(Z\) and whose own \(B\) is zero modulo eight. This is a subgroup by the signed product rule and the symmetry of the section requirement. It contains \(F\). Its two sections can have any even digit sums \(r,t\) with \(r\equiv t\bmod8\). For \(D\) one can take the alternating sums zero. For \(E\) choose opposite sums congruent respectively to \(r,t\bmod4\), possible because \(r,t\) are even and congruent. Moreover each specified section in \(Z\) can be paired with a partner of the same digit sum and opposite alternating sum by (2). The projections are therefore full. The image of either root class is exactly the \(U\) row by (3).

**The new subgroup \(\mathcal T(H)\).** Use all root-fixing elements with first section in \(U(H)\) and second in \(V(H)\). Each projection is full. Indeed either section has a partner in the same flip class with the required alternating sum, by (2). The digit sums \(r,t\) are arbitrary in \(4\mathbb Z_2,\mathbb Z_2\), respectively. Take the section flips equal to the parity of \(t\), with alternating sums 0 and three times that parity. By (3) the condition on the parent is exactly \(B\equiv3A\bmod8\). Thus \(\mathcal T(H)\) has full \(P\)-type image.

## 2. Closing the recursion

All the constructions are increasing under inclusion. For \(V\) this uses the independence of the coset representative just proved. Start with the entire subgroup
\[
               H_0=\{e=0,\ B\equiv3A\bmod8\}\subseteq\Gamma .
\]
It has the required image by the depth-one line of (7) in [the group theorem](phase_group.md). The sequence \(H_{n+1}=\mathcal T(H_n)\) decreases, first by definition of \(H_0\), then by monotonicity. Its intersection \(H_*\) is closed and still has the full stated image. For every prescribed pair in that image the inverse images inside \(H_n\) are nested nonempty compact sets.

Every operation in this construction commutes with these decreasing intersections. For \(V\) take the representative \(z\) once in \(H_*\) and use it at every stage. The others have only membership conditions on sections and fixed congruences. Thus \(H_*=\mathcal T(H_*)\). Taking \(P=H_*\) and the other labels evaluated there proves (1)–(2). In the \(D\) and \(V\) rows the second child really is the conjugate by \(X\), as allowed in (1).

## 3. What the example rules out

The stationary masses at \(P,U,V,D\) for the fair four-label chain are \(2,1,1,1\) divided by 5. The chain is irreducible, and returns to \(P\) of lengths two and three give aperiodicity. The root-fixing labels \(P,D\) have total mass \(3/5\). In the five-label chain the masses at \(P,U,V,D,E\) are \(2,1,1,1,1\) divided by 6. This latter chain has period two. The [five scores](pair_phases.md) depend only on (2), so the five-label chain realizes the indicated equal-weight scores even when genuine closed subgroups are required.

Consequently section compatibility by itself, even at **every** depth, cannot force a positive mass of labels on which the alternating sum of every root-fixing element vanishes modulo 16. In particular merely replacing the necessary pair relations by exact feasibility in the phase group cannot prove such a bound in the abstract stationary model. Further restrictions on the ergodic-component process, on the input words read by the subgroup extension, or on its measurable phase coordinates could still distinguish the actual smooth shift from these examples.
