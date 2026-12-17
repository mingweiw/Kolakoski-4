# Closed subgroups attaining one fifth

16 December 2026 · Proposed proof for review

This construction shows the sharpness of the [one-fifth inequality](orbit_share.md) for closed subgroups with the required section incidence and parity rules. It is a refinement of the [four-label model](section_models.md). Throughout, products are in text order and both sums are in the 2-adic integers.

**Result.** There are closed subgroups \(P,S,U,V\) of the actual decoder group \(\Gamma\) with the following properties. In the last column we list the images of the root stabilizer under the two section maps, up to conjugacy. All indicated values of \(a\) occur.

| Subgroup | Root-fixing \((A,B)\) | Swapping \((A,B)\) | Children |
|---|---|---|---|
| \(P\) | \((a,3a)\) | none | \(U,V\) |
| \(S\) | \((0,2a)\) | none | \(P,P\) |
| \(U\) | \((0,0)\) | \((0,0)\) | \(S,S\) |
| \(V\) | \((2a,0)\) | \((2a+1,3)\) | \(P,P\) |

For any of the four subgroups \(G\), writing \(G_h\) for its finite actions,
\[
              \lim_{h\to\infty}\frac{\log |G_h|}{\log|\Gamma_h|}
                              =\frac15 .
\]
Here \(S\) is of parity type \(D\), specifically of kind \(S\) in the proof of the inequality. There is no claim that any of these subgroups occurs in a measurable phase extension of the smooth shift.

## 1. Construction inside the closed group

Use the [exact section theorem](phase_group.md). A pair of elements \(u,v\) can be the two sections, with either parent flip, precisely when
\[
             e(u)=e(v),\qquad B(u)+B(v)=3e(u).
\]
The parent then has \(A=(A(u)+A(v))/3,\ B=A(v)-A(u)\). Let \(X=YFY^{-1}\) as in [the earlier construction](section_models.md), so \(X^2=1,\ e(X)=1,\ A(X)=0,\ B(X)=2\).

Start with any closed group \(H\) having exactly the displayed \(P\) image. Define the other three groups from \(H\).

* \(S(H)\) consists of all root-fixing elements with sections \(u,v\in H\). The condition is \(A(v)=-A(u)\), so the parent has \(A=0,B=-2A(u)\). Both section projections are full, using inverse partners.
* \(U(H)\) allows either parent flip and has both sections in \(S(H)\), with opposite alternating sums. This is a subgroup because the section requirement is symmetric. The two projections are full and the parent has both sums zero.
* For the root stabilizer of \(V(H)\) take all pairs \(u,X^{-1}vX\) with \(u,v\in H\) and \(A(u)=A(v)\). Call the resulting subgroup \(J\). Conjugating a root-fixing action by \(X\) negates \(B\). Thus these are exactly the permitted pairs with the given membership constraints. Their parent has \(A=2A(u)/3,\ B=0\).

To complete \(V(H)\) choose \(z\in H\) with \(A(z)=1/3\), hence \(B(z)=1\). Let \(w\) have a root swap and sections \(X,X^{-1}z\). The section flips are both 1 and the alternating sums are 2 and 1, so \(w\) exists. It has \(A=1/9,B=3\). Its square has sections \(z,X^{-1}zX\) and belongs to \(J\). Conjugation by \(w\) sends the displayed pair in \(J\) to \(v,X^{-1}zu z^{-1}X\), again in \(J\), and its square normalizes \(J\). Thus \(V(H)=J\cup Jw\) is a closed subgroup. All odd values of \(A\) occur in the swap coset. Replacing \(z\) by any other admissible \(z'\) changes \(w\) within that coset, since \(z'z^{-1}\in H\) has zero digit sum.

Finally \(\mathcal T(H)\) consists of the root-fixing elements with first section in \(U(H)\) and second in \(V(H)\). The only pairing condition is equality of the section flips. Either projection is full and the parent has \(A=A(v)/3,\ B=A(v)\) for the second section \(v\). This is again exactly the \(P\) image.

Begin with \(H_0=\{e=0,\ B=3A\}\), which has that whole image by the [root stabilizer coordinates](phase_group.md#3-how-much-rotation-is-invisible-at-finite-depth). Iterate \(H_{n+1}=\mathcal T(H_n)\). All operations are increasing under inclusion, since a common choice of \(z\) works in two nested input groups. Thus the groups decrease. Their intersection \(P\) retains every value of \(A\) by compactness in each fiber. With \(z\) chosen in this intersection, all the constructions commute with the intersection, by their section membership tests and the fixed swap coset. Thus \(P=\mathcal T(P)\), which gives the table with \(H=P\).

## 2. What each truncated action can see

Let \(C_t\) fix depth \(t\) pointwise, with \(C_0=\Gamma\). We claim
\[
 \begin{aligned}
 A(P\cap C_t)&=2^{\lfloor t/2\rfloor}\mathbb Z_2,\\
 B(S\cap C_t)&=2^{\lceil t/2\rceil}\mathbb Z_2\quad(t\ge1),\\
 A(V\cap C_t)&=2^{\lceil t/2\rceil}\mathbb Z_2\quad(t\ge1).
 \end{aligned}
\]
Indeed the first line is full at \(t=0,1\). For \(t\ge1\), the second and third images are \(2A(P\cap C_{t-1})\) up to a unit. Use inverse or identical partners in the two \(P\) sections, accounting for the conjugacy in \(V\). For \(t\ge2\), \(A(P\cap C_t)=A(V\cap C_{t-1})/3\), since the first section in \(U\) can be the identity. This proves the claims inductively.

The log indices \(I_t\) of the simultaneous child actions from [equation (2)](orbit_share.md) are therefore exactly
\[
 \begin{array}{c|c}
 G & I_t(G)\\ \hline
 P & {\bf1}_{t>0}\\
 S,V & \lfloor t/2\rfloor\\
 U & (\lceil t/2\rceil-1)_+
 \end{array}
\]
For instance at \(S,V\) the \(P\) sums must agree up to a fixed sign. Matching modulo \(2^{\lfloor t/2\rfloor}\) suffices since one lift can be changed by any element of \(P\cap C_t\). At \(U\) the \(S\) alternating sums run over the even integers in \(\mathbb Z_2\), and the same lifting argument gives the third row. All depth-zero indices are one before taking logs.

## 3. Limiting order

The chain that chooses a fair section has stationary masses \((2,1,1,1)/5\) on \((P,S,U,V)\) and is irreducible and aperiodic by the returns to \(P\) of lengths two and three. Hence the distribution at depth \(j\) tends to these masses from every starting label. The four costs \(L=\sum_t2^{-t-1}I_t\) are
\[
                         1/2,\quad 1/3,\quad 1/6,\quad 1/3 .
\]
Expanding (2) of the bound as a sum over distances from the bottom, the contributions are bounded in absolute value by \((1+t)2^{-t-1}\). Thus the limiting log order divided by \(2^h\) is the stationary mean of the swap indicator minus these costs,
\[
              \frac25-\frac15(1+1/3+1/6+1/3)=\frac1{30}.
\]
The group log order divided by \(2^h\) tends to \(1/6\), giving the claimed limit at **every** height tending to infinity.

[The verifier](verify_orbit_share.py) constructs the finite actions, checks closure and the section projections, and compares their orders with the recursion. At height eight the four orders are \(4096,2048,256,4096\), respectively.
