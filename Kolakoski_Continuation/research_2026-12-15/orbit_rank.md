# An upper bound of one quarter for component subgroups

16 December 2026 · Proposed proof for review

The two run decoders generate a finite permutation group \(\Gamma_h\) on the lists of \(h\) entering colors. Its binary log order is
\[
                 b_h=\left\lceil\frac{2^h+3h}{6}\right\rceil
                 \quad (h\ge1)
\]
by the [group calculation](phase_group.md). How large a part of this group can remain available inside one horizontal component?

## 1. Result

For a canonical top row \(y\), let \(b_j(y,u)\) be the label of the component after \(j\) integrations, using the colors of \(u\) in order. Here \(b_j\) with arguments is the [child label](common_orbits.md), taking two different values at a split and a star at a unique child. Define
\[
 K_h(y)=\{g\in\Gamma_h:b_j(y,u g)=b_j(y,u)
                \text{ for every }1\le j\le h,\ |u|=j\}.
\]
The action on shorter lists is the natural projection. This is the largest subgroup preserving every label in this finite tree. In particular it contains the actual [subgroup of returns within the ergodic sheet](orbit_products.md), denoted there by \(H_h(y)\).

**Theorem.** If the canonical horizontal law is nonergodic, then for almost every top row
\[
      \boxed{\quad
        \limsup_{n\to\infty}\frac1n\sum_{h=1}^n
                 \frac{\log_2|K_h(y)|}{\log_2|\Gamma_h|}
                     \ \le\ \frac14 .\quad}                       \tag{1}
\]
There is no regularity assumption on the lengths. The averaging in (1) is over heights, and the ratios use **logarithms**. If the canonical law is ergodic, all these labels are stars almost surely and the ratios are one.

The proof applies to every infinite tree satisfying the five rules below. The constant is sharp for the estimate by successive binary codes used in the proof. For the actual return subgroups, using the joint section images gives a stronger [one-fifth bound](orbit_share.md).

## 2. Allowed descendants

Use the [four parity types](../background/15.md). At a split the type is \(P\) or \(D\), and at a nonsplit it is \(U\) or \(V\). Under nonergodicity, almost surely these are all the types in the entire descendant tree. A \(P\) parent has complementary \(U,V\) children. A \(U\) has a \(D\) child and a \(V\) has a \(P\) child. The children of a \(D\) vertex are both of type \(P\) or both of type \(D\), since the complementary children are split and complementation preserves each of those two types. For a \(D\) vertex write \(A\) if its children are of type \(P\), and \(B\) otherwise. The letter \(B\) here is a vertex type.

Counting both choices of color, the resulting rules, in either order, are
\[
 \begin{array}{c|c}
  \text{vertex}&\text{children}\\\hline
  P&U,V\\
  V,\ A&P,P\\
  U,\ B&\text{two entries in }\{A,B\}.
 \end{array}                                                       \tag{2}
\]
We allow the last two choices to be independent, even if there are additional constraints.

Let \(E_j f\) be the average of \(f\) over the \(2^j\) vertices at depth \(j\). Take a subsequence along which the Cesàro averages of the five proportions converge. Write \(x\) for the limiting proportion of \(P\). Passing to children changes the range of a Cesàro average by one step, so (2) forces
\[
   \pi_P=x,\quad \pi_U=\pi_V=x/2,\quad
   \pi_A=x/2,\quad \pi_B=1-5x/2.                                  \tag{3}
\]
These are fair averages on this particular tree. In general they need not be the component probabilities at a physical mark.

## 3. The last color

Let \(C_j\) be the [binary code](phase_code.md) of possible changes to bit \(j\) by an element acting trivially through bit \(j-1\). Each input of length \(j-1\) has one toggle bit. If the element preserves all labels, a toggle can occur only at a **nonsplit** vertex. Let \(d_j\) be the dimension of the subcode with zero toggles at every split. Taking successive kernels of the projections gives
\[
                        \log_2 |K_h(y)|\le\sum_{j=1}^h d_j .       \tag{4}
\]
Surjectivity of the projections of \(K_h\) onto the earlier label-preserving groups is unnecessary.

Recall that \(C_3\) consists of the two constant vectors on four positions. Its additional bit \(z_3\) is the common entry. When joining the two halves at height \(t>3\), an even height allows any pair of earlier codewords and adds their \(z\) bits modulo two. An odd height requires the bits to agree and retains that bit.

At a vertex \(v\) let \(a_i(v)\) indicate whether the extra bit \(z_{3+2i}\) can be one under the support restriction on the subtree rooted there. The four positions in the first test are the grandchildren. They are all nonsplit exactly for \(v\) of type \(V\) or \(A\), and otherwise all are split. Thus
\[
 \begin{aligned}
 a_0(v)&=\mathbf1_{\{V,A\}}(v),\\
 a_{i+1}(v)&=
       (a_i(v00)\lor a_i(v01))\land (a_i(v10)\lor a_i(v11)),\\
 f_i(v)&=a_i(v0)a_i(v1).
 \end{aligned}                                                     \tag{5}
\]
Here \(v0,v1\) denote the children. To count the dimension, keep the dimension with extra bit fixed to zero, and also the indicator that both bit values are possible. At an odd join the first quantity just adds. At an even join it adds with one extra degree of freedom precisely when both earlier bits can be one. These contributions are \(f_i\) at height \(4+2i\). The final bit costs at most one. This gives
\[
  \frac{d_j}{2^j}
     = \sum_{4+2i\le j} 2^{-4-2i} E_{j-4-2i} f_i + O(2^{-j}).       \tag{6}
\]

## 4. Averaging the code dimensions

For \(f_0\) to be one both children must be of type \(A\). Indeed a child of type \(V\) always has a sibling of type \(U\). By (3) the upper average of \(f_0\) along the selected subsequence is at most \(x/2\).

For every \(i\), \(a_i\) vanishes on \(P\) and equals one on \(V,A\). To see the inductive step, one child of \(P\) is \(V\), which has two \(P\) children. Conversely both children of \(V,A\) are \(P\), each with a \(V\) child. On \(U,B\), if \(i\ge1\) and \(a_i=1\), **both children must be \(B\)**. An \(A\) child would have two \(P\) children. Thus the upper average of \(a_i\) for \(i\ge1\) is at most
\[
                        \pi_V+\pi_A+\pi_B=1-3x/2 .
\]
This also bounds the average of \(f_i\), by averaging its two factors in place of their product.

The coefficients in (6) are summable. By (4), since \(b_h\sim2^h/6\), summing through \(h\) and averaging over \(h\) multiplies the upper Cesàro bound for \(d_j/2^j\) by 12. To justify this, write the sum as the convolution with \(2^{j-h}\) for \(j\le h\), truncate at a fixed lag and then bound the tail by a geometric series. Thus (1) follows from
\[
       12\left(\frac1{16}\frac{x}{2}
              +\sum_{i\ge1}2^{-4-2i}(1-3x/2)\right)
          =\frac34\,\frac x2+\frac14(1-3x/2)=\frac14 .
\]
The argument started on an arbitrary subsequence realizing the upper limit, passing to a further subsequence for (3).

For sharpness of the code estimate, take \(P\to U,V\), \(U\to B,B\), \(B\to A,A\), and \(V,A\to P,P\). This is the [five-state diagram](section_models.md). Its fair occupation probabilities have \(x=1/3\). The indicator \(a_0\) is one on \(V,A\), and every \(a_i\) for \(i\ge1\) is one exactly on \(U,V,A\). Thus the mean of \(f_0\) is \(1/6\), and for each later \(f_i\) it is \(1/2\). The upper bound from (4) has limiting average exactly \(1/4\). This example does not show that all the permitted codewords admit lifts preserving labels at every later depth.

[The finite check](verify_orbit_rank.py) compares direct counts of feasible toggle vectors with (5)–(6) and checks the recursions for the extremal diagram. The limit argument is independent of these computations.
