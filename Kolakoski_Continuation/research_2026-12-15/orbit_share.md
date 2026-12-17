# The sharp one-fifth bound for return subgroups

16 December 2026 · Proposed proof for review

At depth \(h\) let \(\Gamma_h\) be the [finite decoder group](phase_group.md). For the canonical horizontal law take the [subgroup of an ergodic sheet](orbit_products.md) of the regular group extension and write \(H_h\) for its image at depth \(h\). Equivalently take one compatible closed subgroup \(H\) in the inverse limit. The order is unchanged by the choice of conjugate.

**Theorem.** In the nonergodic case, for almost every horizontal component,
\[
 \boxed{\quad
  \limsup_{n\to\infty}\frac1n\sum_{h=1}^n
            \frac{\log |H_h|}{\log |\Gamma_h|}\ \le\ \frac15 .
 \quad}                                                            \tag{1}
\]
No assumption on the length martingale is needed. In the ergodic case the ratios are all one. In the [product theorem](orbit_products.md), under its regularity hypothesis, the nonergodic bound on the common ratio is therefore also \(1/5\).

The [one-quarter estimate](orbit_rank.md) controls the larger group that preserves all component labels. Here we use additional information about the actual two section images of each subgroup. **One fifth is sharp for closed subgroups subject to these section and parity rules**, as shown in [the construction](orbit_extremal.md). We have no realization of the example by actual components.

## 1. Information shared by the two sections

Use base-two logarithms. At each vertex of the binary tree we have a closed subgroup \(G\). Its children \(X,Y\) are the two images of its root stabilizer. In particular the joint image projects **onto** each child. This is the [section rule for ergodic sheets](../background/recurrences.md). It holds up to conjugacy, which has no effect on orders. For consistency one may start with the actual closed subgroup at the root, taking literal section images below it. All our uses of the component rules can be made simultaneously since each prescribed finite integration takes the canonical law to an absolutely continuous one.

Write \(l_t(G)=\log_2|G_t|\), with \(l_0=0\), and let \(e_G\) be 1 if \(G\) has a root swap, 0 otherwise. Put \(I_t(G)\) equal to the binary log of the index, in \(X_t\times Y_t\), of the simultaneous image of the stabilizer. Then
\[
 l_{t+1}(G)=l_t(X)+l_t(Y)+e_G-I_t(G),\qquad I_0=0.                  \tag{2}
\]
The pair of sections and root permutation specify an action. Every swap coset has the same size as the stabilizer. This proves (2). The index cannot decrease with \(t\).

A useful way to lower bound \(I_t\) is to find a common observation. Suppose a particular quantity with \(2^b\) equally likely values under the uniform law on \(X_t\) can also be read off the paired action in \(Y_t\). Then \(I_t\ge b\), by counting pairs. Our observations usually come from homomorphisms and so are uniform on their images.

Define the cost
\[
              L(G)=\sum_{t\ge1} 2^{-t-1} I_t(G).
\]
Infinite costs are allowed for now. Let \(E_j\) denote averaging over the \(2^j\) vertices at depth \(j\), and \(E\) any subsequential limit of the height averages of these distributions, used on the quantities in this proof. More explicitly, pass to a subsequence along which the left side of (1) attains its upper limit and then to a diagonal subsequence for all required bounded tests. In the resulting averages any bounded test has the same mean at parents and at a fair child. For \(E L\) use the supremum of its finite partial means.

Since \(\log_2|\Gamma_h|/2^h\to1/6\), expanding (2) gives
\[
 \limsup_{n\to\infty}\frac1n\sum_{h=1}^n
       \frac{\log |H_h|}{\log |\Gamma_h|}
                 \ \le\ 6(E e_G-E L).                             \tag{3}
\]
Indeed at height \(h\) the normalized order \(l_h/2^h\) is the sum over \(0\le t<h\) of \(2^{-t-1}E_{h-1-t}(e_G-I_t)\). The positive tail is at most \(2^{-m}\) for \(t\ge m\). Discard the negative tail and then let \(m\) grow. This proves (3) and finiteness of \(E L\). All lower estimates below are valid in this averaging convention. For example a uniform pointwise estimate involving the first \(m\) costs with error \(O((1+m)2^{-m})\) passes to the limit.

## 2. Rules and the cost at three sorts of vertices

The [parity types](mod8.md) on the nonergodic branch satisfy
\[
 P\to U,V,\qquad V\to P,P,\qquad U\to D,D,\qquad
 D\to P,P\ \text{or}\ D,D.
\]
The swap types are \(U,V\). Write \(D_0\) for a \(D\) with \(P\) children and \(D_1\) for any other \(D\). If \(x\) is the mean proportion of \(P\), the means at \(U,V,D_0,D_1\), respectively, are
\[
               x/2,\quad x/2,\quad x/2,\quad 1-5x/2 .              \tag{4}
\]

Use the [2-adic sums](phase_group.md), digit sum \(A\) and alternating sum \(B\). For a fixed-root element with sections \(u,v\), put \(r=A(u),s=A(v)\). Then
\[
 A=(r+s)/3,\quad B=s-r,\qquad e(u)=e(v),\quad B(u)+B(v)=3e(u).       \tag{5}
\]
Here \(e(u)\) is a flip bit. On a root stabilizer both sums are additive. On a subgroup of type \(P\), \(A\) is onto \(\mathbb Z_2\) and \(B\equiv c A\bmod8\) for a fixed odd \(c\). At \(U,V\) the stabilizer has \(B=0\bmod8\). These are the [modulo-eight restrictions](mod8.md). Throughout the proof use \(v_2(0)=\infty\) and \(4^{-\infty}=0\).

At depth \(t\) the action determines both sums modulo \(2^{\lfloor t/2\rfloor}\) and each of \(A\pm B\) modulo \(2^{\lceil t/2\rceil}\) by the [stabilizer calculation](phase_group.md#3-how-much-rotation-is-invisible-at-finite-depth). For the latter assertion, a change of representative can be made by multiplying on the left by an element fixing depth \(t\).

**At \(V,D_0\).** Both child groups are of type \(P\), so their alternating sums are onto and must be opposite. This costs at least \(\lfloor t/2\rfloor\) bits. Thus
\[
                            L\ge 1/3.                              \tag{6}
\]

**At \(P\).** Let \(2^k\mathbb Z_2\) be the image of \(B\) on the root stabilizer of its \(U\) child, allowing the zero subgroup for \(k=\infty\). Thus \(k\ge3\). By (5) the pair agrees in the flip and in the alternating sum after the indicated change of sign and translation. The joint observable in one section has \(2^{1+(\lfloor t/2\rfloor-k)_+}\) equally likely values for \(t\ge1\). Indeed each flip class is a translate of the stabilizer, and the residues in it are uniform. Consequently
\[
               L(P)\ \ge\ 1/2+g(k),\qquad
                 g(k)=4^{-k}/3 .                                  \tag{7}
\]
Here we used \(\sum_{t\ge1}2^{-t-1}(\lfloor t/2\rfloor-k)_+=4^{-k}/3\).

In fair averages every \(U\) has a \(P\) parent, with one \(U\) child per \(P\). We can therefore place the extra \(g(k)\) of (7) at that child with double weight. Equivalently at each \(U\) we can use \(L(U)+2g(k)\), while charging just \(1/2\) at each \(P\). The tree root contributes zero in the height averages.

## 3. A weight at each \(D\)

Put \(a(G)=\min_{g\in G}v_2(A(g))\), \(b(G)=\min_{g\in G}v_2(B(g))\) on fixed-root groups. At a \(D\) put
\[
 d(G)=\min_{g\in G,\ \pm}v_2(A(g)\pm B(g))
                 =1+\min(a(X),a(Y)).                              \tag{8}
\]
Indeed \(A-B=2(2r-s)/3,\ A+B=2(2s-r)/3\), and the matrix with rows \((2,-1),(-1,2)\) has odd determinant. Both section maps are onto.

We classify the \(D\) vertices as follows.

* At \(D_0\) the two \(P\) congruences and (5) give \(s\equiv c' r\bmod8\) for some fixed odd \(c'\). Hence exactly one of \(a,b\) is 1 and the other is at least 2. Call the case \(a=1\) type \(R\) and the case \(b=1\) type \(S\). Here \(d=1\).
* At \(D_1\) both section sums are even, so \(A\equiv B\bmod4\). Call the case \(a=b=1\) type \(M\) and all others type \(N\). At \(M\) distinguish the case \(M^*\) where both children are \(R\) and the pair \((r/2,s/2)\bmod2\) takes all four values simultaneously. The other \(M\) vertices are called ordinary.
 
These tests and weights are unchanged by conjugacy. Conjugation at a fixed-root group preserves \(A\) and can only change the sign of \(B\), and on the children it conjugates the two groups, possibly interchanging them. Assign the following weight.

| Kind of \(D\) | \(R,S\) | ordinary \(M\) | \(M^*\) | \(N,\ d=2\) | \(N,\ d=3\) | other \(N\) |
|---|---:|---:|---:|---:|---:|---:|
| \(w\) | \(1/6\) | \(1/12\) | \(9/64\) | \(1/24\) | \(1/96\) | 0 |

We will prove
\[
 \begin{aligned}
     L(U)+2g(k)&\ge (w(X)+w(Y))/2
                              &&\text{at }U,\\
     L(G)+w(G)+1/30&\ge (w(X)+w(Y))/2
                              &&\text{at }D_1.                     \tag{9}
 \end{aligned}
\]

### First line

At \(U\) the children \(X,Y\) are conjugate \(D\) groups. Their simultaneous actions have opposite \(B\)'s, and \(A\)'s equal modulo \(2^k\). Choose the sign realizing \(d(X)\). The residue of \(A\pm B\) in \(X\) agrees with that of \(A\mp B\) in \(Y\) modulo \(2^{\min(k,\lceil t/2\rceil)}\). Since the first is additive with image \(2^{d(X)}\mathbb Z_2\), this gives
\[
 I_t(U)\ \ge\ (\min(k,\lceil t/2\rceil)-d(X))_+ .
\]
Replacing the minimum by \(\lceil t/2\rceil\) in this lower estimate increases its weighted sum by at most \((2/3)4^{-k}=2g(k)\). Thus
\[
                  L(U)+2g(k)\ \ge\ (2/3)4^{-d(X)} .                \tag{10}
\]
This settles \(R,S,N\). For ordinary \(M\), opposition of \(B\) alone costs \(L(U)\ge (1/3)4^{-b(X)}=1/12\).

For \(M^*\) we use **what an observation at depth four of the child already determines**. At an \(R\) vertex its depth-three action knows \(A\bmod4\) since \(A-B\bmod4\) is known and \(4\mid B\). Hence at \(M^*\) its depth-four action knows both \(r/2,s/2\bmod2\), or equivalently both \(A-B,A+B\bmod8\) by (8). These two bits are independent and uniform. In the pairing at \(U\) the two quantities are exchanged modulo eight by (5), since \(k\ge3\). This costs two bits at \(t=4\). At \(t=6\) the pair \(A,B\bmod8\) is visible. Its image has size eight. Indeed \(r/2,s/2\) range over all of \(\mathbb Z_2^2\) since two lifts of a basis modulo two have odd determinant and the image is closed and additive. On the 16 ordered pairs of even residues \(r,s\bmod8\), the kernel of (5) consists of \((0,0),(4,4)\). Now the simultaneous \(A,B\) residues cost three bits. By monotonicity,
\[
                  L(U)\ \ge\ 2\cdot 2^{-4}+2^{-6}=9/64 .
\]
This proves the first line.

### Second line

At \(D_1\) the two \(D\) children have identical \(b\) since the paired \(B\)'s are opposite and both projections are onto. We always have \(L(G)\ge4^{-b}/3\) by the precision of \(B\). The following cases cover every pair.

* **Two \(S\).** At \(S\), \(A=0\bmod4\), so the action at depth three knows \(B\bmod4\). At depth five it knows \(B\bmod8\) as well. To check this on the kernel of the action, \(B=0\bmod4\) forces \(r\) even because \(s=c'r\bmod8\) with \(c'=3\) or 7. Hence \(A=0\bmod8\). Since \(A-B\) is known modulo eight, \(B=0\bmod8\) in that kernel. This gives \(L(G)\ge2^{-3}+2^{-5}=5/32\), enough even without \(w(G)\).
* **\(S,M\) or two \(M\), including \(M^*\).** In both cases \(L(G)\ge1/12\). In the mixed case exactly one of the section sums can be 2 modulo four. The parent is therefore \(M\) and \(w(G)\ge1/12\). For two \(M\) the parent has \(d=2\) by (8), so \(w(G)\ge1/24\), and the average child weight is at most \(9/64\). These are all remaining pairs with \(b=1\).
* **Two \(R\).** If the two bits \(r/2,s/2\bmod2\) take all four values, the parent is \(M^*\), and \(9/64+1/30>1/6\). Otherwise both bits are onto individually and must agree, since their simultaneous image is additive. They are visible at child depth three. Thus \(L(G)\ge1/8\). Here \(d=2\) gives \(w(G)\ge1/24\).
* **\(R,N\).** Exactly one section sum can be 2 modulo four, so the parent is \(M\). Its weight alone plus \(1/30\) exceeds \((1/6+1/24)/2\).
* **Two \(N\).** Unless both have \(d=2\), the child average is at most \((1/24+1/96)/2<1/30\). If both have \(d=2\) and \(b=2\), the cost \(L(G)\ge1/48\) suffices. Otherwise \(b\ge3\) and both children have \(a=2\). By (8) the parent has \(d=3\), so \(w(G)\ge1/96\), which suffices.

All uses of lower bounds from the infinite series in this proof have uniform truncation errors bounded by \(\sum_{t\ge m}(t+3)2^{-t-1}\), since only the indicated lower estimates need to be truncated. This completes (9).

## 4. Cancellation

Only \(U,D_1\) have \(D\) children. Summing (9) in fair averages therefore cancels the \(D_1\) weights and leaves \(w=1/6\) at \(D_0\). With (6), (7) and (4), we obtain
\[
 E L\ \ge\ x/2 + x/3 + x/12 - (1-5x/2)/30
            = x-1/30 .
\]
Since \(E e_G=x\), (3) gives \(6/30=1/5\), as claimed. In the ergodic case the finite subgroups are full by the [parity and Frattini argument](orbit_products.md).

Every inequality in the second line of (9) has margin at least \(1/480\) by the finite case list. In fact (3) is at most \(1/5-E\mathbf 1_{D_1}/80\). Thus equality in the height average requires the proportion of \(D_1\) to have mean tending to zero along the saturating subsequence. In particular the fair split proportion must approach \(3/5\) there. Under regularity the [vertical averaging theorem](orbit_products.md) then forces the actual stationary mass of \(D_1\) to vanish.

The [finite companion](verify_orbit_share.py) checks the residue calculations, margins and an independent construction of the extremal finite actions.
