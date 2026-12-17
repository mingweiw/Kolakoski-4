# Conditional counts on the twos up to the binary scale

16 December 2026 · Proposed proof for review

Use \(q=3/2,\ G(i)=S(i)-1\) for \(i\ge1\) and the parity lists \(Z_h(i)\) of \(i,G(i),\ldots,G^{h-1}(i)\). These lists follow the starts of [padded primitives](completion.md). Ordinary lists along \(S\) are treated in [moving clocks](moving_clocks.md).

For \(t\ge2\) take only the twos among the indices \(1,\ldots,t\) in \(W\). Let \(m(t)\) be their number and \(U_h(t,z)\) their counts by \(Z_h=z\). Define
\[
   A_h(t)=\max_z\frac{|U_h(t,z)-m(t)/2^h|}{\sqrt{1+t/2^{h+1}}}.
\]
The centering uses the **observed** number of twos. Fix \(0\le\theta<1/2\). The following conditions are equivalent with no change in exponent.

1. The [ordinary count error](word_parity.md) satisfies \(D_*(X)=O(X^\theta)\).
2. The [alternating count test](word_parity.md) satisfies \(P(X)=O(X^\theta)\).
3. Uniformly in \(1\le h\le\lfloor\log_2 t\rfloor\), \(A_h(t)=O((q^h t)^\theta)\).

Consequently the bounded version and the subpower version each pass in both directions. For subpower tests the factor \(q^h\) can be removed, since \(t\le q^h t\le t^{\log_2 3}\). The hypothesis on \(A_h\) places no condition on any label of length exceeding the number of full binary scales of the sample. No one of the three bounds is asserted here for the actual sequence.

## 1. Controlling the clock

The first two conditions are equivalent by the parity transfer. Either the first or the third gives
\[
          2S(t)-3t=O(t^\beta),\qquad \beta=1/2+\theta.
\]
For the first use the digit 2. For the third, height one bounds the difference of the counts of twos at even and odd indices in \(1,\ldots,t\) by \(O(t^\beta)\). The corresponding alternating sum of **all** the digits differs by at most one. The sum over \(0,\ldots,t-1\) is exactly the digit imbalance at \(S(t)\), and these endpoints have gaps at most two. Thus in both directions \(m(t)=t/2+O(t^\beta)\). Replacing the center by \(t/2^{h+1}\) changes \(A_h(t)\) by at most \(O(t^\theta)\).

Uniformly in \(h\ge0\),
\[
                         G^h(t)=q^h(t+O(t^\beta)).                  \tag{1}
\]
Indeed \(|G(s)-qs|\le C s^\beta\). While \(G^i(t)\le2q^it\), the sum of the absolute increments of \(q^{-i}G^i(t)\) is at most
\(C2^\beta t^\beta\sum_{i\ge0}q^{i(\beta-1)-1}\).
For all sufficiently large \(t\) this is below \(t/2\), closing the induction. For bounded \(t\) use monotonicity and the estimate at a fixed large starting value. This includes the fixed point 1.

## 2. Matching the cutoffs

For \(h\ge1\) and the word \(B\) of the [tree from 2](single_tree.md) indexed by \(z\), the identity is
\[
                       U_h(t,z)=C_B(G^h(t)+1).
\]
Its probability is \(p_h=1/(2\cdot3^h)\). At that physical cutoff \(n\), we have
\[
 \left|np_h-\frac{t}{2^{h+1}}\right|
    =O\!\left(\frac{t^\beta}{2^{h+1}}\right),\qquad
 1+np_h\asymp 1+\frac t{2^{h+1}}.
\]
After normalization the first error costs \(O(t^\theta)\). Hence condition 1 gives condition 3.

Conversely, at \(n>1\) choose the greatest \(t\ge1\) with \(G^h(t)<n\). Then \(G^h(t)<n\le G^h(t+1)\). The same two estimates hold by (1) at both endpoints. For bounded \(t\) the number of starts and expected count are both bounded. For large \(t\), \(q^h t\asymp n\). Condition 3 therefore controls the required count whenever \(h\le\lfloor\log_2 t\rfloor\). Above that height project the label onto its first \(\ell=\lfloor\log_2 t\rfloor\) bits. The count is at most \(O(1+(q^\ell t)^\theta)=O(n^\theta)\), with expected count at most a constant. This covers all heights including the extreme tail. The initial cutoff and the singleton are immediate from the digit bound. Apply the single-tree theorem to get condition 1.

## 3. A stronger range from estimates in driver units

Suppose the third condition holds with the smaller bound \(A_h(t)=O(t^\eta)\), \(0\le\eta<1/2\). This implies convergence in total variation for ordinary windows of length \(\lfloor n^\alpha\rfloor\) for every
\[
              0<\alpha<
       \frac{1-2\eta}{1-2\eta\log_3 q}\,\frac{\chi}{\log3}.           \tag{2}
\]
Indeed for \(h\le c\log_3 n\) with \(c<(1-2\eta)/(1-2\eta\log_3 q)\) we have \(t\asymp n/q^h\) and \(t/2^h\to\infty\) uniformly. The relative error in a tree cell at that height is bounded by a constant times
\[
               n^{\eta-1/2}(\sqrt3/q^\eta)^h=o(1).
\]
The identity (3) of the single-tree proof uses only the same height and one lower at the same physical cutoff. It gives \(o(1)\) relative error for both remaining seeds in this range.

For a word completed with shift \(r\) at such a height, \(r\le1/p_v\le 2\cdot3^h=o(n)\). Apply the count estimate at \(n-r\), increasing \(c\) slightly within the strict inequality if necessary, and use the one-site correction in the completion theorem. The relative error still tends uniformly to zero. Finally choose \(c>\alpha\log3/\chi\) and use the [typical tile argument](sharp_windows.md). This proves (2).

## 4. Exact invariance under one-site changes of cut

The test in this note works unchanged with \(i,S(i),\ldots,S^{h-1}(i)\). In fact the two arrays of counts agree **up to a permutation independent of the sample and of the seed**, with the same set of input indices. This statement includes the signs at an additional level subject to a possible sign change per box.

More generally let two integer paths start at \(p_0=r_0=i\ge1\) with
\[
             p_{j+1}=S(p_j),\qquad r_{j+1}=S(r_j)+\epsilon_j ,
             \qquad \epsilon_j\in\{-1,0,1\}.
\]
Each choice can be fixed in advance or given by a common deterministic rule using the parity lists seen through level \(j\). Then the map from the parity list of \(p\) to the parity list of \(r\) is an automorphism of the binary tree.

Keep the signed direction and actual finite intervening word between the two cuts, initially empty. Its length gives the parity difference of \(p_j,r_j\). Between \(S(p_j),S(r_j)\) the new intervening word is its literal integration, starting with the color specified by the parity of the smaller cut. Now adjust the second endpoint by \(\epsilon_j\). An inward step removes an extreme site. An outward step appends or prepends a site whose digit is known since \(S(r_j)\) starts a run of known color and the preceding site has the opposite color. The same rule applies when the cuts coincide. All indices remain positive since \(S(i)-1\ge i\) for \(i\ge1\).

Thus the parity at step \(j\) changes by a bit determined by **earlier** parities. This constructs a compatible permutation at every height with a unique inverse, bit by bit. In particular one may switch between the three cut rules in [the moving cuts calculation](split_maps.md) along the way. For \(\epsilon_j=-1\) the intervening word at the next level is a single initial site followed by the integration of the old word. This special case gives a simple check on the permutation.

For any **fixed schedule** of offsets the permutation also conjugates the two input actions with their letters fixed. Write \(c=2-(r_j\bmod 2)\), \(\bar c=3-c\). To advance over digit \(x\) at the current shifted cut, toggle that parity and pass the following strip to the next row.

| Offset | \(x=1\) | \(x=2\) |
|---|---|---|
| \(-1\) | \(\bar c\) | \(\bar c\,c\) |
| \(0\) | \(c\) | \(c\,c\) |
| \(1\) | \(\bar c\) | \(c\,\bar c\) |

Indeed the two next-row cuts are \(S(r_j)+\epsilon_j\) and \(S(r_j+1)+\epsilon_j\). These delimit a run, or a run shifted one site in either direction. Moving over the strip digit by digit uses the remaining schedule in the higher rows. The same offsets must apply to the two cuts for this argument.

To see the identity on an arbitrary entering list, integrate a row locally around a cut, specifying each next row's initial color freely. Give the current row either input letter at the cut. The rule for the intervening word works on both this cut and its successor using those same local rows. Advancing the unshifted lists gives the [ordinary action](plain_clocks.md), and advancing the shifted lists gives the table, including (2) in [the single-tree proof](single_tree.md) for the constant \(-1\) schedule. Local rows can be taken doubly infinite at each finite depth. Smoothness is unnecessary for this conjugacy. The [extended finite tests](verify_tree.py) include 109,696 checks on input letters, lists and schedules.

All statements about suprema of box discrepancies therefore apply to any such one-site convention. Switching the index sample from \(1,\ldots,t\) to \(0,\ldots,t-1\) in the ordinary convention adds an absolute endpoint error of at most two to any centered count.
