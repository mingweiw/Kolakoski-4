# Products of the subgroups seen from different rows

16 December 2026 · Proposed proof for review

Take the group \(\Gamma_h\) of the two run decoders at height \(h\). In the phase experiment, moving through a typical two-sided row \(y\) determines a subgroup \(H_h(y)\) of \(\Gamma_h\) at its marked cut. We give a result about the size of **products** of such subgroups. The subgroups can come from different ergodic components. We also allow both digit generators between factors, without requiring that these digits occur consecutively.

There is one assumption. Suppose the [length martingale is regular](regularity.md). Equivalently, the two probability laws on color histories, fair and length weighted, are mutually absolutely continuous. This is open here. Regularity implies canonical almost sure digit half-density. Whether all horizontal components must then coincide is another question.

## 1. Statement

Use base-two logs in this paper and let \(b_h=\log_2|\Gamma_h|\). There is a constant \(\delta\in[0,1]\) and a set \(Y\) of full canonical measure with the following property. Take **any** nonempty finite list \(y^1,\ldots,y^l\) in \(Y\) and any fixed \(m\ge1\). Let
\[
  S_h=\{1,g_1,g_2,g_1^{-1},g_2^{-1}\}\cup\bigcup_{i=1}^l H_h(y^i),
  \qquad B_h=(S_h)^m .
\]
Here \(g_a\) reads the single digit \(a\) at depth \(h\). Then
\[
 \boxed{\qquad
   \lim_{n\to\infty}\frac1n\sum_{h=1}^n
       \left|\frac{\log_2 |B_h|}{b_h}-\delta\right|=0 .
 \qquad}                                                         \tag{1}
\]
The same limit holds with \(B_h\) replaced by any one \(H_h(y^i)\). Moreover
\[
                         \delta=
             6\inf_{k\ge0}\frac{1+E_\rho\log_2|H_k(y)|}{2^k}.       \tag{2}
\]
In particular, in the nonergodic case \(\delta\le1/5\) by [the shared-information bound](orbit_share.md). In the ergodic case \(\delta=1\). The countable group of the two input generators is dense by definition at infinite depth. In the nonergodic case, even adjoining any countable selection of the indicated full subgroups to those generators would still give a **Haar null** subgroup of the closed decoder group.

[A simultaneous result](orbit_hull.md) constructs a single subgroup for all the rows and determines its Hausdorff and packing dimensions.

The convergence is in mean over heights, equivalently outside a set of heights of density zero since the ratios are bounded. Taking a product with a number of factors growing with \(h\) is a distinct question.

## 2. A finite mark for an ergodic sheet

Use text order for products and right actions on color lists. On a row \(y\) with group coordinate \(g\in\Gamma_k\), the transition is
\[
                        (y,g)\longmapsto(Ty,g\,g_{y_0}).
\]
The product of the canonical row law with uniform group measure is stationary. Let \(F_k(y)\) be the ergodic law of the orbit starting at \((y,1)\). Since the group is finite this is defined for almost every \(y\) and, by left translation, \((y,g)\) has ergodic law \(gF_k(y)\) simultaneously for all \(g\). In particular
\[
          H_k(y)=\{g:gF_k(y)=F_k(y)\},\quad
          F_k(y)=g_{y_0}F_k(Ty).                                  \tag{3}
\]
This is the component subgroup in the [finite phase extension](../background/recurrences.md), expressed at the actual starting mark. We use \(H_0=\{1\}\). Its order depends only on the horizontal component, by (3). Projection to any earlier level maps \(H_k(y)\) into the corresponding earlier subgroup.

We need a finite-valued measurable version of the mark with the same stabilizer. Order probability measures by their lists of cylinder probabilities, lexicographically, and in each finite group orbit assign ranks in this order to the distinct measures. Let \(c_k(y)\) list the ranks of \(gF_k(y)\) over \(g\in\Gamma_k\). Left translation on measures by \(s\) acts on the list by \((s c)(g)=c(gs)\). This finite action is equivariant and
\[
                     \operatorname{Stab}(c_k(y))=H_k(y).
\]
In particular the transport equation in (3) holds for \(c_k\).

Let \(I_u y\) be the row after integration at the \(j\) colors of \(u\), marked at the original cut's image. For \(s\in H_{j+k}(y)\) write \(s|_u\in\Gamma_k\) for its section on the last \(k\) bits over \(u\). Then
\[
                 c_k(I_u y)=s|_u\, c_k(I_{us}y).                   \tag{4}
\]
Indeed the two joint orbits from \((y,1)\) and \((y,s)\) have identical empirical laws at depth \(j+k\). At a state \((z,g)\), form the row \(I_{ug} z\) with group coordinate \(g|_u\). Follow it over the sites of the first expanded tile before the next driver step. This is exactly the section recursion, since \((gg_a)|_u=g|_u(g_a|_{ug})\), and the second factor reads the expanded tile. The lengths are positive and bounded for fixed \(j\). Integrating a cylinder test over this entire interval and dividing by the mean length gives identical empirical output laws. All finite output tests use only finitely many driver letters and the group coordinate. Thus \(F_k(I_u y)=s|_u F_k(I_{us}y)\), proving (4). The same argument without the group coordinate proves that \(s\) preserves the component labels at every earlier vertex. In particular \(H_h(y)\subset K_h(y)\) in the [rank argument](orbit_rank.md).

For the digit generator at a row starting at \(a\), the corresponding formula is
\[
                  c_k(I_u y)=g_a|_u\,c_k(I_{ug_a}Ty).                \tag{5}
\]
This time we just move through the expanded run list. All formulas can be taken on a single full-measure set, since there are countably many levels and choices and the integrations at fixed colors have absolutely continuous row laws.

## 3. Two vertical comparisons

Write \(P\) for averaging over the two possible integrations at the origin's cut. When applied to a function of the component alone it averages the two children, with repetition in the nonsplit case. Under regularity, \(J=0\) and the component means are almost surely \(q=3/2\). Hence \(\sigma=\tau\), and under this probability on components \(P\) is the transfer operator of the [exact parent map](../background/985.md). The child weights are precisely fair. Also each of the fixed-seed length laws \(Q_a\) in [the common-list theorem](common_orbits.md) is equivalent to the fair list law \(U\).

**Averages of orders.** For any integrable component function \(f\), almost everywhere
\[
                 \frac1n\sum_{j<n}|P^j f-E f|\to0.                 \tag{6}
\]
Indeed exactness gives \(P^j f\to E f\) in \(L^1\), since composing this difference with \(D^j\) gives a reverse martingale difference from the mean. For \(j\ge t\) use \(|P^j f-E f|\le P^{j-t}|P^t f-E f|\), apply the pointwise ergodic theorem for a positive probability-preserving contraction and take \(t\to\infty\). Equivalently for a fixed integrable test, \(P^j\) averages its value at vertical time \(j\) given the initial component in the stationary child chain. The ergodic theorem there and conditional expectation give the same Cesàro conclusion for bounded tests, followed by truncation. We will use (6) on a countable family.

**Comparison at the cuts.** For any two rows \(y,z\) in a common full-measure set and any fixed \(k\),
\[
 \frac1n\sum_{j<n}
       U\{u:c_k(I_u y)\ne c_k(I_u z)\}\longrightarrow0 .            \tag{7}
\]
At depth \(j\) use the first \(j\) color bits of \(u\). Here the comparison is between finite marks which need not be invariant under changing the origin. The following transport argument handles that issue.

In the [forward trit construction](tilted_path.md), condition on the top digit and select the first site of its first run. This event has positive probability for either digit. The future trits from index 1 on are still independent and uniform. Couple the two rows using those same future trits. They produce the same color list with law \(Q_1\), since after the first step the marked site is the common leftmost letter. At every later step the marked site is inside the common expansion from this letter, at the same offset from the cut. The two marked rows at time \(j\) thus agree on the digit and the first \(j-1\) trits. All letters passed from each cut to the mark are identical.

For each finite-valued \(c_k\), approximate it in probability under the stationary marked law by functions of the digit and a fixed finite number of trits. The time average of each error indicator converges almost surely to its integral by the two-sided trit ergodic theorem. This remains true on conditioning as above. By Fubini, outside a single null set of top rows it holds for almost every forward sequence, for the countably many approximations. For two such rows the mismatch at the marks therefore has time average zero. By (3) the transport back to the cut is the same bijection for both, so the disagreement indicators at the cuts are identical to those at the marks. These latter comparisons at the cuts depend only on the color list and the two rows. Thus the assertion holds almost surely under \(Q_1\), then under \(U\) by regularity. Integrating gives (7).

## 4. A single subgroup

Set \(l_k(y)=\log_2|H_k(y)|\) and \(v_k=(1+l_k)/2^k\). At depth one the root has at most two images. For a given root permutation (4) allows at most \(|H_{k-1}(I_i y)|\) choices in each of the two sections. This gives
\[
                           v_k\le P v_{k-1}.
\]
In particular \(E v_k\) decreases to some \(\beta\), and \(d_k=P v_{k-1}-v_k\ge0\) satisfies \(\sum_k E d_k=1-\beta\), since \(v_0=1\). Almost surely
\[
                \frac1n\sum_{h<n}|v_h-\beta|\longrightarrow0 .     \tag{8}
\]
For the details expand \(v_h=1-\sum_{k=1}^h P^{h-k}d_k\). For the first \(M\) losses, (6) gives mean absolute convergence to the sum of their integrals. In the average over \(h<n\), the remaining terms are bounded above by
\[
                \frac1n\sum_{i<n} P^i\left(\sum_{k>M}d_k\right).
\]
The pointwise ergodic theorem gives the integral of that tail in the limit. It tends to zero with \(M\). This proves (8) and gives (2) because \(b_h/2^h\to1/6\).

## 5. No increase of the limiting ratio under fixed products

Take a reference row \(y^1\). For each fixed \(k\), (4) and (7) show that every \(s\in H_h(y^i)\), \(h=j+k\), satisfies
\[
                 c_k(I_u y^1)=s|_u\,c_k(I_{us} y^1)                 \tag{9}
\]
outside a fraction of depth-\(j\) inputs with Cesàro average tending to zero. The bound is uniform over \(s\). A mismatch at either endpoint suffices to cover all failures, and \(u\mapsto us\) is a permutation. For \(g_1,g_2\) choose two fixed admissible rows starting with the respective digits, also taking their shifts in the full-measure set. Use (5) and (7). Inversion leaves the error fraction unchanged. For a product the fractions add as upper bounds by the section rule. Thus (9) holds for each element of \(B_{j+k}\) with at most a fraction \(\epsilon_j\) of exceptions, where \(\epsilon_j\) has Cesàro mean tending to zero. The exceptional inputs can depend on the product.

First specify the prefix action at cost at most \(b_j\) bits. Specify a mask of exceptions with \(2^j\) more bits. At each remaining input \(u\), (9) places the section in a coset with at most \(2^{l_k(I_u y^1)}\) elements. At each exception allow the entire group \(\Gamma_k\). As the action and sections determine the element, this gives
\[
        \log_2 |B_{j+k}|
        \le b_j+2^j\big(1+P^j l_k(y^1)+\epsilon_j b_k\big).         \tag{10}
\]
For fixed \(k\), divide by \(2^{j+k}\), apply (6) and take the upper Cesàro mean. The result is at most
\[
                       2^{-k}(1/6+1+E l_k).
\]
Let \(k\to\infty\). This tends to \(\beta\). The reverse inequality follows since \(B_h\) contains \(H_h(y^1)\). The mean nonnegative difference of their normalized log orders therefore tends to zero, and (8) proves (1).

If the canonical law is ergodic, all components have one child and the first-bit extension is ergodic. At every depth the regular group extension has full subgroup as well. Indeed the root flip and the digit sum modulo two generate the characters of \(\Gamma_h\) to the group of order two for \(h\ge2\), by the [two-generator calculation](haar_words.md). A proper subgroup lies in an index-two subgroup. Its character would yield a measurable transfer for the corresponding increment, by (3) or by the two cosets in the ergodic sheet. This is excluded for all three nonzero parity increments on the ergodic branch by the [parity test](mod8.md). At height one only the root flip is needed. Thus \(\delta=1\).

Finally, if the law is nonergodic, (1) with \(\delta\le1/5\) implies \(|B_h|/|\Gamma_h|\to0\) along a subsequence. The inverse-limit subgroup associated to a row consists of elements whose projection at every \(h\) belongs to \(H_h(y)\). Products of bounded length from finitely many of these compact subgroups and the generators therefore have Haar measure zero. Take a countable union. This proves the last assertion without assuming that such a product is ever itself a subgroup.
