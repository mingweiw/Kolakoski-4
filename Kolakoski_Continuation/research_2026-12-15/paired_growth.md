# Testing density on complementary words alone

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots\), let \(P_W(n)\) count distinct length-\(n\) words anywhere in \(W\), and put
\[
 q=3/2,\qquad d_0=\log 2/\log q,\qquad \gamma=1+d_0=2.70951129\ldots .
\]
Write \(\bar u\) for the interchange of 1 and 2 and \(\Delta(u)=\#_2u-\#_1u\). Define
\[
 \beta_\cap=\lim_{m\to\infty}\ \sup_{\substack{u,\bar u\text{ occur in }W\\ |u|\ge m}}
                 \frac{|\Delta(u)|}{|u|},
\]
taking the empty supremum to be zero. Positions and displacements in this definition are unrestricted.

**Theorem 1.** The following two statements are equivalent.

1. Both
   \[
         \limsup_n\frac{\log P_W(n)}{\log n}\ \ge\gamma,\qquad
                                    \beta_\cap=0.                  \tag{1}
   \]
2. Every finite smooth word occurs in \(W\), and the fraction of twos tends to one half **uniformly on all long smooth words**.

In particular (1) implies ordinary half-density for \(W\) and \(1W\). Neither test in (1) has been established asymptotically here. One may use counts in finite prefixes for the lower bound, with unrelated prefix lengths for different \(n\). One may also replace the second test by either of two tests below, one involving a common ancestor and one using a sparse selection of heights.

The point is that branching in the observed integration histories costs very little in a length-weighted sum if complementary words are balanced. A missing orientation, even if it retains the shorter continuation, costs a definite amount. An entropy estimate measures the loss from every missing pattern.

## 1. A quantitative inequality

Use the [growth exponents for actual factors](classical_complexity.md). A key of height \(h\) is the digit at a position \(p\) and the entering colors at the successive cuts
\(p,S(p),\ldots,S^{h-1}(p)\), where \(S(p)=\sum_{i<p}W_i\). Each integration replaces the current digits by alternating runs of those lengths, starting in its specified color. Let \(\mathcal B_h\) consist of the occurring keys starting with 2, and \(L_h(v)\) be the resulting length. We use
\[
 b(-s)=\lim_h h^{-1}\log\sum_{v\in\mathcal B_h} L_h(v)^{-s}
 \quad(s\ge0),\qquad H=b(0),\qquad \delta=\log2-H.
\]
The function in \(s\) is strictly decreasing, with zero \(d_W\), and \(\log P_W(n)/\log n\to 1+d_W\). These facts do not require frequency limits. The count \(H\) is also the entropy of the closed shift space of all infinite keys, since the total number of prefixes is at most \(1+\sum_{j\le h}|\mathcal B_j|\) by splitting at the first 2.

For \(p\ge0,\ 0\le x<1\) put
\[
          M_p(x)=\tfrac12\big((1-x)^{-p}+(1+x)^{-p}\big).
\]
For \(s>0,\ \alpha>1,\ \alpha s\log(9/8)\le\log2\), we claim
\[
 \boxed{\quad b(-s)\ \le\
     \log2-s\log q-(1-1/\alpha)\delta+
                    \frac1\alpha\log M_{\alpha s}(\beta_\cap/3).\quad}   \tag{2}
\]
In particular, taking \(s=d_0,\ \alpha=2\),
\[
       d_W\ge d_0\quad\Longrightarrow\quad
       \delta\le\log M_{2d_0}(\beta_\cap/3)\le0.84\,\beta_\cap^2 .   \tag{3}
\]
The last numerical estimate uses only \(\beta_\cap\le1/100\), for example from the [small interval bound](smooth_bound.md).

**Proof.** For \(v\in\mathcal B_h\), the length \(L_{h+1}\) is already determined without specifying another color. It is the sum of the digits of the height-\(h\) output. Put
\[
 X(v)=L_{h+1}/(2q^h),\qquad Z_h(p)=2^{-h}\!\sum_{v\in\mathcal B_h} X(v)^{-p}.
\]
The seed at height zero has \(X=1\). The ratio of \(X\) for a child to \(X\) for its parent is \(1+\Delta(u)/(3|u|)\), where \(u\) is the child's output word at height \(h+1\). If there are two children their outputs are complementary, both occurring in \(W\). Every large height has uniformly long outputs by geometric growth from 2. For any small \(\epsilon>0\), at all sufficiently large heights the contribution of the two children relative to the parent's contribution to \(Z_h(p)\) is at most
\[
                      M_p((\beta_\cap+\epsilon)/3).
\]
Here \(M_p\) is increasing on the nonnegative axis in its domain. For a **single** child, absence of triples gives \(|\Delta(u)|/|u|\le 1/3+O(1/|u|)\). Its relative contribution is at most
\[
                      \tfrac12(9/8+o(1))^p\le 1+o(1)
\]
at \(p=\alpha s\). The factor \(1/2\) is retained even for a node with one continuation. Thus \(\limsup h^{-1}\log Z_h(\alpha s)\le\log M_{\alpha s}(\beta_\cap/3)\). Hölder's inequality on the fair binary lists gives
\[
 Z_h(s)\le\left(2^{-h}|\mathcal B_h|\right)^{1-1/\alpha}
                                    Z_h(\alpha s)^{1/\alpha}.
\]
Since \(L_h\le L_{h+1}\le2L_h\), the left side has logarithmic rate \(b(-s)+s\log q-\log2\). This proves (2).

For the rounding in (3), \(2d_0<3.42\), and \(4\log(9/8)<\log2\). Bound \(\log M_p(x)\) by \(M_p(x)-1\). The quadratic coefficient is at most \(3.42\cdot4.42/2\). From order four on, dominate all the coefficients by those of \((1-x)^{-4}\), for a tail at most \(35x^4/(1-2x)\) when \(0\le x\le1/300\). With \(x=\beta_\cap/3\) the sum is less than \(0.84\beta_\cap^2\) if \(\beta_\cap>0\).

## 2. Completeness and missing words

A missing binary key of length \(\ell\) is forbidden everywhere in all key lists. Indeed the first child at \(S(p)\) has key obtained by dropping the first digit. Avoidance in disjoint blocks alone yields \(\delta\ge-\ell^{-1}\log(1-2^{-\ell})>0\). In particular (3) under (1) gives every key. Every finite smooth word occurs inside some literal expansion from 2 by [the forcing lemma](growth_support.md#2-any-prescribed-word-can-be-forced-somewhere). This proves completeness. Complementation preserves smoothness, so the second test in (1) now applies to every smooth word. Conversely completeness gives \(d_W=d\ge d_0\) by the [full count](complexity.md), and uniform balance gives the second test immediately.

A sharper explicit consequence of (3) is
\[
 d_W\ge d_0,\quad\text{a missing key of length }\ell
 \quad\Longrightarrow\quad
         -\log(1-2^{-\ell-1})\le\delta\le0.84\,\beta_\cap^2 .      \tag{4}
\]
To see this, count all binary lists of length \(n\) avoiding just the specified word by \(A_n\), with \(A_0=1\). Write \(B_{n+1}=2A_n-A_{n+1}\), the count making a first hit at the very end. Appending the forbidden word to an avoiding list shows \(A_n\le\sum_{j=1}^{\ell} B_{n+j}\) by stopping at that first hit. For \(F(x)=\sum A_n x^n\) this gives
\[
   F(x)\le (1+(2x-1)F(x))\sum_{j=1}^{\ell}x^{-j}
\]
for positive \(x\) inside the radius of convergence. Submultiplicativity gives \(A_n\ge\lambda^n\), with \(\lambda=\lim A_n^{1/n}\ge e^H\). Divide by \(F\) and send \(x\) up to \(1/\lambda\). For \(\lambda>1\) this yields \((2-\lambda)\lambda^\ell\ge1\), hence \(\lambda\le2-2^{-\ell}\). This last bound holds for \(\lambda=1\) as well.

## 3. A test using the spread of iterated lengths

For \(t\ge1\) let \(a_t,b_t\) be the limiting minimum and maximum of
\[
                 \frac{S^t(i+n)-S^t(i)}{n}\qquad(i\ge0)
\]
as \(n\to\infty\), respectively. The limits exist by superadditivity and subadditivity. Both are positive. We have
\[
             \boxed{\quad \beta_\cap\ \le\
                   3\,\inf_{t\ge1}\frac{b_t-a_t}{b_t+a_t} .\quad}   \tag{5}
\]
In particular the first count in (1) and \(b_t/a_t\) arbitrarily close to 1 suffice. A **single** \(t\) with a constant limiting expansion factor over translated intervals suffices with the same count, even if that factor is left unspecified. It must then be \(q^t\). The result uses translated intervals, not just the interval at the origin.

For a proof take occurrences of \(u,\bar u\) of length \(n\). Their one-step trimmed derivatives (drop exposed singleton runs) are identical. For a fixed \(t>1\) repeat up to \(t-1\) times. This gives a common ancestor word of length \(l\to\infty\), whose two actual expansions to the original level differ from the prescribed intervals at only \(O_t(1)\) sites by the endpoint rules. For \(t=1\) just use the equal lengths \(l=n\). After **one more** integration the two lengths are
\[
                 (3n+\Delta(u))/2+O_t(1),\qquad
                 (3n-\Delta(u))/2+O_t(1).
\]
Both, divided by \(l\), lie between \(a_t-o(1)\) and \(b_t+o(1)\). Taking the absolute difference divided by the sum proves (5). The constant \(t\) is fixed until after passage to long words. A bounded additive error at depth \(t\) even gives bounded absolute discrepancy throughout all complementary pairs.

## 4. An exact test on a smaller graph

At height \(h\ge1\) keep just the edges of the [phase graph](phase_flows.md) whose keys and final-color flips **both** occur in \(W\). Call the resulting graph \(G_h^\cap\). This uses true occurrence in the infinite word. A scan limited to a finite prefix gives an inner approximation to its edge set.

Let \(U_h^\cap\) and \(V_h^\cap\) be the largest absolute ratios of total discrepancy to total length around a directed, respectively signed, cycle in this graph. In the signed case a backwards traversal reverses the discrepancy but still costs the positive length. Use zero on an empty test. Also let \(B_h^\cap\) be the maximum of \(|\Delta|/L\) over its single edges of length at least \((6/5)^h\). Then
\[
          U_h^\cap\downarrow\beta_\cap,\qquad
          V_h^\cap\downarrow\beta_\cap,\qquad
          B_h^\cap\longrightarrow\beta_\cap .                      \tag{6}
\]
Thus even a subsequence tending to zero for any one of these statistics suffices for the second test of (1). Single edges of bounded length must be cut off in that last statistic. There can be singleton tiles.

Here are details of the limit argument. The intersection \(Y=X_W\cap\overline{X_W}\), with the bar denoting complement and \(X_W\) the **bilateral** hull, has maximal absolute stationary digit discrepancy equal to \(\beta_\cap\). Indeed the empirical laws of arbitrarily long paired words have stationary limits on \(Y\), by reading finite internal windows. Conversely all windows in \(Y\) occur in pairs and we may integrate the \(n\)-letter averages. If there are no arbitrarily long pairs then \(Y\) is empty and the value is zero.

Every height-\(h\) edge seen in \(Y\) is in \(G_h^\cap\). Taking a sufficiently large surrounding window recovers the marked tile, seed and colors. Complementing the window only flips the last color. Conversely for a paired edge the child path at height \(h-1\ge1\) consists entirely of paired edges, by using the two occurrences. This proves monotonicity of the cycle ratios under projection. The nonnegative circulations of stationary laws on \(Y\) prove \(U_h^\cap\ge\beta_\cap\).

If the signed upper limit is positive, project normalized maximizing signed cycles down to all lower levels and take a diagonal limit as in [the flow proof](phase_flows.md#4-two-decreasing-bounds-on-the-largest-digit-bias). The resulting invariant signed measure has total variation at most one. It is supported on \(Y\). To check this, on every sufficiently high marked partition the masses outside the paired edges are zero, and the same holds on all refinements. A fixed **forward** word is read from a high enough marked tile and its exiting colors, including across its right end. A paired edge gives that word and its complement in \(W\) by reading the two actual occurrences. Hence the variation is concentrated on rows with all forward words paired, and by shift invariance this holds at every integer position. This argument avoids imposing a left context at position zero of \(W\). Both Jordan parts are stationary on \(Y\), proving the upper bound.

Finally \(\limsup B_h^\cap\le\beta_\cap\) by definition. For the reverse inequality partition a row in \(Y\) into \(h\)-tiles. Among each three consecutive seeds is at least one 2. Its tile length is at least \(c(4/3)^h\) uniformly by the elementary growth bound. Over a long interval, ignoring two end tiles, the fraction accounted for by tiles shorter than \((6/5)^h\) is therefore at most \(O((9/10)^h)\) in the limit of long intervals. Use the single-edge bound on the rest and integrate. This proves (6).

The [finite check](verify_paired_growth.py) exercises the one-step costs, the missing-pattern bound, the projection of paired edges and the common-ancestor comparison. It cannot certify that a missing key stays absent forever.
