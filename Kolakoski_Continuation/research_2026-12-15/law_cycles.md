# Counting by ergodic lifts and finite cycles

16 December 2026 · Proposed proof for review

Apply the [variational formula on row laws](law_pressure.md) to the bilateral hull of \(W=221121\ldots\) or the full smooth language. Write \(D\) for the run derivative on horizontal probabilities, \(J\) for complement, \(\lambda(e)=\int x_0\,de\), \(q=3/2\), and \(\mathcal E\) for the set of horizontally ergodic laws on the chosen space. Use \(P_X(t)\) for the logarithmic rate of length moments **summed over keys**, including the count, as in that formula. These rates are not logarithms of digit frequencies.

## 1. An exact growth formula starting from one ergodic probability

For \(e\in\mathcal E\), define functions
\[
 T_0(e)=1,\qquad
 T_{n+1}(e)=\lambda(e)^t
        \sum_{\substack{f\in\mathcal E\\Df=e}} c(f)T_n(f),
 \qquad c(f)=1+{\bf1}_{Jf=f}.
\]
Every sum has at most two distinct terms. Over an ergodic parent the two-color system at starts has one ergodic law using fair colors or two laws on complementary graphs, according to whether the parent lacks or has a measurable period-two factor. See [the parity argument](law_atoms.md#2-how-often-can-an-ancestor-be-symmetric). Keep only those lifts in the chosen hull. Each parent has at least one such lift. In the classical case expand lengths in copies of increasingly long typical parent words and take a limiting empirical probability. All its ergodic components differentiate to the chosen parent by extremality.

**Theorem 1.** For \(t\le0\) or \(t\ge1\),
\[
              \boxed{\quad P_X(t)=
               \lim_{n\to\infty}\frac1n\log\sup_{e\in\mathcal E}T_n(e)
               =\inf_{n\ge1}\frac1n\log\sup_{e\in\mathcal E}T_n(e).\quad}   \tag{1}
\]
The starting ergodic probability can depend on the horizon. This proviso matters on a nonclosed set of ergodic probabilities.

For the proof, the suprema are submultiplicative by composition. The sum starting at \(e\) is a particular tree in [the simultaneous realization argument](law_pressure.md#4-realizing-an-entire-tree-of-choices-at-a-single-site), counting a symmetric child twice. Thus the rate is at most \(P_X(t)\).

For the reverse direction start with any fixed depth-\(n\) tree of **possibly mixed** probabilities allowed in that argument, with root \(\eta\). Its sum over leaves is \(\sum_w G_w^t\), where \(G_w\) is the product of the mean digits at steps \(0,\ldots,n-1\) along the path. Write \(\sigma_\eta\) for a horizontal ergodic decomposition. Replace the root by a random \(e\sim\sigma_\eta\). For a step to \(\xi\) with \(D\xi=\eta\), choose an ergodic lift \(f\) of \(e\) by the conditional distribution of \(f\) given \(Df=e\) under \(\sigma_\xi\). The parent marginal for this conditioning is
\[
                 D_*\sigma_\xi(de)=\frac{\lambda(e)}{\lambda(\eta)}
                                                  \,\sigma_\eta(de). \tag{2}
\]
Indeed differentiation of a mixture weights by reciprocal mean run length at the parent. The measures in (2) are equivalent, so the conditioning works almost surely. For a branch to \(J\xi\) use \(Jf\) simultaneously. If \(Jf=f\) these are the two formal choices in \(c(f)\). All choices remain in the hull with probability one.

Write \(G'_w\) for the corresponding product along the ergodic path. Weighting the initial sampling by \(\lambda(e)/\lambda(\eta)\) gives exactly \(\sigma_\xi\) at the next step. Repetition of (2) gives \(E G'_w=G_w\), with the weighted endpoint decomposition equal to the specified one after normalization. The sampled branches inject into the tree counted by \(T_n(e)\). Jensen therefore gives
\[
                  \sum_w G_w^t\le E\sum_w (G'_w)^t
                                      \le\sup_e T_n(e).
\]
Use this in the [path entropy argument](law_pressure.md#5-from-an-invariant-distribution-to-the-pressure-bound) for an optimizing distribution. It gives \(nP_X(t)\le\log\sup_e T_n(e)\) for each \(n\), proving (1). No interchange of the supremum over \(e\) with the limit is needed.

## 2. Exact formulas when the ergodic laws are finite

In the classical case suppose \(\mathcal E\) is finite. Differentiation permutes it by surjectivity. On each cycle \(C\) put
\[
   \ell_C=|C|,\qquad b_C=\#\{e\in C:Je=e\},\qquad
   H_C=(b_C/\ell_C)\log2,\qquad
   r_C=\left(\prod_{e\in C}\lambda(e)\right)^{1/\ell_C}.
\]
Every node now has one ergodic lift in the hull. Formula (1) yields
\[
 \boxed{\begin{aligned}
 P_X(t)&=\max_C(H_C+t\log r_C) &&(t\le0\text{ or }t\ge1),\\
 H&=\max_C H_C,\qquad
 d_W=\max_C\frac{H_C}{\log r_C},\qquad
 \tau_W=\min_C\frac{\log3-H_C}{\log r_C}.
 \end{aligned}}                                                    \tag{3}
\]
Here \(P_W(n)=n^{1+d_W+o(1)}\) and the canonical probability of the length-\(n\) words in \(W\) is \(n^{1-\tau_W+o(1)}\). The independent [lower bound from a single cycle](complement_criterion.md#3-the-extra-factor-in-the-word-count) is thus exact in the exponent after maximizing. Different cycles may optimize different quantities. It is not assumed that every cycle occurs in a prefix limit.

In a proper language, \(b_C\le\lfloor\ell_C/2\rfloor\) by (4) of [the atom argument](law_atoms.md). Since each of those \(b_C\) means is \(q\), any common lower bound \(a\) on the remaining means gives \(d_W\le\log2/\log(qa)\). In the full language each law has its complement in the same space. Injectivity of \(D\) would make **all** ergodic laws symmetric. Repeated normalized fair lifting then gives \(\rho\) at every node. Thus under finiteness and completeness the stationary law is unique, giving uniform convergence on long intervals for every word by compactness.

Under finiteness, \(H=0\) is equivalent to morphicity. If \(H=0\), there is no symmetric law on a cycle. An arbitrarily long complementary pair would give an ergodic probability supported in the intersection with the complemented hull. Its complement would also be present, so the two laws would be equal by injectivity of \(D\). This contradicts (3). The converse follows immediately from the [morphic criterion](complement_criterion.md) and the finite number of keys. These statements about finiteness do not extend automatically to countably many laws.

## 3. A uniform limit at a single depth

Now allow any number of ergodic probabilities, but suppose that for some \(k\ge1,\ M>1\)
\[
          S^k(i+n)-S^k(i)=Mn+o(n)\quad\text{uniformly for }i\ge0 ,
                       \qquad S(n)=\sum_{j<n}W_j.                  \tag{4}
\]
Use \(r=M^{1/k}\). Then
\[
       P_X(t)=H+t\log r,\qquad
       d_W=H/\log r,\qquad \tau_W=(\log3-H)/\log r                 \tag{5}
\]
in the two pressure ranges of (1). In fact all seed-2 lengths have log length \(n\log r+o(n)\) uniformly at height \(n\), simply by iterating (4) on growing segments. This proves the rate for the seed-2 sums at every real order. The other seed adds at most \(1+\sum_{j\le n} B_j(t)\) using the seed-2 sums \(B_j(t)\), which suffices in the positive range.

There is a stronger bound from the locations at which the mean can equal \(q\). Given \(a\le\lambda\le b\) on the hull let
\[
 j_*=\max\{0\le j\le k:\ q^j a^{k-j}\le M\le q^j b^{k-j}\}.
\]
Then
\[
                          H\le \frac{j_*}{k}\log2 .                \tag{6}
\]
Indeed the frequency of \(k\)-cuts under any stationary law \(\eta\) is \(1/M\). At occurrences inside \(W\) the gaps between cuts are at most \(2^k\) and (4) gives that count uniformly on long intervals. The count is local up to a bounded collar, so passes to the hull. Equivalently
\[
                  \prod_{i=1}^k\lambda(D^i\eta)=M .
\]
Every law has a preimage. This is true by the earlier argument for ergodic ones, and the image of \(\mathcal M\) is compact convex by normalized linearity. Thus the product also holds starting at zero and \(\lambda(D^k\eta)=\lambda(\eta)\) for every \(\eta\). When both \(\eta\) and \(J\eta\) are allowed, equality of their derivatives forces their means equal, hence both are \(q\). Consequently at most \(j_*\) of the \(k\) steps admit entropy in the two-point formula (including a symmetric law). Apply stationarity or count the branching steps of the ergodic tree. This proves (6).

If \(j_*=0\), the language cannot contain arbitrarily long complementary pairs by the same intersection argument. Thus \(W\) is morphic, a stronger conclusion than just zero entropy of the lists. If \(M\ne q^k\), at least one level per \(k\) is excluded from branching. More precisely
\[
        M\ne q^k\quad\Longrightarrow\quad
        d_W\le \frac{(k-1)\log2}{(k-1)\log q+\log a}<d_0 .
\]
Use \(M\ge q^{j_*}a^{k-j_*}\) and monotonicity in \(j_*\). No automatic or morphic hypothesis is needed in (4).

## 4. When ergodic components suffice even at infinite time

Under (4) one may optimize the [law formula](law_pressure.md) over \(D\)-invariant probabilities **supported on \(\mathcal E\)**. In particular the optimum is attained there, despite the possible failure of closedness of \(\mathcal E\).

Take an admissible \(\pi\) and sample \(\eta\sim\pi,\ e\sim\sigma_\eta\). Advance both by \(D\) for \(j=0,\ldots,k-1\), and mix these \(k\) joint distributions equally. The resulting joint law is invariant. Indeed the law at \(j=k\) equals the law at zero by (2) and the fixed product over \(k\) steps. Its first marginal is \(\pi\), and its second is an invariant probability \(\pi'\) on \(\mathcal E\). Both \(\chi\)'s equal \(\log r\) by the product identity.

Given the **current** law \(\xi\) in the first coordinate at time \(j\), the conditional distribution of the second is
\[
   \frac{w_j(f)}{w_j(\xi)}\,d\sigma_\xi(f),\qquad
       w_j(f)=\frac{M}{\prod_{\ell=1}^{k-j}\lambda(D^\ell f)} .
\]
To check this, for any initial \(\eta\), applying the linear derivative \(A^j\) and normalizing gives
\[
     \sigma_{D^j\eta}
       =(D^j)_*\left[
            \frac{\prod_{\ell=1}^j\lambda(D^\ell\eta)}
                 {\prod_{\ell=1}^j\lambda(D^\ell e)}\,d\sigma_\eta(e)
                       \right].
\]
For \(D^j e=f\) the denominator equals \(w_j(f)\) by the product over \(k\) steps. The numerator equals \(w_j(\xi)\) with \(\xi=D^j\eta\). Taking the pushforward without the displayed weight thus gives the claimed conditional law, independently of which initial \(\eta\) led to \(\xi\). For example at \(j=1\) the density is \(\lambda(f)/\lambda(\xi)\), in agreement with (2).

The kernel commutes with complementation whenever both laws are allowed, since the product in the definition of \(w_j\) starts at the common derivative and ergodic decomposition respects \(J\). Extend it to the complements of all remaining laws by conjugating with \(J\). Mixing the \(k\) kernels gives an equivariant probability kernel from \(\pi\) to \(\pi'\), and therefore from the symmetrization of \(\pi\) to the symmetrization of \(\pi'\). Data processing gives \(I(\pi')\le I(\pi)\). Applying this to a maximizing \(\pi\) proves the assertion.
