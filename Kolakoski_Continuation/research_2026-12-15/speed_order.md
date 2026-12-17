# Inclusion of supports orders the possible speeds

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots,\ S(n)=\sum_{j<n}W_j\). Suppose its bilateral hull \(X_W\) has **finitely many horizontally ergodic probabilities**. This is an assumption. The normalized run derivative \(D\) then permutes these probabilities. For such a probability \(e\), put
\[
  X_e=\operatorname{supp}e,\quad
  s_e=\text{length of its cycle},\quad
  r_e=\left(\prod_{j=0}^{s_e-1}\lambda(D^j e)\right)^{1/s_e},
  \quad \lambda(e)=\int x_0\,de .
\]
Let \(J\) exchange the two digits, \(b_e\) count the points of that cycle with \(Jg=g\), and \(z_e=b_e/s_e\).

**Theorem 1.** The following implications and limit hold.
\[
 \begin{split}
    X_f\subseteq X_e&\quad\Longrightarrow\quad
              r_f\le r_e,\qquad z_f\ge z_e,\\
    \lim_{h\to\infty}(S^h(1))^{1/h}
           &=\max_e r_e .                                          \tag{1}
 \end{split}
\]
In particular the common speed seen in prefix limits is the **largest** of the cycle speeds, even if some measures have no mass in any prefix limit.

**Theorem 2.** If \(X_f\subseteq X_e\) and both inequalities in (1) are equalities, then \(f=e\) provided no \(g\) supported in \(X_e\) has \(z_g>z_e\). Under this proviso the number
\[
                              2^{b_e}r_e^{s_e}                       \tag{2}
\]
is a Perron number, and all cylinder probabilities on the cycle of \(e\) lie in the number field it generates. This applies in particular to **every cycle maximizing \(z_e\)**.

Proofs of the permutation property and of existence of the long-chain prefix speed appear in [the finite-cycle argument](finite_cycles.md). The additional point of (1) is that a faster hidden cycle cannot be present. A small neighborhood of the fastest face of a simplex of measures is preserved by further run integrations. This suffices even if the first occurrence of a suitable word is arbitrarily far from the origin.

## 1. What an inclusion of supports preserves

Write \(e_i=D^{-i}e,\ f_i=D^{-i}f\), where the inverse is that of the permutation. At run starts the support of a differentiated law is the entire set of differentiated rows of its support. Restriction to starts is restriction to a clopen set and the map reading runs is continuous. Thus inclusion persists under \(D\), and also under its inverse by periodicity. In particular \(X_{f_i}\subseteq X_{e_i}\) at every step.

If \(Je_i=e_i\), then \(Jf_i\) is supported inside \(X_{e_i}\), so is another ergodic probability of the hull. Its derivative is \(Df_i\). Injectivity forces \(Jf_i=f_i\). Comparing over a common period gives \(z_f\ge z_e\).

## 2. A neighborhood of the fastest measures

Take \(T\) a common multiple of the cycle lengths and write \(c_g=r_g^T\). Use either the collection of all ergodic probabilities, or the subcollection supported in \(X_e\). In the second case take intervals inside \(X_e\) whose \(T\)-step expansions stay in \(X_e\) at the end of each period. Intermediate rows lie in the corresponding cycle of supports. For the first case use actual intervals and expansions in \(W\).

As an interval length tends to infinity, its empirical law approaches the simplex spanned by the corresponding collection. One can periodically repeat the finite word before forming this probability, as joining errors vanish on fixed cylinders. Choose nearest points \(\sum_g u_g g\) in the simplex using any metric for weak convergence. The coordinates of a point of this simplex are unique and continuous by ergodic decomposition and compactness. For the expanded interval use coordinates \(u'_g\). Uniformly over the allowed intervals and choices,
\[
   \frac{\text{output length}}{\text{input length}}
            =\sum_g u_g c_g+o(1),\qquad
   u'_g=\frac{c_g u_g}{\sum_j c_j u_j}+o(1).                         \tag{3}
\]
Indeed, on a subsequence with limits, reading back complete \(T\)-cuts takes the output empirical probability times the length ratio to the input probability. The unnormalized derivative \(A^T\) acts on \(g\) by \(1/c_g\). This proves (3) on every convergent subsequence, hence uniformly. This is the interval version of the [key growth calculation](sparse_to_finite.md#2-two-uses-of-the-finite-cone-of-horizontal-measures).

Let \(c=\max_g c_g\) in the chosen collection and let \(w=\sum_{c_g=c}u_g\). When there are slower laws write \(a<c\) for their largest \(c_g\). Equation (3) gives
\[
                 w'\ge \frac{cw}{cw+a(1-w)}-o(1).
\]
For any fixed \(0<\delta<1\) the fraction at \(w=1-\delta\) is strictly larger than \(1-\delta\). Thus for all sufficiently long inputs the region \(w\ge1-\delta\) is preserved by the \(T\)-step map. If there are no slower laws it is preserved trivially. Given \(1<c'<c\), choose \(\delta\) small and the length threshold large enough that the expansion ratio in this region is at least \(c'\). The length never decreases, so the same conclusion holds at every later turn. There is an interval of some fixed length \(m\) with these properties by taking a long initial segment of a row generic for a fastest law. Its word alone determines the initial empirical estimate. In the case of \(W\) it can be copied into \(W\).

## 3. Growth inside a support and growth of prefixes

In \(X_e\) the chosen \(m\)-word has probability \(p>0\) under \(e\). Sample \(e\) at a start of an \(hT\)-tile and read the ancestral \(m\) letters. Their law at the top is again that of \(e\). Their mean total length downstairs is \(mc_e^h\), since the cut intensity is \(c_e^{-h}\) and shifting the top mark preserves the induced probability. On the event of probability \(p\) from §2, the length is at least \(m(c')^h\). All intermediate supports used there are valid because the successive restrictions to starts have the prescribed derivative laws. Hence
\[
                         c_e^h\ge p(c')^h .
\]
Taking roots and then \(c'\uparrow c\) gives \(c_e=c\). This is the speed inequality in (1).

With all ergodic laws allowed, place the word of §2 at \([p,p+m)\) in \(W\). Then
\[
                   S^{hT}(p+m)\ge m(c')^h .
\]
The [prefix speed theorem under finiteness](finite_cycles.md#3-all-cycles-visible-in-prefix-limits-have-the-same-speed) gives the same limiting root at any fixed positive input, with that root equal to some \(r_e\). Taking roots proves the second assertion of (1).

## 4. When the orientation choices cannot increase

Suppose every ergodic \(f\) supported in \(X_e\) satisfies \(z_f=z_e\). By §1 the symmetric positions then coincide after alignment, for all these cycles. The same hypothesis holds for any shifted \(e_i\).

Consider a step into \(X_{e_i}\). If \(Je_i=e_i\), every parent in \(X_{e_{i-1}}\) has both orientations available, and by symmetry the orientation is fair given the whole parent under the induced law. Otherwise \(X_{e_i}\cap JX_{e_i}\) is empty. Indeed an ergodic probability \(g\) carried by a nonempty intersection would have \(Jg=g\) by derivative injectivity. This would give an extra symmetric position. With the intersection empty the orientation is determined by a common finite right window by the continuity argument of [the minimal-cycle calculation](minimal_cycles.md#1-the-two-possibilities-at-a-step). This use of the finite family of probabilities replaces minimality.

We can now use the same integer matrices as in [that calculation](minimal_cycles.md#3-an-integer-matrix-and-its-dominant-eigenvalue). Use length-\(L\) windows for arbitrarily large fixed \(L\), count one child list at determined steps and add both at free steps. The product \(M\) over \(s_e\) steps has a strictly positive vector of window probabilities for \(e\) with eigenvalue \(\gamma=2^{b_e}r_e^{s_e}\). Thus its spectral radius is \(\gamma\).

We justify strict dominance in the possible absence of minimality. Take a strongly connected block of spectral radius \(\gamma\) and any column \(v\) in that block. A positive left eigenvector on the block shows that the sum of the column of \(M^h\) is at least \(c_v\gamma^h\), with \(c_v>0\) independent of \(h\). Under the bottom probability \(e\), the fraction of sites covered by the \(hs_e\)-tiles whose top window is \(v\) is therefore at least
\[
      (r_e^{s_e})^{-h}\,e([v])\,2^{-hb_e}c_v\gamma^h=c_v e([v])>0 .
\]
Here the first factor is the intensity of starts, and the power of two averages the fair orientation lists. At each step the previous choices are determined by the parent, so conditioning on them leaves a fair step fair.

For every fixed \(A\) the sites covered by tiles of length \(\le A\) have probability at most \(A(r_e^{s_e})^{-h}\). By the two-sided ergodic theorem under \(e\), almost surely every sufficiently long interval containing the origin has a start of any specified legal \(L\)-word. The threshold can depend on the row. Thus the probability that the covering tile has no such start tends to zero. It follows that from \(v\) one reaches every state at every sufficiently large power. This holds for every column in every block of maximal radius. There can be only one such block, and it is primitive. Perron–Frobenius proves simplicity and strict dominance. Solving the normalized eigenvector equations for every \(L\) proves the number-field assertion, also at the other phases by cyclically starting the product there.

Finally if \(f\) is supported in \(X_e\) with \(r_f=r_e\), the symmetric positions coincide and \(f\) evolves by these same matrices. Take a common multiple of the two periods. The corresponding power of \(M\) has both probability vectors as eigenvectors for its simple leading eigenvalue. They agree for every sufficiently large \(L\), giving \(f=e\). This proves Theorem 2.
