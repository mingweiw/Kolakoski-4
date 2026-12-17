# A summability test on the phase graphs

17 December 2026 · Proposed proof for review

Use the two permutations \(g_a(c v)=(3-c)g_c^a v\), \(a=1,2\), on the \(2^h\) lists of colors. With uniform probability on these lists, define
\[
       {\cal E}_h(F)=\tfrac14\sum_{a=1,2}\|F-F\circ g_a\|_2^2 .
\]
Restrict to functions odd under flipping the **last** color. Let \(\delta_{h,j}\) be the eigenvalues in increasing order with multiplicity of the associated positive operator, as in the [spectral counting test](phase_rank.md). It acts on a space of dimension \(2^{h-1}\).

**Theorem.** Suppose the law \(\nu\) of the [random walk on rays](walk_law.md) is horizontally nonergodic. For every \(0<b<3/5\),
\[
          \sum_{i\ \mathrm{large}}
              \ \max_{2^i\le h<2^{i+1}}
                     \delta_{h,\lfloor2^{b h}\rfloor}<\infty .        \tag{1}
\]
At lower ranks the following stronger sum holds for each \(0<\gamma<1\).
\[
                  \sum_{h\ \mathrm{large}}
                   \frac{\delta_{h,\lfloor 2^{b h^\gamma}\rfloor}}
                        {h^\gamma}<\infty .                          \tag{2}
\]
For each **fixed** rank \(j\), \(\sum_{h\ \mathrm{large}}\delta_{h,j}<\infty\). In (1) and (2) one may replace \(3/5\) by the actual probability \(p\) of a split in the component process.

Divergence in any one of these tests proves horizontal ergodicity of \(\nu\). We have not proved divergence. The tests use the same permutations as in the [canonical calculation](phase_information.md). The proofs here exploit fair choices of sides with no physical length weighting.

## 1. A prediction with summable successive errors

Work in the [coupling by independent pairs](walk_tail.md) of colors and sides \(\xi_t\). For time \(t\) let \(L_t\) be its component label, zero if the parent has just one child, and \(+1,-1\) for two children ordered measurably. Let \(Z_t\) be the coordinate unit vector indexed by \(L_t\). The prediction
\[
                P_h=E[Z_0\mid \xi_{-h},\ldots,\xi_{-1}]
\]
is a function of just the \(h\) ordinary colors \(Y_{-h}[h]\). Indeed they fix the column over the starting row. All choices of sides give translates in that column, and the earlier row is independent of the pairs. Write \(P_h(v)\) for this vector function of the list, and \(B_h(v)\) for the corresponding scalar prediction of \(L_0\). Flipping the last color interchanges the complementary child graphs when there is a split and preserves the only child otherwise. Thus \(B_h\) is odd.

Put \(V_h=E\|Z_0-P_h\|^2\). Since the past determines the component, \(V_h\downarrow0\), and
\[
                   E\|P_h-P_{h+1}\|^2=V_h-V_{h+1}.                 \tag{3}
\]
The two predictions are coupled by taking a uniform list \(c v\) of length \(h+1\) and using \(v\) or \(g_{3-c}^{-1}v\) equiprobably for the shorter list. In fact these are the two possibilities for the first side choice.

For any vector function \(F\) on the shorter lists, and any function \(G\) on the longer ones, write \(v'\) for this shorter choice. Conditional variance gives
\[
                   {\cal E}_h(F)\le 2 E\|F(v')-G(c v)\|^2.           \tag{4}
\]
Indeed the variance given \(c v\) is one quarter of the squared difference of the two outcomes. Both permutations preserve the uniform law. This already gives summability at rank one by (3) applied to \(B_h\), since its squared norm tends to \(p\).

## 2. Retaining earlier component labels

Write \(u(x)=x/\|x\|\) on the probability simplex of three entries, so \(u\) is \(2\sqrt3\)-Lipschitz. For \(1\le k<h\) form the odd vector
\[
           F_h^{[k]}(v)=B_h(v)
               \bigotimes_{j=1}^k u(P_{h-j}(v[h-j])) ,
\]
where \(v[l]\) is its prefix of length \(l\). Each factor uses the pairs from time \(-h\) up to the prediction of \(Z_{-j}\). Compare \(F_h^{[k]}\) with \(F_{h+1}^{[k]}\) in (4), keeping \(k\) fixed in the comparison. Nonnegative unit vectors have inner products in \([0,1]\), so the squared distance of their tensor products is at most the sum of the component squared distances. Applying (3) at each time yields
\[
             {\cal E}_h(F_h^{[k]})
                   \le48 (V_{h-k}-V_{h+1}).                         \tag{5}
\]
Here the squared scalar prediction difference costs at most twice the vector one. Separating scalar and tensor by the squared triangle inequality costs another factor two, and (4) a further two. The total squared norm of the vector function tends to \(p\), independently of \(k\).

## 3. Excluding concentration on a small subspace

We show directly that no low-dimensional subspace contains appreciable squared mass. Let \(a<p\), and take \(k\to\infty\) with \(h-k\to\infty\). For a fixed orthogonal projection \(D\) in the **coordinate space** of rank at most \(2^{ak}\),
\[
                      E\|D F_h^{[k]}\|^2=o(1)                       \tag{6}
\]
uniformly in the choice of \(D\). In particular the projection may vary with \(h\).

The actual block \(L=(L_{-1},\ldots,L_{-k})\) is from a stationary ergodic process, a factor of the independent pairs. Its entropy rate is at least \(p\) bits, by conditioning on the component one level earlier than the block and reading forward. Thus outside an event of probability tending to zero, the realized word has probability at most \(2^{-(p-\epsilon)k}\), by Shannon–McMillan–Breiman. Choose \(\epsilon>0\) with \(a+2\epsilon<p\).

Condition on the pairs. The squared coordinates of the unit tensor are the distribution of a word drawn by sampling independently from the squared entries of the normalized predictions. At coordinate \(j\) the probability of a mismatch with the true label is at most the squared distance from \(u(P_{h-j})\) to the corresponding unit vector. Hence the expected mismatch fraction is at most \(12 V_{h-k}=o(1)\). Choose a small fixed radius fraction \(\eta>0\) so that each Hamming ball of radius \(\eta k\) in the ternary alphabet contains at most \(2^{\epsilon k}\) words for large \(k\). By Markov, discarding the vector outside the ball centered at \(L\) costs \(o(1)\) in expected squared norm. Discard atypical \(L\) as well.

For a vector of norm at most one supported on this ball the squared norm after applying \(D\) is bounded by the sum of the diagonal entries of \(D\) on the ball, by Cauchy–Schwarz. A specified coordinate is in the ball with typical center with probability at most \(2^{-(p-2\epsilon)k}\). The sum of all diagonal entries is at most \(2^{ak}\). This proves (6).

View the vector function as a matrix of columns in the uniform function space. The sum of its largest \(\lfloor2^{ak}\rfloor\) squared singular values tends to zero by (6). The same bound applies to the squared mass projected onto any that many dimensions in **function space**, by the singular value decomposition. Project out the lowest eigenvectors of the odd graph operator. The remaining mass is at least \(p/2\) for large heights, so (5) gives
\[
          \delta_{h,\lfloor 2^{ak}\rfloor}
                   \le (96/p)(V_{h-k}-V_{h+1}).                    \tag{7}
\]

## 4. Summing

For (1) take \(b<a<p\), and \(k=\lfloor\theta h\rfloor\) with \(b/a<\theta<1\). Over a dyadic band the right side of (7) is bounded by a constant times the sum of \(V_s-V_{s+1}\) for \((1-\theta)2^i-1\le s\le 2^{i+1}\). Each sufficiently large \(s\) belongs to only a bounded number of these ranges. This proves (1). For (2) take \(k=\lceil h^\gamma\rceil\) and \(a=b\). Each sufficiently large \(s\) contributes to only \(O(s^\gamma)\) terms with \(h\) comparable to \(s\). The denominator absorbs this count.

For a fixed rank \(j\), take \(k\) fixed sufficiently large that \(2^{ak}\ge j\), the atypical probability and \(2^{-(p-2\epsilon-a)k}\) are sufficiently small compared with \(p\), and the ball size bound holds. The expected error from discarding distant coordinates still tends to zero as \(h\to\infty\). Thus the same lower bound \(p/2\) on the remaining mass holds for large \(h\). The right side of (7) is now summable without weights. This completes the proof.
