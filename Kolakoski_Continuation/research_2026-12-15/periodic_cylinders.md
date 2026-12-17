# Exact local information for balanced periodic hierarchies

16 December 2026 · Proposed proof for review

Use the [periodic laws and component chain](periodic_spectrum.md), with bounded interval errors, period \(t\), and rational product of the mean digits \(\Lambda=a/b>1\) in lowest terms. Thus \(b=2^k\). Take the projection of a bilateral row to the forward ray. The cylinder \([w]\) specifies \(|w|\) consecutive digits from the origin.

**Theorem.** For almost every ergodic component \(e\) of each \(\mu_i\),
\[
 \boxed{\quad
   \lim_{n\to\infty}\frac{-\log e([x[0:n]])}{\log n}
        =\frac{\log a}{\log\Lambda}
        =1+\frac{\log b}{\log\Lambda}\quad(e\text{-almost every }x).
       \quad}                                                       \tag{1}
\]
The same limit holds for the block entropy divided by \(\log n\), including the Rényi block entropies of every order from one to infinity. Every \(n\)-cylinder has mass at most \(C_1 n^{-\log a/\log\Lambda}\) with a common \(C_1\), including for the mixtures \(\mu_i\). Consequently their supports require at least a constant times \(n^{\log a/\log\Lambda}\) distinct length-\(n\) words.

The pointwise assertion concerns each component with its own cylinder probabilities. A mixture over many components may carry additional information. In the [prefix metric](raw_metric.md), (1) is exact dimensionality at dimension \(\log a/\log\Lambda\).

## 1. Upper bounds on cylinder mass

Fix a typical bottom component \(e\) and trace its unique chain of parents by differentiation. Let \(H=th\). At \(H\)-cuts the mean physical tile length is \(\Lambda^h\). Every particular key, consisting of the top digit and \(H\) entering colors, has conditional probability at most \(b^{-h}\) there. Indeed, [the exact fair count](periodic_spectrum.md) gives \(kh\) steps at which the color conditional on the entire then-parent is fair. Conditioning on earlier ancestors and higher cuts does not change this since those data are functions of the then-parent. At the other steps use the upper bound one.

For expansions along the component chain we have
\[
              P(l-C')\le |I|\le P(l+C'),\qquad C'=3C,              \tag{2}
\]
where \(P\) is the product of the corresponding means, \(C\) is the common input error and \(I\) is the expansion of an interval of \(l\) digits. This is the geometric summation in [the offset argument](periodic_balance.md). In particular all \(H\)-tiles have length at most \((1+C')\Lambda^h\). Those with seed 2 have length at least \(c\Lambda^h\) with \(c>0\) independent of \(h\). Indeed the length from seed 2 grows uniformly to infinity by the [elementary tile growth estimate](complexity.md). Use a fixed initial number of steps making the width greater than \(C'+1\), then apply (2) to the remainder.

Take the largest \(h\) with \(5(1+C')\Lambda^h\le n\). Discarding one partial tile, at least three complete tiles are present in any \(n\)-window. Some top seed among them is 2, by absence of triples. Its tile has length comparable to \(n\). For a given raw \(n\)-word, only a bounded number of (key, offset) pairs at this height can describe a complete seed-2 tile of length at least \(c' n\) inside it. This is the [bounded reconstruction lemma](classical_complexity.md), with the fixed positive lower fraction \(c'\) in place of \(1/4\). The same proof bounds the number of disjoint candidates per group by \(1/c'\), rounding up. Each pair requires a cut at a specified site with a specified key, an event of probability at most \(\Lambda^{-h}b^{-h}=a^{-h}\). A union bound proves the asserted uniform cylinder estimate, enlarging the constant for small \(n\). This gives the lower limit in (1).

## 2. Using predictions through all ancestors of a single site

To prove the upper limit we give a code with few corrections for almost every site at all sufficiently large scales. Fix a residue of the bottom row, say zero. Sample \(e\) from the ergodic decomposition of \(\mu_0\) and \(x\) from \(e\). Let \(\nu\) be this joint law. Write
\[
                     T(e,x)=(De,\text{parent of }x)
\]
where the parent is marked at the digit whose run contains the current mark. Denote its \(j\)-fold image by \(\nu_j\). The map is defined on the whole marked smooth hierarchy using the unique run decomposition.

The law \(\nu_j\) is dominated by \(1+C'\) times the joint law obtained by sampling a component of \(\mu_{-j}\) and then an ordinary site there. Indeed the expectation of a nonnegative test at the ancestor is computed by averaging it at a \(j\)-cut, weighting by the actual tile length divided by the mean length. This is the partition into tiles and shift invariance, and (2) bounds the ratio. At a cut the unweighted parent law and component law are exactly the claimed ones. The same domination applies when the color for the first integration toward the bottom is retained, using the ordinary start law of the child component for comparison.

In particular the measures \((T^{mt})_*\nu\) are uniformly dominated by \((1+C')\nu\). The following consequence will be useful. For each bounded measurable \(f\), the averages of \(f(T^{mt}(e,x))\) over \(m\) converge almost surely under \(\nu\). In fact the Cesàro averages of the pushed measures have a weak-star cluster point of their densities in \(L^\infty(\nu)\), giving an invariant probability \(\nu_*\). This convergence along a subnet tests **all** bounded measurable functions. Apply the pointwise ergodic theorem under \(\nu_*\). The exceptional set of failure of convergence is invariant under \(T^t\), so its \(\nu\)-mass is exactly its \(\nu_*\)-mass. Alternatively the same argument uses a subsequence, since \(L^1(\nu)\) is separable. No invariant distribution of a uniformly marked site was assumed.

At a child mark, look in its parent row. For each parent site within a fixed distance \(K\) of the parent mark consider the radius-\(R\) graph prediction of [the color proof](periodic_spectrum.md). Test its predicted entering color against the actual orientation there, obtained from the marked run color by alternation. At a fair step declare no errors for this test. Let \(f_R\) be the indicator that at least one prediction in this neighborhood is wrong. It is measurable in the child component and row. These are the same predictions on cylinders used in the color proof, with a fixed tie convention.

The time averages of \(f_R(T^j(e,x))\) along all \(j\ge0\) exist almost surely by applying the last paragraph to the \(t\) residue classes. Their expectations under \(\nu\) tend to zero as \(R\to\infty\). Indeed for any \(j\), use the preceding domination for the parent of the mark, with its color retained at depth \(j+1\). In that start law the error probability is at most \((2K+1)\) times the averaged single-site prediction error, uniformly tending to zero by periodicity of the component marginals. Pass to the time averages by bounded convergence. Thus along a fixed subsequence of radii the limiting error proportions tend to zero almost surely, by taking a summable sequence of expectations.

## 3. Decoding without knowing every intermediate offset

Take \(n_h=\lfloor\Lambda^h\rfloor\). From the ancestor at depth \(H=th\), take a word of \(2L+1\) letters centered at its mark. Let \(\delta\) be the distance of the original bottom mark from the left end of this whole expansion. Record the top word and the nonnegative integer \(\delta\), which has \(O_L(\Lambda^h)\) possibilities by (2). The bottom expansion covers the desired \(n_h\) letters as long as \(L>C'+2\).

During decoding we know the current expanded word. Suppose \(j\) integrations remain, with product of means \(P\). Let \(u\) be the index in the current word of the site ancestral to the bottom mark. The expansions of the prefixes of lengths \(u\) and \(u+1\) bracket \(\delta\). Hence (2) gives
\[
                      |\lfloor\delta/P\rfloor-u|\le C'+2 .
\]
Fix \(K=\lceil C'+2\rceil\) in §2. Choose \(L>R+K+C'+3\). There are at least \(L\) sites of margin on each side of \(u\), because all letters have nonempty images. Thus the predictor at the **known** index \(\lfloor\delta/P\rfloor\) is available from the current word. At a graph step transport its answer to the left endpoint by alternation and correct the answer if necessary. Every actual correction requires the error indicator of §2 at the corresponding child mark. At a fair step record the color itself, using \(kh\) bits in total. From the bottom component the decoder knows all preceding components by \(D\), hence also the predictions, the means and the fair schedule. The decoder need not know the true site \(u\).

Fix \(0<\eta<1/2\). For almost every pair \((e,x)\) some fixed \(R\) in the subsequence gives at most \(\eta H\) corrections for all sufficiently large \(h\). For fixed \(e,R,L\) the number of words recovered with at most this many corrections is at most
\[
                  O_L(\Lambda^h)\,2^{kh}\,2^{H h_2(\eta)},          \tag{3}
\]
where \(h_2\) is binary entropy in bits. This uses the ordinary binomial bound on subsets of the \(H\) steps. The fixed top-word cost is included in the constant.

For a typical \(e\), the \(e\)-mass of words in that list of individual probability less than \(a^{-h}2^{-H(h_2(\eta)+\eta)}\) is \(O_L(2^{-\eta H})\). Sum over \(h\) and apply Borel–Cantelli, then intersect over the countably many \(R,L\) and a sequence of positive \(\eta\) decreasing to zero. This proves the upper limit in (1) along \(n_h\). Nested cylinders and \(\log n_{h+1}/\log n_h\to1\) fill in the other lengths.

## 4. Block entropies

The number of smooth \(n\)-words is polynomially bounded by [the elementary ancestor cover](iterated_range.md) or [the complexity theorem](complexity.md). If it is at most \(C_2 n^A\), the chance of a length-\(n\) word of probability below \(n^{-u}\) is at most \(C_2 n^{A-u}\). This gives uniform integrability of normalized information for \(n\ge2\). Taking expectations in (1) proves the Shannon entropy statement. For orders from one to infinity use monotonicity between Shannon entropy and minus the logarithm of the largest cylinder probability, and the bound from §1.

For the classical word all these conclusions are conditional on the presence of such balanced laws in its hull. An exponent for a law need not equal the exponent for the entire language.
