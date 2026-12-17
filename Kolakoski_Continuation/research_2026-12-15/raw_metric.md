# Exact information fluctuations and the geometry of one-sided smooth rows

16 December 2026

Let \(X\) be the compact space of all one-sided smooth rows, with a cylinder \([w]\) fixing the raw prefix \(w\). Give distinct rows at longest common prefix length \(n\) the distance \(1/\max(1,n)\). Write \(\rho\) for the canonical law projected to \(X\),
\[
          q=3/2,\qquad \gamma=\log 3/\log q,\qquad
          R_n(x)=\frac1{n^\gamma\rho[x[0:n]]}.
\]
The geometry here uses the raw letters at their actual positions. The [integration tree](tree_dimension.md) has a different metric.

## The cluster interval at one origin

Use the empty and singleton padded lengths \(A_i,B'_i\) from the [information formula](information_profiles.md), including the shift by four and division by \(q^i\). Their initial means are 4 and 5. In the regular case let \(A,B\) be their respective almost sure limits. Use the extended endpoints
\[
    l=\operatorname{ess\,inf} A,\quad u=\operatorname{ess\,sup} A,
       \quad v=\operatorname{ess\,sup}B,\qquad
    a=\min(u^{-\gamma},\,2v^{-\gamma}),\quad b=6l^{-\gamma}.
\]
A negative power of zero is infinity and a negative power of infinity is zero.

**Theorem 1.** In the [regular case](regularity.md), for \(\rho\)-almost every **single** infinite row,
\[
 \boxed{\qquad
       \{\text{cluster values of }R_n(x)\}=[a,b].
       \qquad}                                                     \tag{1}
\]
This includes the endpoints in \([0,\infty]\). The interval necessarily reaches below \(0.016384\) and above \(0.204004\). If regularity fails then \(\liminf R_n(x)=0\) almost surely. Consequently the upper bound \(0.016384\) on the liminf is unconditional. No claim of genericity of the classical fixed row is used.

**Proof.** For a prefix of trimmed height \(j\) and terminal length \(e\) put \(z=(n+3)/q^j\). Then its reciprocal probability divided by \((n+3)^\gamma\) is \(2^e/z^\gamma\). In the regular case *every* prefix of positive height satisfies
\[
       l/q<z<u \quad(e=0),\qquad l/q<z<v\quad(e=1).               \tag{2}
\]
Indeed the finite probabilities are the two hinge expressions at the start of [the support theorem](profile_corners.md), using generation \(j-1\) at \(qz\) and \(j\) at \(z\). The empty and singleton martingales are uniformly integrable, hence their finite levels obey the corresponding essential bounds. Also \(A_i\le B'_i\le q A_{i+1}\) under a prefix coupling, so \(u\le v\le qu\). At \(z\le l/q\) all hinges vanish. At or beyond the stated upper endpoint the hinges are affine at their arguments, giving zero in that class by substitution of the means. All smooth cylinders have positive canonical probability.

For every rational \(z\) strictly inside either interval, the [fixed-origin theorem](threshold_paths.md) and strict positivity in the support theorem show that the lengths \(\lfloor zq^j\rfloor\) have height \(j\) and the indicated terminal length with positive natural frequency over \(j\), almost surely. Take a simultaneous full-measure event. The cluster set for \(e=0\) is therefore \([u^{-\gamma},3l^{-\gamma}]\), and that for \(e=1\) is \([2v^{-\gamma},6l^{-\gamma}]\). They overlap by \(u\le v\) and \(l\le u\). Replacing \(n+3\) by \(n\) preserves all cluster values. If regularity fails, at lengths \(\lfloor q^j\rfloor\) the centered heights tend to minus infinity in natural density by the same fixed-origin theorem. This proves the final assertion.

For the numerical comparisons, the generation-30 tables for [strong](data/strong_levels.csv) and [singleton](data/single_levels.csv) words give
\[
            l\le1001874/q^{31},\qquad
            u\ge1272571/q^{31},\qquad v\ge1129412/q^{30}.
\]
Use the conditional expectation property, with the one-step index shift for the strong tree. Inserting these bounds proves the two strict comparisons.

## Hausdorff and packing measures

Use Hausdorff costs \((\operatorname{diam} E)^s\) without a normalization factor. For packing use **closed balls charged by radius to the power \(s\)**, so that a cylinder of prescribed precision \(n\ge2\) is available at cost \(n^{-s}\) even when continuation is forced. Define the packing premeasure by the decreasing limit as the maximal permitted radius tends to zero of the supremum over disjoint balls centered in the set. The packing measure is the infimum over countable covers of the sum of these premeasures. Denote these measures by \(\mathcal H^s,\mathcal P^s\).

**Theorem 2.** Suppose that the full smooth counts satisfy \(P(n)=O(n^\gamma)\). Then \(X\) has Hausdorff and packing dimensions \(\gamma\). For every Borel set \(E\),
\[
                 \boxed{\quad\mathcal H^\gamma(E)=a\rho(E).\quad} \tag{3}
\]
If \(b<\infty\) one likewise has \(\mathcal P^\gamma(E)=b\rho(E)\). If \(b=\infty\), every set of positive \(\rho\)-outer measure has infinite packing measure. In particular the packing measure is then not sigma-finite. The packing assertions need only regularity. The condition on \(P\) in (3) is open.

**Proof.** The bound implies regularity by the [inverse-moment test](weak_tails.md). The upper box dimension is at most \(\gamma\) by the count. For the lower Hausdorff dimension use the [one-sided almost sure information dimension](threshold_paths.md). The digit bias parameter \(J\) is zero under regularity, so the exponent is \(\gamma\). More explicitly, for each \(s<\gamma\) on a set of positive probability one has \(\rho[x[0:n]]\le n^{-s}\) for all sufficiently large \(n\) with a common cutoff. Every nonsingleton set of diameter \(1/n<1/2\) lies in such a cylinder if it meets this set. Singletons have zero probability. This gives the dimension bound by summing over a cover.

By (2), at large precision \(n\) every cylinder satisfies \(n^{-\gamma}\ge a\rho[w]\). Thus the lower bound in (3) holds for any sufficiently fine cover. To get the reverse inequality first observe
\[
                       \mathcal H^\gamma\ll\rho .
\]
Indeed, for every clopen \(C\), covering it by all length-\(n\) cylinders in it costs \(n^{-\gamma}P(n)\nu_n(C)\) for every large \(n\), with \(\nu_n\) uniform. The [uniform likelihood moment](word_entropy.md) under the counting hypothesis implies \(\nu_n(C)\le K\rho(C)^\eta\) by Hölder, with constants independent of \(C,n\) and \(\eta>0\). The resulting bound for the finite Hausdorff measure extends to open sets by increasing clopen exhaustion. Outer regularity of \(\rho\) suffices for absolute continuity.

Take an open neighborhood \(O\) of \(E\). For almost every \(x\in E\), (1) supplies arbitrarily deep cylinders inside \(O\) about \(x\) with cost at most \((a+\epsilon)\) times their probability. Among these cylinders beyond a prescribed cutoff take the maximal ones under inclusion. They are disjoint and cover all such points. The exceptional set is Hausdorff null by absolute continuity, hence \(\mathcal H^\gamma(E)\le(a+\epsilon)\rho(O)\). Take the two infima.

For the packing lower bound on any set choose \(0<b'<b\). By (1) its typical points admit arbitrarily fine cylinders with cost at least \(b'\) times their probability. Taking maximal cylinders beyond a cutoff as before gives a packing of cost at least \(b'\) times the outer probability of the set. The bound survives countable covers. If \(b\) is finite, (2) gives the reverse inequality up to a factor \((1+3/n)^\gamma\) on cylinders of precision \(n\). A closed ball of small radius \(r\) is a cylinder of precision \(\lceil1/r\rceil\), so replacing \(1/n\) by \(r\) costs another factor tending uniformly to one. For any clopen \(C\), sufficiently small balls centered there stay there. Disjointness therefore bounds the packing premeasure of \(C\) by \(b\rho(C)\). Cover \(E\) by an open set and partition that set into countably many disjoint clopen cylinders to finish the proof.

## A rigidity statement without the counting hypothesis

Write \(1+d\) for the actual full-language growth exponent in [the complexity proof](complexity.md). One has \(d<\gamma\), already from \(d\le\log2/\log(4/3)\). For \(d<s\le\gamma\), **if** \(0<\mathcal H^s(X)<\infty\), then \(s=\gamma\), its normalized measure is \(\rho\), length regularity holds, \(u,v<\infty\), and \(\mathcal H^\gamma(X)=a\). The same argument identifying the measure and exponent works for finite positive packing measure.

First the left shift preserves either normalized measure \(\eta\). On a fixed first-letter piece it preserves measure, since the ratio of two small distances before and after dropping the first digit tends uniformly to one. For packing, a fixed piece is clopen and the premeasure can equivalently be computed with disjoint balls in the image subspace. In an ultrametric, balls of given radii centered in a subspace are disjoint there exactly when they are disjoint in the ambient space. The two images under the shift overlap only in rows with two predecessor letters. At length \(n\) those rows use at most \(P(n+1)-P(n)\) prefixes, by left extension of every word. Convexity gives
\[
                P(n+1)-P(n)\le P(2n)/n=n^{d+o(1)} .
\]
Thus the overlap has zero measure in either convention. For packing this follows also by summing dyadic radius bands, each costing \(O(2^{(d-s+o(1))k})\). Every row has a predecessor by compactness and left extension. Complement invariance holds by isometry.

For \(\eta\)-almost every row \(x\) the digit mean \(\lambda(x)\) exists by the horizontal ergodic theorem. For each starting color \(c\) expand the entire ray by alternating runs using \(I_c\). The local ratio of distances at \(x\) for this injection tends to \(1/\lambda(x)\). Indeed if the first discrepancy of two rays is at index \(n\), the common prefix after expansion has length \(\sum_{i<n}x_i+1\). The shorter of the two differing runs ends at that site. Deleting a first letter of the output on a fixed starting-color piece has no effect on the limiting ratio. Consequently
\[
                   \eta(I_c E)=\int_E\lambda^{-s}\,d\eta            \tag{4}
\]
for Borel sets \(E\). To justify the local scaling rule, partition the set of convergence by short intervals for the limiting ratio and by a common precision beyond which the ratios are in those intervals enlarged by \(\epsilon\). This can be done measurably by testing the common-prefix lengths. On each part the two Lipschitz inequalities compare the measures in the two directions, using small-scale covers or packings. Null sets of nonconvergence map to null sets by the global Lipschitz bound. Sum the comparisons and let \(\epsilon\) decrease to zero.

Each ray is obtained by \(I_c\) at a run start or by dropping the first site of an \(I_c\) expansion of a ray beginning with 2. This follows from a bilateral extension. The starting color is determined. Within a color the only ambiguity is an initial observed singleton, and then the remaining run-length ray has two possible predecessor letters. Its two lifts have zero measure by the dimension bound and Lipschitz continuity. Thus summation of (4) gives
\[
                 1=2\int x_0\lambda^{-s}\,d\eta
                   =2\int\lambda^{1-s}\,d\eta
                   \ge 2 q^{1-s}\ge1 .                            \tag{5}
\]
For the middle equality use stationarity and invariance of \(\lambda\); the mean of \(\lambda\) is \(q\) by complement symmetry. Strict convexity forces \(s=\gamma\) and \(\lambda=q\) almost surely.

Now (4) gives weight \(1/3\) per lift, including the shifted double lift on its domain. This determines \(\eta\) uniquely. In detail, the digit is fair, and conditional on that digit the trit for the next ancestor has each of its three values with probability \(1/3\). Given the trit the parent has law \(\eta\) conditioned on its corresponding digit, since the scale factor in (4) is constant. Iteration gives the canonical marked code. For clarity, the code determines the ray almost surely because the law on these codes is the canonical one, under which enclosing tiles extend arbitrarily far to the right. Indeed the probability of being within \(k\) sites of a right endpoint is at most \(k q^{-h}\) at height \(h\).

For finite positive Hausdorff measure, if regularity failed then \(\liminf R_n=0\) almost surely and the cheap-cylinder covering proof of (3) would give zero total measure, since \(\mathcal H^\gamma\) is now known to be proportional to \(\rho\). Thus regularity holds, and the same covering and lower bounds give \(\mathcal H^\gamma(X)=a>0\). No existence of a finite positive measure is assumed in Theorem 1.
