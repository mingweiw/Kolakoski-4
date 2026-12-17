# What the entire infinite list of integration colors leaves undetermined

16 December 2026

Use the ternary coding of a marked Kolakoski row. A trit says the current run has length one, or selects the first or second child of a double. Starting from the top and expanding down the hierarchy, a list of \(k\) trits specifies the seed, the first \(k-1\) colors, and a position among the \(L_k\) sites after \(k\) integrations. Leave the color of the last row hidden.

**Theorem.** Take independent uniform trits and reveal the seed and the **whole infinite sequence of colors**. Almost surely the conditional law of the trits is nonatomic and exact dimensional for the ternary metric, with dimension
\[
               \boxed{\quad \chi/\log 3,\qquad
                    \chi=\log(3/2)+J .\quad}                       \tag{1}
\]
Here \(J\) is the excess log growth at a canonical physical site. A ternary cylinder of length \(k\) has diameter \(3^{-k}\). The position of the selected child in the length-\(L_k\) output, numbered from 0 and divided by \(L_k\), converges almost surely to a uniform random variable independent of the entire revealed list. The list and this one real number recover all the trits up to a null set.

This is a disintegration along **a forward sequence of growing words**. The [horizontal component dimension](../background/985.md) conditions on a different object. There is no assumption about regularity of the normalized lengths or ergodicity of horizontal translation in (1).

## The finite map

Write \(t=(t_0,t_1,\ldots)\), let \(S\) drop its first trit and let \(A\) take values \(1,2,2\) in trit order. Let \(d\) take values \(0,0,1\). At stage \(i\) the marked digit is \(A(t_i)\) and its offset in its expansion is \(d(t_i)\). Start with \(v_0\) equal to the single digit \(A(t_0)\), with mark \(r_0=0\). Choose the entering color so that the expansion of site \(r_i\) has digit \(A(t_{i+1})\), then set
\[
       r_{i+1}=\sum_{p<r_i}v_i(p)+d(t_i),\qquad L_i=|v_i|.
\]
The first color is the indicated digit or its complement according to the parity of \(r_i\). The length \(L_{i+1}\) and position \(r_{i+1}\) do not require the new color.

Let \(\mathcal F_k\) record the seed and colors through step \(k-1\), with \(\mathcal F_0\) trivial. The first \(k\) trits are in bijection with such a history and an integer in \([0,L_k)\). To invert, take the digit and child index of the run covering the specified position, move to its parent, and continue. Thus, given \(\mathcal F_k\), the position is uniform, and the history has the [length-tilted law](tilted_path.md) with density \(L_k/q^k\) relative to fair bits, \(q=3/2\).

Given the true first \(i\) trits as well, the allowed positions constitute exactly the descendant interval of site \(r_i\). Its length is \(L_{k-i}(S^i t)\) because the corrected entering colors are determined by the same trits from time \(i\) onward. If \([t]_i\) is the true cylinder and \(\mu_k\) the conditional law given \(\mathcal F_k\), this proves
\[
       \mu_k([t]_i)=\frac{L_{k-i}(S^i t)}{L_k(t)}
               =\prod_{a=0}^{i-1}\alpha_{k-a}(S^a t),\qquad
       \alpha_k(t)=\mu_k([t]_1),\qquad 1\le i\le k .               \tag{2}
\]

## Taking the two limits in order

Write \(\mu\) for the conditional law given \(\bigvee_k\mathcal F_k\). Conditional probabilities on each fixed cylinder converge by martingale convergence. This applies simultaneously to all cylinders and after all shifts of the trit list. Consequently for every \(i\)
\[
                \mu([t]_i)=\prod_{a=0}^{i-1}\alpha(S^a t),
                       \qquad \alpha(t)=\mu([t]_1)>0
\]
almost surely. The positivity is at the observed trit. Its mean information is
\[
 \begin{aligned}
 E[-\log\alpha]
   &=\lim_k E[-\log\alpha_k]
     =\lim_k E[\log L_k(t)-\log L_{k-1}(S t)]\\
   &=\log q+\lim_k(I_k-I_{k-1})=\chi.                             \tag{3}
 \end{aligned}
\]
For the first equality take expectations of the entropy of the conditional three-entry vector, a bounded continuous function. In the second line \(I_k=E_{\rm fair}M_k\log M_k\), \(M_k=L_k/q^k\). The increment converges by [the entropy formula](regularity.md) and the horizontal ergodic theorem on enclosing tiles. More explicitly it is the physical expectation of the even part of \(g\log g\) at \(g=1+U_{k-1}/3\) with \(U\) the mean digit sign. It tends to \(J\) by complement symmetry and bounded convergence.

Apply the ergodic theorem to \(-\log\alpha\) on the independent trits. This gives \(-i^{-1}\log\mu([t]_i)\to\chi\). Disintegration gives this almost surely in almost every conditional probability, proving (1). In particular there are no atoms.

## A uniform coordinate

Fix \(i\) and the infinite history. Order the admissible prefixes of \(i\) trits by the position they select in \(v_i\). Descendants stay in this order. Partition \([0,1]\) in this order with lengths equal to their conditional probabilities under \(\mu\). These partitions refine with \(i\). For \(k\ge i\) the same construction with \(\mu_k\) gives exactly the descendant intervals divided by \(L_k\), by (2). Their endpoints converge at fixed \(i\). Every cluster point of \(r_k/L_k\) therefore lies in the closed limiting interval for the true prefix. Those nested intervals shrink to a single point \(U\) almost surely by (1).

Conditionally on the history, the largest interval length tends to zero. Otherwise a subsequence of intervals of size bounded away from zero, by finite branching, would give an atom. The law of \(U\) is uniform by the defining interval probabilities, or by squeezing the distribution function at the partition endpoints. This conditional distribution is the same for almost every history. The countably many endpoints have probability zero. The selected interval at every depth then recovers the corresponding trits.

[verify_thresholds.py](verify_thresholds.py) checks the bijection and the finite conditional masses. The convergence of the uniform coordinate is used in the [threshold theorem for one marked row](threshold_paths.md).

[Conditioning on the entire future](posterior.md) gives an equivalent test for a bounded second moment using only the number of positions with positive posterior probability. It also bounds the predictive effect of all bits after a finite cutoff.

[The position trees](trit_fibres.md) give the dimension of the entire set of compatible trit paths for fair colors as well as for the size-weighted law. They also give a criterion for its critical Hausdorff measure under fair colors.
