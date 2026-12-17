# Packing dimension without a regularity hypothesis

16 December 2026

Let \(X\) consist of all one-sided smooth rows in the [raw prefix metric](raw_metric.md). Write \(P(n)\) for the number of their length-\(n\) prefixes and
\[
 D=1+d=\lim_{n\to\infty}\frac{\log P(n)}{\log n},
 \qquad \gamma=\frac{\log 3}{\log(3/2)}\le D.
\]
The exponent \(d\) satisfies \(\Psi(-d)=-\log 2\) for the [literal length pressure](complexity.md). Use closed-ball packing with costs equal to powers of the radius, as in the metric note.

**Theorem 1.** Every nonempty open subset of \(X\) has packing dimension \(D\) and positive \(D\)-dimensional packing measure. At the specific exponent \(\gamma\) one has the equivalence
\[
 \boxed{\quad
 \mathcal P^\gamma\text{ is sigma-finite on }X
  \iff \mathcal P^\gamma(X)<\infty
  \iff \inf_{h,\phi}\frac{|I_\phi 2|}{(3/2)^h}>0 .
 \quad}                                                          \tag{1}
\]
Here \(\phi\) ranges over all \(h\) entering colors and \(I_\phi\) applies those integrations in order. In the finite case \(D=\gamma\), length regularity holds, and
\[
           \mathcal P^D=6l^{-\gamma}\rho
\]
with \(\rho\) the canonical law and \(l\) the essential lower endpoint of the normalized empty padded lengths in the metric note. In the other case every nonempty open set has non-sigma-finite packing measure at \(\gamma\). No recurrence assumption on the classical row is involved.

## A copy of the entire space inside each cylinder

Each nonempty cylinder \([w]\) contains a bi-Lipschitz image of \(X\). First, some literal tile \(I_\phi e\), \(e=1,2\), contains the whole block \(w\). To see this, \(\rho[w]\) is positive by the trimmed derivative formula. At a canonical mark the probability of encountering an endpoint of the containing \(h\)-tile before reading \(|w|\) digits is at most \((|w|-1)(2/3)^h\) by counting offsets. This is smaller than \(\rho[w]\) for large \(h\). Write \(r\) for the offset of one resulting occurrence.

For any \(x\in X\) form \(I_e x\) starting with color \(e\), then apply \(I_\phi\), and discard \(r\) letters. This map takes \(X\) into \([w]\). Each integration preserves smoothness. On two distinct inputs sharing the first \(n\) digits and differing at digit \(n\), their images under one fixed color share exactly \(1+\sum_{j<n}x_j\) digits. In particular integrations are bi-Lipschitz. The final deletion is bi-Lipschitz on the common initial piece because the removed letters are fixed. The constants may depend on the cylinder. The same argument gives equality of the Hausdorff dimensions of the open set and \(X\), whatever that common value is.

## Why countable covers do not lower the exponent

Write \(p^s_0\) for the packing premeasure. The [critical lower count](complexity.md) gives \(p^D_0(X)>0\) by disjoint balls of radius \(1/n\) in all \(P(n)\) cylinders at once. For \(s>D\) use dyadic radius bands with charges at most \(2^{-js}\) per ball for radii in \((2^{-j-1},2^{-j}]\). Every such ball contains a precision-\(2^{j+1}\) cylinder, so the number per band is at most \(P(2^{j+1})=2^{j(D+o(1))}\). The sum over late bands tends to zero. Bi-Lipschitz embeddings preserve positivity of the premeasure since the separation condition for disjoint closed balls here is that each distance exceed the larger radius.

Taking a closure does not change the packing premeasure. Move each center from the closure into the original set by less than the radius, leaving the whole ball unchanged. By Baire's theorem every countable cover of \(X\) has a member dense in a nonempty relatively open set. At any \(s\), if \(\mathcal P^s\) is sigma-finite then \(X\) has a countable cover by sets of finite premeasure, by the definition of the packing outer measure. Hence some open set has finite premeasure. By the embedding, \(p^s_0(X)<\infty\). This also forces \(P(n)=O(n^s)\) by equal-radius packing, so \(s\ge D\).

To check **strict positivity of the measure**, a further step is needed since the open set obtained by Baire can vary with the cover. When \(p^D_0(X)\) is finite, define
\[
           m(C)=p^D_0(C)
\]
on clopen sets. This is finitely additive since disjoint compact sets are separated, and extends to a finite Borel measure by compactness. On each closed set \(F\), \(p^D_0(F)\le m(F)\) by outer approximation. In fact there is equality. Given \(\epsilon>0\), the supremum of packing costs at sufficiently small radii anywhere in \(X\) is at most \(m(X)+\epsilon\). Take a finite packing of \(F\) at such radii. Its union \(U\) is clopen. In the complementary clopen set one can pack at still smaller radii with cost arbitrarily near \(m(X\setminus U)\). This gives an upper bound on the first packing. For the required reverse bound, fix the small-radius cutoff and take arbitrarily small clopen neighborhoods \(V\supset F\). In \(V\) take a finite packing with cost at least \(m(V)-\epsilon\). The balls missing \(F\) are in \(V\setminus F\) if the radii are sufficiently small. Their total cost can be estimated using disjoint packings in the rest of \(X\), as detailed next.

For any clopen \(U\) which is the union of a finite packing with cost \(c\) at radii below the chosen cutoff, \(c\le m(U)+\epsilon\) by packing the complement as above. Apply this **once to the union** of the balls missing \(F\) in the packing of \(V\). Their cost is at most \(m(V)-m(F)+\epsilon\). The remaining balls can be recentered on \(F\) and have cost at least \(m(F)-2\epsilon\). The cutoff may be taken arbitrarily small. This proves equality on closed sets. Every countable cover can be replaced by its closures at the same cost, so \(\mathcal P^D(X)=m(X)>0\). If \(p^D_0(X)\) is infinite the Baire argument already rules out sigma-finiteness. This completes the dimension and positivity assertions for \(X\), and the embeddings give them on every nonempty open set.

## The finite case and the two length bounds

If \(D=\gamma\) and \(p^D_0(X)<\infty\), the equal-radius packings give \(P(n)=O(n^\gamma)\), hence regularity by the [inverse-moment criterion](weak_tails.md). Now [the packing formula](raw_metric.md) gives \(l>0\) and the asserted value. Conversely \(l>0\) under regularity suffices for finite packing measure by that same formula.

The condition \(l>0\) under regularity is equivalent to the uniform lower length bound in (1). Write \(A_0=4\) and \(A_{i+1}=(B_i+4)/q^{i+1}\), where \(q=3/2\) and \(B_i\) is the padded length starting at \(12\) or \(21\) after \(i\) steps. Under regularity all \(A_i\ge l\) almost surely by conditional expectation. The [seven-step embedding](weak_tails.md) puts such a padded word inside every literal output from 2 at height \(i+7\). Thus \(|I_\phi 2|\ge lq^{i+1}-4\), giving the desired uniform bound after treating finitely many early heights. Conversely a uniform lower bound on normalized outputs of 2 implies regularity by [the mass test](regularity.md). Every padded output contains the descendant of its 2. Therefore \(l>0\), the inverse-moment criterion gives \(P(n)=O(n^\gamma)\), and \(D=\gamma\).

This proves (1) since the preceding argument already excludes sigma-finiteness at \(\gamma\) when \(D>\gamma\). For \(D>\gamma\) we leave open whether finiteness at **\(D\)** is possible.

## When the canonical law is Ahlfors regular

**Theorem 2.** The following conditions are equivalent.

1. The space supports an Ahlfors \(\gamma\)-regular probability, meaning that the masses of closed balls of radius \(r\le1/2\) are between fixed positive multiples of \(r^\gamma\), uniformly over their centers.
2. The canonical law is such a probability.
3. The uniform length comparison
   \[
                c q^h\le |I_\phi 2|\le C q^h
   \]
   holds for some \(c,C>0\), simultaneously over all heights and all phase lists.
4. Both \(\mathcal H^\gamma(X)\) and \(\mathcal P^\gamma(X)\) are finite and strictly positive.

**Proof.** Under 1 the Hausdorff measure is positive by the uniform upper mass bound. The uniform lower bound gives finite packing premeasure. It also gives a bound on \(P(n)n^{-\gamma}\), hence finite Hausdorff measure by covering at fixed precision. The packing measure is positive by Theorem 1 because necessarily \(D=\gamma\). Thus 1 implies 4.

Assume 4. Theorem 1 gives the lower half of 3, \(P(n)=O(n^\gamma)\) and regularity. The [Hausdorff formula](raw_metric.md) gives \(a>0\), so the upper endpoint \(u\) for the empty padded martingale is finite. Conditional expectation gives the same uniform upper bound for every finite \(A_{h+1}\). Any literal expansion from 2 occurs inside a padded expansion of \(12\) at the same height. At each step choose the color so that the entering color at the selected descendant is the desired one. Hence \(|I_\phi 2|\le u q^{h+1}\).

Assume 3. The lower half gives regularity and \(l>0\) as before. Every padded output from a pair at height \(h\) can be included in some literal output from 2 at height \(h+7\). Indeed choose an interior unequal pair with margins of at least three in a seven-step output. The desired subsequent orientations can be set in order since the left margin at each step determines just a flip of the new color. Either initial pair suffices for the length range by reversal. Thus \(u<\infty\) and \(v\le qu<\infty\) in the metric note. Its uniform support bounds give
\[
          a\le\frac{1}{(n+3)^\gamma \rho[w]}\le b
                  \qquad (|w|=n\ge2),
\]
where \(a>0\) and \(b<\infty\). This proves 2, which implies 1. In particular the constants \(a,b\) are sharp in the limit over small radii, even at a single typical center.

## The current unconditional interval

The [independent block construction](raw_levels.md), with \(u_0=\Psi'_-(0)\) the fair log growth rate, gives
\[
 \gamma\le 1+\frac{\log2}{u_0}\le \dim_H X\le \dim_P X=1+d .
\]
The canonical row law alone gives the possibly smaller [one-sided information dimension](threshold_paths.md) \(\log3/\chi\), with \(\chi=\log q+J\). For comparison, any certified full-language discrepancy denominator \(Q\) yields the [pressure estimate](length_pressure.md)
\[
       \chi\le\log q-\tfrac12\log(1-1/(9Q^2)).
\]
Already the height-28 search gives
\[
          2.709511285<\frac{\log3}{\chi}\le\gamma,\qquad
          2.70951129135<\gamma\le\dim_H X\le\dim_P X<2.709511301 .
\]
These dimensions concern the whole language. The classical row and the set of its translates form a countable set.

[verify_metric.py](verify_metric.py) checks the strict numerical comparisons here and in the [cluster interval](raw_metric.md) using rational log bounds. It also checks the integration and deletion construction literally for every short prefix. Equality of the two dimensions without additional assumptions remains open in this argument.
