# Odd-distance pairs and a test uniform over smooth rows

15 December 2026

The [earlier complement test](../background/883.md) compares two terminal colors. Before that last integration the comparison is between two copies of exactly the same type at an **odd distance**. We use this observation inside complete tiles, and charge losses over disjoint height ranges. This allows the fraction paired at any one step to tend to zero. The first test uses only a dictionary of finite tiles. The second tests just the classical row.

In an oriented \(h\)-tile \(\theta\) of length \(L_\theta\), let \(n_{z,0}\) and \(n_{z,1}\) count the offsets of each local \(k\)-address \(z\) at even and odd positions respectively, numbering positions from zero. Put
\[
 C_{h,k}(\theta)=
 \frac{2}{L_\theta}\sum_z\min(n_{z,0},n_{z,1})
  =1-\frac{1}{L_\theta}\sum_z|n_{z,0}-n_{z,1}|,
 \qquad 0\le k<h .
\]
This is the largest fraction of sites that can be paired disjointly with a site of the same short address at odd distance. A common translation of all offsets leaves it unchanged. Complementing the last color also leaves it unchanged.

## A characterization of unique ergodicity

Choose \(\ell>1\) such that digit sums on every smooth interval of length \(n\) are at least \(\ell n-O(1)\), uniformly. One can take \(4/3\) from absence of triples, or \(3/2-1/(2Q)\) from a completed [interval calculation](smooth_bound.md). Fix \(0<\tau<1\). Define the finite minimum
\[
 B_{h,k}(\tau)=\min\{ C_{h,k}(\theta): L_\theta\ge\tau\ell^h\}.
\]
A tile this long exists since the mean length over all types is \((3/2)^h\). Short types must be dealt with, since a sequence of singleton expansions can leave length one at every height.

**Theorem.** The two-sided smooth shift is uniquely ergodic if and only if there are intervals \([k_i,h_i]\) with disjoint interiors, \(0\le k_i<h_i\), such that
\[
 \boxed{\quad \sum_i B_{h_i,k_i}(\tau)=\infty .\quad} \tag{1}
\]
This conclusion includes uniform convergence to the canonical frequencies on all smooth intervals, hence ordinary half-density for both fixed words. For example a bound \(B_{h_i,k_i}(\tau)\ge 1/i\) eventually on a disjoint family would suffice. The necessary estimates on an infinite family remain unproved.

### Proof of sufficiency

Let \(e\) be any ergodic invariant probability on smooth rows. Suppose it has a period-two factor. Write \(f(Tx)=-f(x)\) with \(f\) taking values \(1,-1\). Let \(F_h=E_e(f\mid z_h)\) be the predictor from the marked \(h\)-address. On the offsets of any fixed oriented \(h\)-type it has the form
\[
 F_h(\theta,j)=(-1)^j a_\theta .
\]
Indeed translation from the first site to the specified offset preserves the conditional probabilities and changes \(f\) by this sign. The offsets are conditionally uniform.

The density of \(h\)-cuts is at most \(\ell^{-h}\). To check this, the expansion of \(m\) consecutive letters through \(h\) levels has length at least \(\ell^h(m-c/(\ell-1))\) if \(c\) is the allowable one-step additive loss. Apply this to consecutive complete tiles in a long interval and take the limit for fixed \(h\). In particular the probability of a tile of length less than \(\tau\ell^h\) at a uniform site is at most \(\tau\). Also, for any fixed radius \(b\), the chance of seeing an \(h\)-cut within that radius is at most \((2b+1)\ell^{-h}\). The increasing marked addresses recover the row almost surely, and \(E_e F_h^2\uparrow1\).

Inside one \(h\)-tile take a maximizing disjoint matching in \(C_{h,k}\). On a matched pair \(F_k\) takes the same value \(t\) and \(F_h\) takes opposite values. The two squared errors sum to \(2t^2+2a_\theta^2\). Thus
\[
 \begin{aligned}
 E_e F_h^2-E_e F_k^2
 &=E_e|F_h-F_k|^2\\
 &\ge E_e(C_{h,k}F_h^2)\\
 &\ge B_{h,k}(\tau)(E_e F_h^2-\tau).
 \end{aligned} \tag{2}
\]
The first equality is the projection identity. At sufficiently large \(h\) the last parenthesis is at least \((1-\tau)/2\). The left sides sum to at most one over intervals with disjoint interiors. Condition (1) rules out the factor.

It follows that **no** ergodic row law on this shift has a period-two factor. The parent at run starts of any ergodic law is itself ergodic. Its two-color extension \((y,b)\mapsto(Ty,1-b)\) with independent fair color is ergodic, since an invariant function odd in the color would give a period-two factor of the parent. Any joining at the starts with the same parent marginal is absolutely continuous with respect to this finite extension. By invariance and ergodicity it is that fair extension. The child is consequently complement symmetric. Apply this at each ancestor. Every row law in the chain has mean \(3/2\), and the fair integration rule gives probability \(1/3\) times the parent probability of the trimmed derivative for an allowed cylinder of length at least two. Iteration, with singleton probability \(1/2\) and empty probability one, identifies the unique canonical law. Empirical interval limits give the asserted uniform conclusion.

### Proof of necessity

Under uniqueness the canonical law is ergodic and cannot have a period-two factor. Such a factor would give two distinct invariant graph lifts at run starts, and hence two distinct stationary children by suspension with the digit lengths. The lifts can be recovered from their children by parsing full runs. Therefore \(T^2\) is ergodic under the unique law. It is uniquely ergodic as well. For any \(T^2\)-invariant law the average with its translate is \(T\)-invariant, so both summands equal the \(T^2\)-ergodic canonical law.

For fixed \(k\), local addresses are readable in finite collars. Their even and odd offset frequencies converge uniformly to the same limits on all long intervals by unique ergodicity of \(T^2\). The same conclusion applies to the formal finite tiles used here. One can extend the top digit to the right by a smooth driver beginning with it and integrate with the specified colors. If windows in such one-sided extensions violated the claim, their empirical limits, disregarding the bounded collars, would give a second \(T^2\)-invariant probability on bilateral smooth rows. Thus \(B_{h,k}(\tau)\to1\) as \(h\to\infty\) at each fixed \(k\). Choose the intervals successively, each with minimum at least \(1/2\). This proves necessity.

## A finite estimate for the classical word alone

Use the complete prefix \(J_N\) of length \(M\) from [the averaging test](averaging.md). Weight each complete \(h\)-tile in it by its length divided by \(M\). For finitely many intervals \([k_i,h_i]\subseteq[0,N]\) with disjoint interiors, suppose
\[
 C_{h_i,k_i}\ge b_i
 \quad\text{outside a fraction }\eta_i
 \text{ of the physical length of }J_N .
\]
There is no need to know which terminal orientation is more common, since \(C\) is unchanged by the flip.

Start with any function \(g\) bounded by one on marked \(l\)-addresses, \(l\le\min k_i\). On each full \(j\)-tile, \(j\ge l\), average the signs times \(g\) with the sign at offset \(t\) equal to \((-1)^t\). Write the average as \(a_\theta\) and put \(E_j\) equal to the length-weighted mean of \(a_\theta^2\). These are squared norms of successive projections onto functions that alternate within each tile. Indeed on the fixed finite interval \(J_N\) the subspaces allowing a different amplitude for each tile are nested and decreasing. Projecting gives the stated average. Because the expansion of a type is fixed, the value on each offset after projecting at height \(k\) depends only on its \(k\)-address. As in the matched-pair calculation,
\[
 E_{k_i}-E_{h_i}\ge E(C_{h_i,k_i} a_\theta^2)
 \ge b_i(E_N-\eta_i),
 \qquad E_N\le\frac{1+\sum_i b_i\eta_i}{\sum_i b_i}
 \quad\text{if }\sum b_i>0. \tag{3}
\]
Here the squared norm decreases, in contrast to the increasing prediction norms in (2).

By Cauchy–Schwarz on the full \(N\)-tiles and a single remaining tile, for \(D_N/3\le n\le D_N\),
\[
 \frac1n\left|\sum_{t<n}(-1)^t g(z_l(t))\right|
 \le 3\sqrt{E_N}+\frac{3\cdot2^N}{D_N}.
\]
In particular if \(\sum b_i\to\infty\) and \(\sum b_i\eta_i=o(\sum b_i)\) for such lists as \(N\to\infty\), the word has all canonical frequencies. One can discard intervals starting below any fixed \(l\), at bounded cost. To see the conclusion, every fixed cylinder can be approximated by a function of the marked \(l\)-address, outside the sites near \(l\)-cuts, whose upper density tends to zero. Thus every parent cylinder in \(W\) has equal even and odd occurrence frequencies in every subsequential prefix limit. On integrating the parent, the starting color is determined by that parity, giving the fair color conditional on the parent. Use this for the successive parent prefixes, all prefixes of \(W\). The same fair integration argument as above applies. For the digit result alone take \(g\) to be the digit divided by two and use \(\Delta(W[0:S(n)])=\sum_{t<n}(-1)^t W_t\), since the run colors start with 2.

The count in (3) concerns matches inside **growing** upper tiles. The [earlier fixed-distance restriction](../background/888.md) limits a strategy that would require the same bounded source range at all heights. No such restriction on distances is imposed here.

## A test using just seed 2 on a set of heights

We can dispense with the length cutoff if the test works sufficiently often. Let \(b_{h,k}\) be the minimum of \(C_{h,k}\) over the seed-2 types alone, with no length condition. Suppose that for one \(0<\alpha<1\) there is a set \(S\) of heights with
\[
 \liminf_{H\to\infty}\frac{|S\cap[1,H]|}{H}>1-\log_2\ell
\]
and that
\[
 b_{h,\lfloor\alpha h\rfloor}\ge\frac{c}{\log(2+h)}
 \qquad(h\in S)
 \tag{4}
\]
for some \(c>0\). Then the full smooth shift is uniquely ergodic. More generally one may replace the right side by any nonnegative decreasing sequence \(c_h\) with \(\sum c_h/h=\infty\). The allowed lower density is about \(0.4151\) for \(\ell\) close to \(3/2\).

To verify this, under an ergodic law write \(L_h\) for the length of the tile at the mark and \(p_h\) for the probability its seed is 2. Then
\[
 \sum_{h=1}^H p_h\ \ge\ E\log_2 L_H
 \ \ge\ -\log_2 E(1/L_H)\ \ge\ H\log_2\ell . \tag{5}
\]
For the first inequality condition on a tile of height \(h\). The conditional expectation of \(\log_2(L_h/L_{h-1})\) is zero if the seed is 1. Otherwise it is the binary entropy of the relative lengths of its two children, at most one. Sum and use \(L_0=1\). Jensen proves the second inequality and \(E(1/L_H)\) is the cut intensity, giving the last one.

If an ergodic law had a period-two factor, put \(v_h=1-E F_h^2\to0\) as in (2). Retain only the seed-2 terms there. With \(k=\lfloor\alpha h\rfloor\),
\[
 \sum_{h\ge1}\frac{b_{h,k}}{h}(p_h-v_h)_+
 \le\sum_{h\ge1}\frac{v_k-v_h}{h}<\infty .
\]
Indeed a decrement \(v_{j-1}-v_j\) is charged only at \(j\le h<j/\alpha\), where the sum of \(1/h\) is bounded independently of \(j\). By (5), \(\sum_{h\in S,\ h\le H}(p_h-v_h)_+\) grows at least linearly. Partial summation now contradicts (4) or its generalization. As before, this excludes a period-two factor for every ergodic law and proves the claim. No such infinite set of estimates is known here.

## Integer calculation

[odd_pairs.cpp](odd_pairs.cpp) stores a seed minus one in bit zero and the entering colors minus one in bits 1 through \(h\), from top to bottom. It fixes the last color to 1 and runs over every seed-2 type. For a specified short depth \(k\), let \(a_\theta\) be the number of even starts minus the number of odd starts of each oriented \(k\)-type \(\theta\) in one enclosing tile. All the offsets of \(\theta\) have the same absolute difference. The number of unpaired sites is exactly
\[
 \sum_\theta L_\theta |a_\theta|.
\]
On descending one level, add \(a_\theta\) to the first child's signed count and, for seed 2, add \((-1)^{L_{\rm first}}a_\theta\) to the second child's count. This gives all the shorter tests without starting the scan anew. The total length at the retained representatives is \(2\cdot3^{h-1}\) for \(h\ge1\). Indeed the seed-1 tiles, with both last colors, have exactly the preceding height's total mass. The [raw table](data/odd_pairs.csv) records the total paired length, the number of representatives with no pairs, and the least ratio and its smallest witness key. All ratio comparisons use cross multiplication.

[verify_odd_pairs.py](verify_odd_pairs.py) checks each minimizing witness by constructing all physical offsets with their actual trits. It also enumerates every type by that method at small heights. For example, at \(h=20,\ k=7\) exactly 244 representatives have zero coverage. At \(h=21,\ k=7\) none do. The minimum is \(12/2520\) at key 532773. The total paired fraction in the latter sample is \(2923131216/6973568802\), much larger than the minimum.

The [bounds for long tiles](data/odd_bounds.csv) use \(\tau=1/2,\ \ell=3/2-1/480\), requiring only the small \(Q=240\) certificate. A seed-1 tile drops its first singleton expansion without changing the physical word, reducing to a smaller-height tile. Continue to the first seed 2, or a single site. Let \(j_0\) be the smallest level whose [maximum length](data/tile_bounds.csv) can reach the cutoff, taking level zero if a singleton can do so. When \(k<j_0\), the last \(k\) integrations and the marked \(k\)-addresses survive the reduction. Thus \(\min_{j_0\le j\le h}b_{j,k}\) gives a lower bound on \(B_{h,k}(1/2)\). When \(k\ge j_0\) we simply record zero. The seed-2 minimum alone need not be a lower bound for an arbitrary long tile at the same height.

### Height 26

The last four rows at \(k=9\) show when the first positive minimum occurs in this part of the scan. Representatives below have seed 2 and fixed final color.

| \(h\) | Representatives with no pair | Least paired fraction | First minimizing key |
|---:|---:|---:|---:|
| 23 | 16,060 | 0 | 37 |
| 24 | 584 | 0 | 7,717 |
| 25 | 0 | \(46/13679\) | 3,275,045 |
| 26 | 0 | \(812/20660\) | 36,724,233 |

Thus every one of the \(2^{25}\) representatives at height 26 contains odd-distance matches of 9-addresses. Their pooled paired fraction is \(667741270176/1694577218886\). At this same height, \(B_{26,8}(1/2)\ge46/5705\). For depth nine the reduction at \(\tau=1/2\) gives only zero. Increasing the cutoff gives a positive result for **both** seeds,
\[
                  B_{26,9}(19/20)\ge 46/13679.
\]
Indeed \(34485<(19/20)(3/2-1/480)^{26}<34706\) excludes every seed-2 tile through height 24, leaving just the last two rows. These are finite guarantees. The [independent check](verify_odd_pairs.py) reconstructs the 224 minimizing witnesses and exhausts all seed-2 representatives through height ten with literal addresses.
