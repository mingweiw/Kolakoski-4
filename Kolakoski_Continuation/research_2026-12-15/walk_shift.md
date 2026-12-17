# How the walk law changes under a horizontal shift

17 December 2026 · Proposed proof for review

Let \(\nu\) be the [stationary law of a ray](walk_law.md) for the boundary walk with independently fair colors and sides. Stationarity here refers to a new integration and a new move. Write \(T\) for moving the mark one place to the right in its **present** row. The two operations have very different effects.

Let \(h\) be the entropy rate of the six-state trit process started at the mark. Let \(u\) be the [almost sure logarithmic growth rate](fair_speed.md) of a fixed word under integrations with independent fair entering colors.

**Theorem.** Almost every ray under \(\nu\) has a unique bilateral smooth extension. Under this identification the law is quasi-invariant for \(T\), is conservative and is singular to every horizontally invariant probability on smooth rows. In the convention
\[
                  \nu(T^j B)=\int_B D_j(x)\,d\nu(x),
\]
the densities \(D_j\) are almost surely positive rational numbers, determined locally on a countable partition into cylinders. For either sign,
\[
         \lim_{r\to\infty}\frac{\log\sum_{j=0}^{r}D_{\pm j}(x)}{\log r}
                       =\frac{h-\log2}{u}<1
                           \quad \nu\text{-almost surely}.             \tag{1}
\]
For the ordinary prefix probabilities on rays,
\[
          \lim_{r\to\infty}\frac{-\log\nu[x[0:r]]}{\log r}
                         =\frac{h}{u}
                           \quad \nu\text{-almost surely}.             \tag{2}
\]
This is exact dimensionality in the [raw prefix metric](raw_metric.md). The estimates apply to the random law and do not assert that the prescribed sequence is typical for that law.

## 1. Removing the one-sided ambiguity

Use the shifted cuts \(P(i)=S(i)-1\) at each integration. For a fixed depth \(n\) the initial digit and the first \(n\) trits form the address \(A_n\). This gives the [enclosing shifted tile](stopping_test.md)
\[
                       [P^n(p),P^n(p+1))
\]
with its key \(K_n\) and offset \(O_n\) from the left. Here \(p\) is the largest ancestor and the key consists of the top digit and the entering colors along the ordinary cuts from \(p\). These tiles nest. Their digit strings and the marks within them are known from the ray alone.

By the [maximum probability bound](walk_information.md), each address has mass at most \(3F_{n+1}/(2\cdot4^n)\) with \(F_1=F_2=1\). At each of \(2^{n+1}\) possible keys at most \(2k\) offsets lie in the first or last \(k\) positions. Therefore the probability of being this close to an edge is \(O(k(\varphi/2)^n)\), where \(\varphi=(1+\sqrt5)/2\). Both arms grow to infinity almost surely. This determines the full bilateral row. The extension is measurable by the same construction.

The [forward separation test](walk_words.md) proves singularity. Indeed at any depth one can condition on the upper row and the independent entering colors at the ordinary cuts. Conditional on these the sides are independent fair choices by the triangular bijection in the [endpoint calculation](walk_information.md). The walk error bound holds uniformly for each such hierarchy, and the horizontal error bound for every stationary row. Both are summable over depths. This gives disjoint sets of full probability by Borel–Cantelli.

## 2. Quotients of cylinder probabilities

In a given shifted tile, changing the offset preserves the trits strictly above depth \(n\). They concern the ray from the same top parent \(p\). Conversely, replacing the initial address by another with the same key, and keeping the upper trits, realizes that shift. The top digit is part of the key. At each integration the orientation at the ordinary cut is fixed, giving the same expansion of the upper ray. All deeper enclosing tiles containing this one also agree with their correspondingly changed offsets.

For a specified integer \(j\), choose a tile containing the mark and its translate by \(j\). This can be done on cylinders, for instance by taking the first depth for which this holds. Continue reading to the first completed \(0202\) entirely above that depth. Almost surely this is finite. On each resulting cylinder the map \(T^j\) substitutes one finite address for another through the same height, leaving the upper tail fixed. Both cylinders have positive probability by the six-state formula. After the reset their conditional tail laws agree. Thus \(D_j\) there is the ratio of the image cylinder mass to the original one. It is positive and rational. The argument can be applied in both directions, ignoring null exceptional tails since after a reset the conditional laws coincide. This proves quasi-invariance. In particular the bilateral identification works simultaneously for all integer shifts almost surely.

For an example take a top digit 1. Give the run at the **left shifted cut** color 1 in each of the next two integrations. A parent of digit 1 produces the opposite color in its shifted tile, a parent of digit 2 produces the opposite and then the run color. The successive tiles are \(1,2,21\). The two addresses in the last tile are digit 2 with trits \(10\) and digit 1 with trits \(20\). If the next four trits are \(0202\), the cylinder masses are \(3/(2\cdot4^6)\) and \(2/(2\cdot4^6)\). Thus the density for moving right from the first of these is exactly \(2/3\), whatever the continuation after the reset. The [calculator](verify_walk_shift.py) also checks the substitutions against literal run derivatives.

Write \(V_n\) for the infinite trit tail above depth \(n\). Let
\[
                  w_n(o)=\Pr_\nu(O_n=o\mid K_n,V_n).
\]
For almost every key and tail all allowed offsets have positive weights, by the same reset argument. The cylinder ratios give
\[
               D_j=\frac{w_n(O_n+j)}{w_n(O_n)}
              \qquad (0\le O_n+j<\text{tile length}).               \tag{3}
\]
Indeed on fixing any tail prefix through a reset these conditional weights are already determined.

By the six-state model the law of \(V_n\) given any initial address is bounded above by \(C\mu\), where \(\mu\) is the stationary trit law. One may take \(C\) to be the reciprocal of the least stationary state probability. This also holds after conditioning only on the key. For either random variable \(U=A_n,K_n\), let \(f_U\) be the density of the conditional tail law relative to \(\mu\), evaluated at the observed tail. Then \(f_U\le C\) and
\[
                         \Pr\{f_U<e^{-t}\}\le e^{-t}.
\]
Integrate first at fixed \(U\). Hence both log densities are \(o(n)\) almost surely. By Bayes' formula
\[
              w_n(O_n)=\frac{\nu[A_n] f_{A_n}}{\Pr(K_n) f_{K_n}},
\]
where \(\Pr(K_n)\) is the mass of the observed key. The [information rates](walk_information.md) of the two finite records are \(h\) and \(\log2\). Consequently
\[
                 -n^{-1}\log w_n(O_n)\longrightarrow h-\log2.       \tag{4}
\]

Sum (3) to the right edge including the current site. The numerator is the conditional mass at and to the right of the observed offset. Its chance to be below \(e^{-\epsilon n}\) is at most \(e^{-\epsilon n}\) by ordering the offsets. The identical estimate holds on the left. By (4) **both** sums have logarithm \(n(h-\log2)+o(n)\) almost surely. They diverge. In particular no wandering set \(B\) of positive measure exists, since the disjoint images \(T^j B\) for \(j\ge0\) would have total mass \(\int_B\sum_{j\ge0}D_j\,d\nu=\infty\). This gives conservativity.

## 3. Measuring the containing tile at a fixed end time

We show that both arms, as well as the length of the shortest prefix \(C_n\) giving \(A_n\), have logarithm \(nu+o(n)\). This step needs care because almost sure forward growth holds at a fixed **start**, whereas here the endpoint is fixed.

Use the stationary realization from independent pairs of colors and sides at all integer times. It is ergodic under the time shift. At each time the ray determines its unique row almost surely by §1. These rows form a compatible column. Integrating any bilateral extension gives the correct forward ray at the new mark, hence the unique extension there. From any fixed time and at any site chosen from that row, future ordinary expansion colors are fair and independent by triangular flips. The choices of the mark and a finite surrounding word at that time have used only the past. We can therefore apply the [forward growth theorem](fair_speed.md) simultaneously at the finitely many nearby sites needed below.

Take time zero as the endpoint. At time \(-m\) let \(i\) be the actual mark. The greedy top ancestor \(p\) of the endpoint is between \(i\) and \(i+2\). The entire shifted tile and the prefix \(C_m\) are contained in the ordinary expansion of
\[
                               [i-4,i+6).
\]
For the left end use \(P^m(p)\ge S^m(p-3)+3\), since a gap of three survives each integration with one subtraction. For the right end the stopping cut is \(Q^m(p+1)\), where \(Q(a)=S(a-1)+2\le S(a)+1\). Thus \(Q^m(p+1)\le S^m(p+4)\) by the same gap argument with the extra unit at the other end. Also \(Q\ge S\), so the prefix reaches at least the entire right arm.

Call a start time good if the expansion of the ten specified sites has length at most \(e^{(u+\epsilon)m}\) for every duration \(m\ge M\). Some deterministic \(M\) makes the probability of this event positive. By ergodicity, good start times in the negative direction have positive limiting density. For every sufficiently large \(n\) there is one at \(-m\) with \(n\le m\le(1+\epsilon)n\), by subtracting the two counting asymptotics. Both the tiles and the stopping prefixes nest. This gives the required upper rate on sending \(\epsilon\) to zero. The argument uses the fixed-end method of [the dimension estimates](raw_levels.md).

For the lower bound fix a depth \(k\) such that with positive probability the shifted \(k\)-tile of the present mark \(i\) contains \([i-4,i+4)\), possible by §1. Refine that event to require that the ordinary expansions of the two sites \(i-4,i\) both have length at least \(e^{(u-\epsilon)m}\) at every duration \(m\ge M\). For large enough \(M\) this still has positive probability. At such a start time the future mark is between \(P^m(i)\) and \(S^m(i)\). Under shifted cuts the enclosing older tile extends on the left to at most \(P^m(i-4)\) and on the right to at least \(P^m(i+4)\). Since
\[
          P^m(i)\ge S^m(i-3)+3,\qquad
          P^m(i+4)\ge S^m(i+1)+3,
\]
the two indicated ordinary expansions fit in the corresponding arms. Choose a good time \(-m\) with \((1-\epsilon)n\le m\le n-k\), using positive density again. At time zero the shifted tile of depth \(m+k\) is inside the one of depth \(n\). This supplies both lower rates. Taking countably many tolerances gives the asserted limits.

Finally \(u\ge\log(1.483)\). For instance ordinary expansions of three successive nonconstant letters gain at least one site at each step and obey the uniform affine lower bound in [the walk proof](cut_walk.md) on a smooth column. Their fair forward rate is \(u\). Hence \(0<h-\log2<u\). Sandwich a radius between successive arm lengths in (3)–(4) to get (1), using the sums already proved for each entire arm. Sandwich a prefix length between successive stopping lengths and use \(-\log\nu[C_n]=nh+o(n)\) to get (2). Repeated arm lengths cause no difficulty since the successive logarithms have the same first-order rate.
