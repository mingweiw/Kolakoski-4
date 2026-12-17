# Fractional address moments and growth of the iterated prefix sums

A fractional address count can put the possible Kolakoski mean extremely close to the center, even when the exponent stays far below one. In particular a subexponential square-root moment on the sparse scales of the [prefix-sum criterion](https://chatgpt.com/space/page_9303fc22a2d881919a41741571fede00) forces every existing mean to lie within $2.117\cdot10^{-9}$ of $3/2$. The hypothesis remains open. The partial result below leaves a one-sided interval for every fixed exponent strictly below one.

Write $W=221121\ldots$, $S(x)=\sum_{0\le i<x}W_i$, $q=3/2$, $D_h=2\cdot3^h$. On the prefix $I_N=[0,D_N)$, with uniform probability $P$, let $n_h$ count copies of the sampled site's digit and first $h$ ancestor trits in the site's aligned $D_h$-block. Put $K_h(p,N)=E_P n_h^p$.

For $0<p\le1$ write
$$
 a=p^{-1}-1,\qquad
 r=\frac{4403}{3\cdot27627163},\qquad
 c(a)=\log\frac{(1+r)^{-a}+(1-r)^{-a}}2.
$$
The constant $r$ uses [Rao's depth-33 interval bound](https://www.arthy.org/kola/kola.php) for smooth words. Any valid substitute for that bound works as well.

Suppose for some $\delta>0$ and each $\epsilon>0$ in arbitrarily long intervals of consecutive indices $i$ at least a fraction $\delta$ satisfy
$$
 \log\limsup_{N\to\infty} K_{2^i}(p,N)\le \epsilon 2^i.
$$
Then uniformly in all integers $x\ge1$,
$$
 q e^{-p c(a)}-o(1)\le \left(\frac{S^{\circ m}(x)}x\right)^{1/m}
 \le q+o(1)\qquad(m\to\infty).
$$
If $S(x)/x$ has a limit, the same two bounds hold for the limit. For this last claim one can even replace the limsup by a single common prefix per index interval, with all heights at most $N/2$.

At $p=1/2$ the lower bound is $q\sqrt{1-r^2}$. At $p=1$ it is exactly $q$. For fixed $p$ the loss in the exponent starts at $(1-p)r^2/(2p)+O_p(r^4)$. The [earlier fractional-moment inequality](https://chatgpt.com/space/page_c220d5e6f9148191b5f4fe314f5e064c) gave $q^p$ before applying the direct smooth-word bound.

## A finite inequality

Let $t_m$ count complete $m$-tiles in $I_N$ and set $Z=q^m t_m/D_N$. For any chain of integer heights
$$
 128m/p\le h_0,\quad 4h_j\le h_{j+1},\quad h_k\le N/2,
$$
we have
$$
 (k+p)\log Z
 \le p m\log q+kp m c(a)+\sum_{j<k}\log K_{h_j}(p,N)+O_p(k+1).
 \tag{1}
$$
One may replace $k m c(a)$ by the sum of the exact log moments in (2) below. This permits improvements whenever there are sharper estimates for the upper tails of the inverse expansion ratios.

To see this, let $V$ be $q^m$ at each complete $m$-tile start and zero elsewhere. Let $V_h$ be its conditional average on the partition by the intersections of $I_N$ with $h$-tiles. On a complete cell,
$$
 V_h=q^m L_{h-m}/L_h,
$$
where $L_j$ is the length after $j$ expansions of that cell's seed. Call this full-tile ratio $F_h$ and use $U_h$ for the uniform law on marked $h$-addresses. Each oriented $h$-tile has probability $L_h/D_h$ since every offset gives a different address and conversely.

We claim that
$$
 M_h=E_{U_h}F_h^{1/p}\le C_p\exp(m c(a)).\tag{2}
$$
Under $F_h U_h$ the unmarked weights are $q^m L_{h-m}/D_h$, summing to one. Starting with the color that produces row $h-m$ from the seed, every remaining color is therefore independent fair because this first color does not affect $L_{h-m}$. For $j=h-m,\ldots,h-1$ we have, conditionally on the earlier colors,
$$
 L_{j+1}/(q L_j)=1\pm z_j
$$
with equally likely signs. The two possible rows are complements. Here $0\le z_j\le1/3$ and $z_j\le r+C/L_j$ by the smooth-word bound. Indeed every successive expansion of a smooth seed stays smooth, since the trimmed derivative is a factor of its driver. The function $z\mapsto ((1+z)^{-a}+(1-z)^{-a})/2$ is increasing and Lipschitz on $[0,1/3]$.

On $L_{h-m}\ge m$ all later lengths are at least $m$. The conditional mean of each factor $(1\pm z_j)^{-a}$ is bounded by $\exp(c(a)+C_p/m)$. Multiplying successively by conditional expectation bounds this part of $E_{F_hU_h} F_h^a$ by $\exp(m c(a)+C_p)$. The other event has $F_hU_h$-probability at most $m q^{-(h-m)}$ by counting the $2^{h+1}$ types. There $F_h^a\le q^{ma}$. This proves (2).

For $h'=h_{j+1}$, $h=h_j$, on each complete $h'$-tile $T$ of length at least $D_h$,
$$
 E_P[V_h^{1/p}/n_h\mid T]\le3M_h.
$$
In an aligned block each occupied address contributes at most once after dividing by multiplicity, and covering $T$ costs at most $3|T|$ sites. On other cells the bound $q^{m/p}$ suffices.

Define $dP_h=(V_h/Z)dP$ and $B_h=D(P_h\Vert P)$. The small or clipped $h'$-cells have $P_{h'}$-mass at most
$$
 C2^m\left[D_h((3/4)^{h'}+D_N^{-1})+2^{h'}/D_N\right]=O(e^{-c h'}).
$$
Indeed the absence of triples bounds the number of parents of a segment of length $L$ by $3L/4+O(1)$ at each step. There are at most two clipped cells and $q^m/Z\le2^{m+1}$ by the maximum $m$-tile length. The exponent is negative since $3^{1/4}(3/4)2^{1/512}<1$.

The laws $P_h$ and $P_{h'}$ assign the same cell masses at depth $h'$. The entropy inequality on each cell, averaged under these masses, gives
$$
 p^{-1}(\log Z+B_h)-E_{P_h}\log n_h
 \le B_h-B_{h'}+\log(3M_h)+O_p(m e^{-c h'}).
$$
The unconditional entropy inequality is $p E_{P_h}\log n_h\le B_h+\log K_h(p,N)$. Consequently
$$
 \log Z+p B_{h'}\le p B_h+\log K_h(p,N)+p\log(3M_h)+O_p(m e^{-c h'}).
$$
The reciprocal exponent in (2) makes the entropy terms telescope with equal coefficients. Sum over the chain and use $B_{h_0}\le m\log q-\log Z$, $B_{h_k}\ge0$ to obtain (1).

## Passage to orbits

Take $k\to\infty$, $b=\lceil16(k+1)/\delta\rceil$, and $\epsilon=2^{-2b}$. Partition arbitrarily long successful index intervals into pieces of length $b$ and a remainder. Arbitrarily far out there must be a piece with at least $4(k+1)$ successful indices. Take every fourth of these until we have $k+1$ of them. The heights then have successive ratios at least 16, and $h_k\le2^b h_0$. Put $m=\lfloor p h_0/128\rfloor$. The logarithms of all the tested moments are at most $O_p(2^{-b}m)+O(1)$ for all sufficiently large $N$, or on the common prefix for the single-prefix version.

Thus (1) gives $m^{-1}\log Z\le p c(a)+o(1)$. The reverse inequality $m^{-1}\log Z\ge-o(1)$ follows from the [two-height argument](https://chatgpt.com/space/page_9303fc22a2d881919a41741571fede00), retaining sites where $n_{h_i}\le (8K_{h_i}(p,N))^{1/p}$ at the first two heights. These thresholds have logarithms $o(m)$ and the two selections overlap on at least three quarters of the prefix.

Finally $t_m=\max\{x:S^{\circ m}(x)\le D_N\}$. For an existing mean $\lambda$ all $m$ ratios starting at $t_m$ or $t_m+1$ are $\lambda+o(1)$ since $t_m\ge D_N/2^m-2\to\infty$. Thus $m^{-1}\log Z=\log(q/\lambda)+o(1)$. Under the limsup test we may bracket every sufficiently large endpoint between consecutive $D_N$, costing a factor of at most three, and use the endpoint $S^{\circ m}(x)$. This gives the asserted bounds at arbitrarily large $m$ for all sufficiently large $x$ depending on $m$. Every orbit reaches that threshold in bounded time because $S(x)\ge x+1$. Splitting a long orbit into the initial segment, complete pieces of length $m$ and a final remainder proves the uniform assertion.
