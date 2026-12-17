# Integer ancestry displacements, recurrence and independence on smooth rows

The [unitary cancellation theorem](https://chatgpt.com/space/page_ebea05d923f0819187d914727e420990) excludes every nontrivial constant trit character as a local spectral obstruction. Its **quantitative** estimate has a stronger consequence for the full integer lattice. On any ergodic stationary smooth row, the extension by the two integer count changes is conservative and ergodic with respect to counting measure in the fiber. This conclusion persists over local compact group extensions and stationary finite machines. It does not imply an estimate for the unweighted digit bias.

## The cocycle and the claims

Use bilateral smooth rows with their run hierarchy and horizontal shift $T$. At a marked site define $V_h=(U_h,R_h)$ by counting singleton and second-of-double steps in the first $h$ upward steps. For every stationary row probability, almost surely

$$
 j(x)=\lim_{h\to\infty}\big(V_h(Tx)-V_h(x)\big)\in\mathbb Z^2
$$

exists by eventual constancy. Indeed the two sites eventually belong to the same tile since the cut intensity tends to zero. Restrict to the invariant conull set of rows with coalescence at all sites. Write $J_i(x)=\sum_{s=0}^{i-1}j(T^s x)$ for $i\ge0$. Over all sites in a single $h$-tile, $J_i(x)-V_h(T^i x)$ is constant.

The base may be the raw system, or $Y=X\times Q\times K$ with $Q$ a finite state set and $K$ a compact metrizable group. Set

$$
 S(x,s,g)=(Tx,f_{a(x)}(s),g A(s,a(x))),
$$

where $a$ is a fixed finite lower address, each $f_a$ is an arbitrary state update, and $A$ takes values in $K$. This includes any fixed finite word rule as in the unitary theorem. Use **any** ergodic invariant probability $\nu$ on $Y$, with no condition of Haar fibers. The state or group can be omitted, and in the raw case $S=T$. The proof for a one-point state set needs only the unitary theorem. The variant with several states invokes the deterministic machine estimate with state-dependent unitary factors.

Despite the general state update, $S$ is invertible modulo $\nu$-null sets. Disintegrate the state marginal over the raw row. Its finite support over $Tx$ is the image of the support over $x$, by invariance and invertibility of $T$. The support size cannot increase and hence is unchanged almost surely by stationarity. Thus the update on these supports is bijective. Given the preceding row and state one also inverts the group rotation. We can restrict to the invariant set where these identities hold at every time.

The following three claims hold.

1. The extension $(y,v)\mapsto (Sy,v+j(x))$ on $Y\times\mathbb Z^2$ with measure $\nu$ times counting measure is conservative and ergodic.
2. For any fixed finite measurable partition $\mathcal P$ of $Y$, choose $i$ uniformly from $[0,N)$ along a single orbit. For almost every starting $y$, the joint law of $J_i$ and $\mathcal P(S^iy)$ approaches in total variation the product of the empirical law of $J_i$ with the fixed $\nu$-law of $\mathcal P$. The lattice variable need not have a limiting probability on the lattice.
3. Given any measurable $E$ of positive measure, along almost every orbit and for all sufficiently large $N$, pairs $0\le i,l<N$ with $S^iy,S^ly\in E$ realize **every** difference $J_l-J_i=a$ with $|a|_\infty\le r_N$, where $r_N=o(\sqrt{\log N/\log\log N})$ is any prescribed sequence. For zero one may require $l\ne i$. No temporal order of the pair is imposed.

## A lattice smoothing lemma

Let $p$ be a complex mass on $\mathbb Z^m$ of $\ell^1$ norm at most 1, supported on at most $C h^B$ points. Use $\widehat p(t)=\sum_v p(v)e^{2\pi i t\cdot v}$, and $\tau_a p(v)=p(v-a)$. Suppose for one coordinate $k$ and fixed $D\ge1$, $r\ge0$ that

$$
 |\widehat p(t)|\le C\exp\{-ch\min(1,h^{2r}\|D t_k\|_{\mathbb T}^2)\}.
$$

Then

$$
 \|\tau_{D e_k}p-p\|_1
 \le C' h^{-r-1/2}\sqrt{\log(2h)}. \tag{1}
$$

To see this, take $\epsilon=Lh^{-r-1/2}\sqrt{\log(2h)}$ with $L$ large, restricting to large enough $h$ that $\epsilon<1/8$. Use a smooth real cutoff $\psi$ on $\mathbb R$ supported on $[-2,2]$ and equal to one on $[-1,1]$. Multiply $\widehat p$ by

$$
 (e^{2\pi i D t_k}-1)\psi(\langle D t_k\rangle/\epsilon)
$$

where angle brackets denote the signed representative in $[-1/2,1/2)$. The multiplier has absolutely summable Fourier coefficients of total absolute value $O(\epsilon)$. Before substitution $u=D t_k$ its $n$th coefficient is bounded by $C\epsilon^2$ by support and amplitude, and by $C/n^2$ for $n\ne0$ by two integrations by parts. The substitution simply relabels coefficients. Convolution costs $O(\epsilon)$ in $\ell^1$. For the remainder, Fourier inversion gives a pointwise bound $O(h^{-B-r-2})$ by the assumed decay and sufficiently large $L$. Sum the remainder only on the support of $\tau_{D e_k}p-p$, of size at most $2Ch^B$. This proves (1). The restriction of the error sum is important, since the frequency cutoff need not give a finitely supported inverse transform.

## Exact grids inside a physical interval

There is a finite consequence with growing labels, valid with no stationary law. On any interval of $N$ sites let $h=\lfloor(\log_2 N)/2\rfloor$ and record the count pair $V_h$ itself. At each site also mark its lower address through $k\le h/2000$ trits, optionally together with its incoming state for a deterministic machine as above, starting in an arbitrary state. The number of states may grow within the range of the deterministic interval estimate. Put $\gamma_h=\sqrt{\log(2h)/h}$.

**Grid packing.** For every integer $l\ge1$, all but a fraction at most

$$
 C\big(l\gamma_h+l^2\gamma_h^2\big)
$$

of the sites can be partitioned into disjoint groups of $l^2$ sites. Within each group the lower mark is identical and the observed counts run exactly once through a translate of $\{0,\ldots,l-1\}^2$. The sites need not be consecutive. The uncovered fraction tends to zero whenever $l=o(\sqrt{h/\log h})$. This applies directly to the original word.

For the proof take the histogram $p(v)$ of counts in the interval, as a vector of **joint** probabilities indexed by the lower mark. Uniformly in the number of marks,

$$
 \|\widehat p(t)\|_{\ell^1(\mathrm{marks})}
 \le C\exp(-ch\max_{i=1,2}\|t_i\|_{\mathbb T}^2).
$$

Indeed choose the scalar output separately at each mark to align the transformed coefficients at that frequency. The machine is fixed during this choice. The argument for (1) works with vector coefficients using the $\ell^1$ norm and the number of possible count pairs alone. With $D_i=\tau_{e_i}-I$ it gives

$$
 \|D_i p\|_1\le C\gamma_h,\qquad \|D_1D_2 p\|_1\le C\gamma_h^2,
$$

where the norms sum over counts and marks. For the mixed difference take the product of the two low-frequency multipliers. Its convolution cost is the product of the two costs, while off the region where both cutoffs equal one Fourier inversion bounds the error by any prescribed inverse power of $h$ for a sufficiently large fixed $L$. The mixed difference still has only $O(h^2)$ possible count pairs in its support.

Tile the integer plane by $l$-squares and work separately at each mark. In each square take the minimum number of site copies over the $l^2$ bins, and pack that many complete grids. At each bin the unused probability is at most the supremum of the absolute difference from that bin over translations by fewer than $l$ steps in each coordinate. Expand such a difference by

$$
 \tau_{a e_1+b e_2}-I=(\tau_{a e_1}-I)+(\tau_{b e_2}-I)
                         +(\tau_{a e_1}-I)(\tau_{b e_2}-I).
$$

Telescope each term, bounding the supremum pointwise by sums of absolute first or mixed differences over the full ranges of positive and negative shifts. Summation costs at most $2l(\|D_1p\|_1+\|D_2p\|_1)+4l^2\|D_1D_2p\|_1$. This proves the packing claim.

## Orbit histograms

Put $h=\lfloor(\log_2 N)/2\rfloor$ and

$$
 p_{N,F,y}(v)=\frac1N\sum_{i<N} F(S^iy)\,\mathbf1_{\{J_i(x)=v\}}.
$$

Take first a bounded test of the state and a fixed lower address times a matrix coefficient of a continuous finite-dimensional unitary representation of $K$. On a complete binary $h$-tile normalize by its own length and use internal counts $V_h$. Its weighted histogram has Fourier transform bounded by $C_F\exp(-ch\max_k\|t_k\|_{\mathbb T}^2)$ by the tile version of the unitary theorem or the deterministic machine estimate. In fact the matrix at the beginning of the tile contributes only a left unitary, the state at that point gives an allowed initial state, and the product of subsequent matrices is in the exact prescribed order. The support has at most $(h+1)^2$ points. A unary tile whose initial delay is at most $h/2$ reduces to a binary tile of height at least $h/2$, up to a translation of counts, so (1) applies with the same order. Replacing counts by $J_i$ is another translation, regardless of the possibly large jump at the edges.

The two clipped tiles and longer unary delays together cost $O(e^{-c'h})$ of the interval by the length bounds of the unitary theorem. Thus for each finite sum of such tests, uniformly in the starting point where $j$ is defined,

$$
 \|\tau_a p_{N,F,y}-p_{N,F,y}\|_1
 \le C_F |a|_1\sqrt{\frac{\log(2h)}h}+C_F e^{-c'h}. \tag{2}
$$

Here one can telescope for each complete tile first, and charge the discarded mass only once. For a general $F\in L^1(\nu)$ the left side tends to zero almost surely, uniformly for $|a|_\infty\le r_N$. Indeed the stated finite sums are dense by the lower-address exhaustion of finite words, Peter–Weyl and approximation of measurable functions on the compact space. The replacement error is bounded by twice the orbit average of the absolute approximation error. Apply the ergodic theorem to a countable approximating sequence and let its error tend to zero.

In particular, taking $F=\mathbf1_E$, the mass tends to $\nu(E)>0$. For each indicated $a$, the histogram and its translate must have intersecting supports. This proves claim 3 for nonzero $a$. For zero, the number of occupied values on $[0,N)$ is $o(N)$ on every such orbit. There are at most $C(N\ell^{-h}+1)$ complete tiles with $\ell=1.49992$, since in any three successive driver sites at least one is binary, and there are at most two clipped tiles. Each tile contributes at most $(h+1)^2$ distinct values including its translation. The same reasoning works with any fixed polynomial bound on the number of values per tile. Thus repetition occurs.

## Invariant sets and factorization

Let $B$ be invariant in the integer extension and let $B_v$ denote its section. Suppose that $E=B_v\setminus B_{v+a}$ has positive base measure. Choose a typical orbit with the difference property and with the invariance identity valid at all integer times and fiber positions. At the two visits to $E$ with difference $a$, invariance forces membership of the second visit at $v+a$ from membership of the first at $v$, a contradiction. All sections therefore coincide modulo null sets. Their common value is $S$-invariant and ergodicity follows. Taking a positive section of any positive-measure set and applying the zero-difference repetition argument excludes all wandering sets of positive measure, proving conservativity.

For claim 2 it suffices to show $\|p_{N,F,y}\|_1\to0$ almost surely whenever $\int F\,d\nu=0$. First take $F=G\circ S-G$ with $G$ bounded. Reindexing gives, up to an $\ell^1$ endpoint error at most $2\|G\|_\infty/N$,

$$
 p_{N,F,y}=\sum_{a\in\mathbb Z^2}(\tau_{-a}-I)\,p_{N,G_a,y},\qquad
 G_a(y)=G(y)\mathbf1_{\{j(S^{-1}y)=a\}},
$$

where $j$ is read on the row coordinate. Each fixed summand tends to zero by the preceding general translation statement. The tail is bounded by twice the orbit average of $|G|$ on the corresponding tail event. This tends to an arbitrarily small quantity by the ergodic theorem. Bounded coboundaries are dense in the mean-zero subspace of $L^1$ by ergodicity, for example by the mean ergodic theorem on bounded functions and truncation. A countable approximation and the ergodic theorem again give the result. Apply it to each centered cell indicator. 

## Higher position moments

For fixed $d$ let

$$
 V_h^{(d)}=\left(\sum_{j=1}^h\binom jr\,\mathbf1_{\{t_j=U\}},
                   \sum_{j=1}^h\binom jr\,\mathbf1_{\{t_j=R\}}\right)_{0\le r\le d}.
$$

Define $j^{(d)}, J_i^{(d)}$ as before. On **every** ergodic stationary smooth law, including local compact group extensions with a one-point machine state, the $\mathbb Z^{2d+2}$ skew extension is conservative, and every invariant set has sections periodic modulo $D\mathbb Z^{2d+2}$ for some integer $D=D(d)$ independent of the law. Consequently only finitely many ergodic components are possible, all coming from the finite residue extension. On almost every horizontal ergodic component of the **canonical law itself**, the full lattice extension is ergodic.

For the first assertions use the [polynomial character estimate](https://chatgpt.com/space/page_424f4fb8a6f48191b45882e8148fc526) with its unitary version. Passing from power to binomial coordinates changes the polynomial coefficients by a fixed rational triangular matrix with rational inverse. If all power coefficients at degrees $s$ are within $\delta h^{-s}$ of the allowed rational grid, the binomial coefficient of degree $r$ is within $C_d\delta h^{-r}$ of a bounded-denominator grid, since only degrees $s\ge r$ enter. Enlarging the common denominator to $D$ gives the hypothesis of (1) separately in each coordinate. The support size is polynomial in $h$, since degree $r$ has range $O_d(h^{r+1})$. The same proof realizes differences in $D\mathbb Z^{2d+2}$ for fixed vectors, even allowing each degree-$r$ coordinate to be $o(h^{r+1/2}/\sqrt{\log(2h)})$. This proves the section periodicity. In the finite quotient each invariant set has a constant number of points in its fiber by ergodicity of the base, so there are at most $D^{2d+2}$ components.

For the canonical assertion apply the [periodic nontransfer theorem](https://chatgpt.com/space/page_c60ce1cf7e8c8191b4ae8d94f2f95883). A nontrivial character of the finite quotient gives a nonidentity periodic pair of trit weights by evaluating on the two vectors of binomial coefficients. Periodicity follows from Vandermonde's identity with period $D\,d!$ for $d\ge1$. Nonidentity follows because the evaluation matrix $(\binom jr)_{1\le j\le d+1,\,0\le r\le d}$ is unimodular by successive differences. Thus on almost every canonical component every such character lacks a measurable transfer. Fourier expansion of a finite-quotient invariant function leaves only the trivial character. The finite residue factor and hence the full integer extension are ergodic there.

This higher-moment argument uses only the one-point state version of the compact group extension. The last assertion needs the canonical hypothesis at the finite quotient step. For the two ordinary counts $d=0$ one has $D=1$ directly, so no such restriction is needed.
