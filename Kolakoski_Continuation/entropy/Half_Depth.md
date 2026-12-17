# A half-depth test for every canonical Kolakoski word frequency

**14 December 2026.** This test uses one global address count and one shorter count in ordinary physical blocks. The local requirement is only a positive fraction along a subsequence. The proof also identifies an exact almost-sure exponent for the least frequency over every interval containing a marked site. Neither of the required asymptotic observations on the classical word has been established here.

## The count test

Use the two-start word $W=221121\ldots$ and $D_N=2\cdot3^N$. At a uniform site $x$ in the prefix $I_N=[0,D_N)$, record the digit and its first $k$ upward run positions, with a trit for singleton, first of a double or second of a double. Call the resulting address $z_k(x)$. Let $n_k(x)$ count occurrences of this address in the aligned block of size $D_k$ containing $x$. In particular $n_N$ counts it throughout the entire prefix.

**Theorem 1.** The following two conditions together imply that every finite word has its canonical frequency in $W$, including ordinary frequency $1/2$ for each digit.

1. Full-depth multiplicity is tight at a uniformly sampled site,
$$
 \lim_{M\to\infty}\limsup_{N\to\infty}\Pr_x\{n_N(x)>M\}=0 . \tag{G}
$$
2. At half depth $k=\lfloor N/2\rfloor$,
$$
 \boxed{\displaystyle\limsup_{N\to\infty}\Pr_x\{n_k(x)\le(9/8)^k\}>0.} \tag{L}
$$

A bound on the mean full-depth multiplicity $\Gamma_N=D_N^{-1}\sum_z n_z^2$ uniform in $N$ would imply (G). Here $n_z$ is the full-prefix count of address $z$. The test in (L) needs no estimate on the mean local multiplicity. It allows the other sites to have arbitrarily many repetitions. For the related earlier count involving complete-tile histograms see [the two-collision test](https://chatgpt.com/space/page_c2392c7b1e2881918557d3abbb66ee03).

There is a separate implication requiring no global tightness. If for some fixed $M$,
$$
 \limsup_{N\to\infty}\Pr_x\{n_N(x)\le M,\quad n_{\lfloor N/2\rfloor}(x)
                     \le(9/8)^{\lfloor N/2\rfloor}\}>0, \tag{C}
$$
then the canonical horizontal probability is ergodic. Transferring that conclusion to all classical prefixes needs an additional argument, supplied here by (G).

## The least local frequency in the canonical system

Write $\rho$ for the canonical horizontal probability. Under its marked coding the digit is fair and the successive trits are independent uniform, independent of the digit. A digit and $k$ trits determine exactly the oriented $k$-tile containing the mark and its offset. Indeed the trits give every ancestor digit and position. Starting at the seed, the marked parent index and its child's digit fix the entering color. Expand the known row in that color to get the next marked index. Conversely the tile and its mark give the whole address. Thus each marked tile has probability $1/D_k$. The mark is uniform conditional on its oriented tile.

For a bilateral row with mark at 0 put
$$
 d_k(J,0)=\frac{D_k}{|J|}\#\{y\in J:z_k(y)=z_k(0)\},\qquad
 a_k=\inf_{J\ni0}d_k(J,0),
$$
where the infimum is over **all finite integer intervals**, with no length restriction or centering convention. Let $e$ be the horizontal ergodic component of this row under $\rho$, and put $p_k=e\{z_k=z_k(0)\}$.

**Lemma.** For almost every row under $\rho$, eventually
$$
 \frac{D_k p_k}{k^2}\le a_k\le D_k p_k. \tag{1}
$$

For the upper bound apply the horizontal ergodic theorem to the finitely many address indicators at each fixed $k$, then take the countable intersection over $k$. For the lower bound fix an ergodic component and an address $z$ of probability $p$. Consider sites of address $z$ admitting any interval of length at most $L$ on which the frequency of $z$ is below $p/k^2$. Within a long interval of $B$ sites disregard both end strips of length $L$. Take one witnessing interval for each qualifying interior site and a subfamily minimal for covering their union. Its multiplicity is at most two. If three intervals share a site, the ones reaching farthest left and right cover the third, or a single interval covers the others. Hence their total length is at most $2B$ and there are at most $2Bp/k^2$ qualifying interior sites.

Average under the stationary component, send $B\to\infty$ and then $L\to\infty$. Sum the bound $2p/k^2$ over the addresses and integrate over components. The total exceptional probabilities are summable over $k$. Borel–Cantelli proves (1). This allows the interval to be chosen after seeing the row and the marked site.

## The exponent and the numerical margin

We use two earlier project results. The [component dimension calculation](https://chatgpt.com/space/page_efac205f09e0819188501194f2dfa2fa) gives almost surely
$$
 \frac1k\log(D_k p_k)\longrightarrow r=p\log 2-J .
$$
Here $\sigma$ is the distribution of horizontal components, $m(e)$ is the component mean digit, $q=3/2$, $d\tau=(m/q)d\sigma$, $p$ is the $\tau$-probability that a parent has two ergodic children, and $J=\int\log(m/q)\,d\tau$. Equivalently $r$ is the average entropy of the choice of a child given its parent under $\tau$. Under a split parent the two probabilities are $m(e)/(2q)$ and $m(Ce)/(2q)$ for complementary children. At a nonsplit there is no choice. The [three-fifths parity bound](https://chatgpt.com/space/page_063964dd70e08191b0e6238e2b67c089), using the [parity dichotomy](https://chatgpt.com/space/page_a1d797e1f27c81919907ecb898ce7818), gives in the nonergodic case
$$
 p\ge\frac{3-\epsilon}{5-\epsilon},\qquad
 \epsilon=\operatorname*{ess\,sup}_{e}|m(e)/q-1|.
$$
These are inputs to the argument. Their proofs are included in the background directory of the accompanying archive.

Absence of triples alone implies $4/3\le m(e)\le5/3$, hence $\epsilon\le1/9$. Every split has probabilities between $4/9$ and $5/9$. Therefore in the nonergodic case
$$
 r\ \ge\ \frac{13}{22}\left[-\frac59\log\frac59-\frac49\log\frac49\right]
      =0.4059318407\ldots >\log(3/2)=0.4054651081\ldots . \tag{2}
$$
The last strict inequality can be checked using integers by raising to power 198 after exponentiating. It is $9^{117}2^{198}>5^{65}4^{52}3^{198}$. This avoids any long numerical cycle calculation.

By (1) the least local relative frequency satisfies the exact identity
$$
 \boxed{\displaystyle \lim_{k\to\infty}k^{-1}\log a_k=r\quad
                 \rho\text{-almost surely}.} \tag{3}
$$
In the ergodic case $p_k=1/D_k$ almost surely, so $r=0$. In the nonergodic case (2) holds. This is a dichotomy even though the interval in $a_k$ is selected freely at every height.

## Clipping the observed block

Suppose (C) holds along a subsequence with probability at least $b>0$. For any event readable from the full $N$-address, the empirical mass on sites with $n_N\le M$ is at most $M$ times its canonical probability. This follows by counting each address separately.

Let $q=3/2$ as above. Choose a small fixed $c>0$. Under $\rho$ the probability that the mark has fewer than $\lceil c q^N\rceil$ sites available on one side inside its $N$-tile is at most
$$
 2\lceil c q^N\rceil\,2^{N+1}/D_N\le2c+2q^{-N}.
$$
There are $2^{N+1}$ oriented types and at most twice the margin many offending offsets per type. This event is readable from the address. For $c$ small enough at least $b/2$ of the actual sites meet both tests in (C) and the margin, for all sufficiently large members of the subsequence.

At such a site intersect its aligned $D_k$-block with its containing full $N$-tile and call the resulting interval $J$. It contains the site. Even when the block crosses the tile boundary, $|J|\ge\min(D_k,c q^N)$. Its unnormalized count is at most $(9/8)^k$. Consequently
$$
 d_k(J,x)\le (9/8)^k\max\{1,D_k/(c q^N)\}
      \le (2/c)(3/2)^k, \tag{4}
$$
using $N\ge2k$, $3/q^2=4/3$ and $(9/8)(4/3)=3/2$. We take $c<1$.

The existence of **some** such interval inside the $N$-tile satisfying the last bound is readable from the full address. All shorter addresses relative to the marked tile can be computed by expansion. The absolute grid location is unnecessary. By domination this event has canonical probability at least $b/(2M)$. In the nonergodic case (2)–(3) say that its probability tends to zero, even allowing all finite intervals. This contradiction proves canonical ergodicity under (C).

The clipping argument is essential. A full-address count does not by itself reveal the original physical grid or the contents outside the full tile. Simply treating the aligned short-block count as a function of the full address would be invalid.

## All words in the actual sequence

Under (G) and (L), choosing $M$ sufficiently large gives (C). Fix a finite word $w$ of length $l$. In an oriented $N$-tile take the fraction of positions at which $w$ begins and lies wholly inside the tile, using the full tile length as denominator. This fraction is readable from any mark. Under $\rho$ it tends in probability to $\rho[w]$ by horizontal ergodicity. Indeed almost surely the containing tiles extend arbitrarily far on both sides, by the summable fixed-margin bounds. The two-sided ergodic theorem for intervals containing the mark follows by combining forward and backward averages. Omitting the last $l-1$ possible starts changes the fraction by a vanishing amount.

For each such exceptional event the counting inequality gives
$$
 P_{\rm actual}(E_N)\le\Pr_x(n_N>M)+M\rho(E_N).
$$
Take $N\to\infty$ first, then $M\to\infty$. Thus all but $o(D_N)$ sites lie in tiles with frequency within any fixed tolerance of $\rho[w]$.

For a prefix of length between $D_N/3$ and $D_N$, the last incomplete tile costs at most $2^N$ sites. Starts crossing tile boundaries cost at most $l$ times the number of tiles. This number is at most $3+D_N(3/4)^N$, since $t$ driver digits produce at least $t+\lfloor t/3\rfloor\ge2+(4/3)(t-2)$ letters at each expansion. These two errors are $o(D_N)$. Summing the complete tiles and sending the tolerance to zero proves convergence at all prefix lengths. The word and tolerance were arbitrary.

The argument also permits (G) only on a sequence of $N$ with bounded gaps while (L) uses arbitrary $N$. Indeed for $N'\ge N$ with $N'-N\le B$, any event of the $N$-address has empirical probability in $I_N$ at most $3^B$ times its empirical probability in $I_{N'}$. For $\{n_N>R\}$ the canonical probability is at most $1/R$ by the uniform address count. Projecting the $N'$-address gives an upper bound $3^B(\Pr_{I_{N'}}(n_{N'}>M)+M/R)$, sufficient for (G).

## A test allowing different heights and windows

There is no need to fix the half-depth ratio in the canonical ergodicity implication. Take some $k_0(N)\to\infty$ and a fixed $\theta$ strictly below the elementary lower bound in (2). It suffices on a positive fraction along a subsequence to find $k_0(N)\le k\le N$ and **any** interval $B\subset I_N$ containing the site, together with $n_N\le M$, such that
$$
 \log d_k(B,x)+\log^+(|B|/q^N)\le\theta k. \tag{5}
$$
On the same margin event, clipping to the full tile costs a factor at most $c^{-1}\max(1,|B|/q^N)$. Thus the canonical event is bounded by the probability that some $k\ge k_0(N)$ has $a_k\le c^{-1}\exp(\theta k)$. The almost-sure limit in (3) sends this to zero in the nonergodic case. With (G), the local condition (5) alone on a positive fraction along a subsequence again implies all canonical word frequencies.

The earlier project notes on moving heights and short returns use the same uniform-address setting. The new step here is the all-interval minimum and the explicit cost of clipping an interval whose length may greatly exceed the containing tile. The elementary numerical margin in (2) is small but positive. A proof of (G) and (L), or of an alternative giving the same two conclusions, remains open.


## Check on the classical word

For $N=24$ and $k=12$ the integer local threshold is four. In the first 564,859,072,962 sites, exactly 554,161,603,471 sites met that threshold, or **98.10617%**. Even the least successful aligned block had 996,238 successes among 1,062,882 positions. At this same prefix the maximum full-depth multiplicity was ten, so the joint fraction in (C) at $M=10$ was also 98.10617%.

The global histogram calculation extended to $N=27$, or 15,251,194,969,974 physical positions. There the mean multiplicity at a uniform site was $30,504,050,887,130/15,251,194,969,974\approx2.000109$, with maximum eleven. The half-depth experiment ended at $N=24$. Independent direct address enumeration checked the global histograms through $N=12$ and the even half-depth histograms through $N=14$.

These data are compatible with the two hypotheses. A positive fraction at any one value of $N$ does not establish the limsup, and the observed small global means do not prove tightness.
