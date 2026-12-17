# A moving-average criterion for Kolakoski half-density with polynomial repetition allowances

One large address depth at a time suffices if moving averages concentrate at a logarithmic rate. The power of the logarithm can tend to zero with the tolerance. For example an exponent of $c t/\log(1/t)$ at tolerance $t$ suffices for every fixed $c>0$, independently of the repetition exponent. The argument uses the actual nested prefix sums. A biased precursor has only one possible orientation for its sign. An exact count of ancestor sites bounds the number of rows where that sign can fail. The tail estimate is needed only for deviations above the prefix mean. Letting the tolerances grow as one follows the ancestors is essential to the bound.

Both hypotheses are open for the classical word. The argument does not assume ordinary convergence, canonical ergodicity or any estimates for canonical tile variances.

## Two tests

Write $W=221121\ldots$, $S(n)=\sum_{0\le i<n}W_i$, $q=3/2$, $D_h=2\cdot3^h$. The address of a site is its digit and its first $h$ ancestral positions in runs, each a singleton, first of a double or second of a double. Let $n_h$ count copies of the site's address in its own aligned block of length $D_h$.

**Repetitions.** Suppose some constant $A<\infty$ and an unbounded sequence of integer heights $h$ satisfy
$$
 \liminf_{N\to\infty}
 \frac{\#\{0\le x<D_N:n_h(x)\le h^A\}}{D_N}\ge h^{-o(1)}.
 \tag{1}
$$
At each such height the starting prefix size may depend arbitrarily on the height. A fixed positive fraction suffices. One may also credit up to $h^A$ copies of each address per block and require a credited fraction of at least $h^{-o(1)}$. Indeed the contribution from addresses of multiplicity above $h^{A+1}$ is at most $1/h$ of all sites, so this implies (1) with an adjusted exponent. A polynomial bound on any fixed positive multiplicity moment also suffices by Markov's inequality.

**Moving averages.** Let $T_+(R,t)$ be the upper limit as $M\to\infty$ of the fraction of $i<M$ such that
$$
 \frac{S(i+R)-S(i)}R>\frac{S(M)}M+t .
$$
Put
$$
 b_+(t)=\min\left(1,\liminf_{R\to\infty}
 \frac{-\log T_+(R,t)}{\log\log R}\right),
$$
using $-\log0=+\infty$. Suppose
$$
 \int_0^{1/4}\frac{b_+(t)}{t^2}\,dt=\infty.
 \tag{2}
$$
Then (1) and (2) imply $S(M)/M\to q$.

For example the integral diverges if $T_+(R,t)\le C_t(\log R)^{-ct/\log(1/t)}$ for every sufficiently small fixed $t>0$ and all sufficiently large $R$ depending on $t$, with any common $c>0$. No bound on the lower tail is needed.

## Comparable prefixes and the reverse clock

The integral condition implies $b_+(t)>0$ at every fixed $t>0$, by monotonicity. As the signed mean error of the forward windows is $O(R/M)$, the limiting mean absolute error is at most $2t+2T_+(R,t)$. Sending $R$ to infinity and then $t$ to zero gives concentration in first mean.

Consequently along any sequence of prefixes with mean tending to $\lambda$, every comparable sequence of lengths has the same limiting mean. Indeed at $uM\le L\le M$, replacing the first $L$ digits by their $R$-window means changes their average by at most $R/L$, and the absolute error relative to $S(M)/M$ is then bounded by the full-prefix mean absolute error divided by $u$. Use the larger prefix as $M$ in either order.

If $\lambda\ne q$ is a cluster value, we may therefore take $D_N$ as the prefix lengths realizing it, by rounding to the next such endpoint. Put $M_j=\max\{i:S^{\circ j}(i)\le D_N\}$. For every fixed $j$, as $N$ runs along this subsequence,
$$
 M_j/D_N\longrightarrow\lambda^{-j},\qquad S(M_j)/M_j\longrightarrow\lambda.
 \tag{3}
$$
This follows by comparability and inversion, since the gaps of $S^{\circ j}$ are at most $2^j$.

## Allocating the tolerances

Write $g=|\lambda-q|$, choose $0<t_0<g/1000$, and set $t_k=2^{-k}t_0$. Write $b_k=b_+(t_k)$. These positive numbers decrease weakly with $k$. $\sum b_k/t_k=\infty$ by the integral test on dyadic intervals.

Choose a finite $J$. Start at the physical row and go upwards in stages $J,J-1,\ldots,0$, giving stage $k$ the following number of steps
$$
 m_k=\left\lfloor\frac{d_k}{8t_k}\log h\right\rfloor,
 \qquad d_J=b_J,\quad d_k=b_k-b_{k+1}\quad(k<J).
$$
The total $m=\sum m_k$ is $O_J(\log h)$, but its leading coefficient can be made arbitrarily large, since
$$
 \sum_{k=0}^J\frac{d_k}{t_k}
 =\frac{b_0}{t_0}+\frac12\sum_{k=1}^J\frac{b_k}{t_k}.
$$
Fix $J$ large enough that $h^A e^{-m/3}\le h^{-1}$ for large $h$.

Consider the containing $h$-tile and its successive precursor words. At step $j$ let $Y_j$ be the mean digit on this tile's precursor in row $j$, so its expansion to row $j-1$ multiplies length by $Y_j$. In stage $k$ require $Y_j\le\lambda+2t_k$. For $\lambda<q$ this already requires $Y_j<q$. For $\lambda>q$ the length product below will control how often $Y_j\le q$.

If the first failure is at step $j$ of stage $k$, then
$$
 \lambda^{-j}\prod_{i=1}^j Y_i
 \le 2\exp\left(2\sum_{\ell=k}^J t_\ell m_\ell\right)
 \le 2h^{b_k/4}.
 \tag{4}
$$
The failing multiplier itself costs at most two. The earlier costs telescope in the tolerances because $\sum_{\ell=k}^J d_\ell=b_k$.

## The physical cost of failure

Fix $h$ first and let $N$ tend to infinity along (3). Omit the clipped final tile and complete $h$-tiles shorter than $(5/4)^h$. Their total upper limiting fraction is $O((15/16)^h)$. Indeed every parent word has no triples, so a segment of $L$ sites has at most $3L/4+O(1)$ parents. Iterating gives at most $C((3/4)^hD_N+1)$ tiles meeting the prefix.

In each remaining tile, every precursor through step $m$ has length at least $(5/4)^h2^{-m}\ge(6/5)^h$ for large $h$. Take a common window length $R=\lfloor c_J(6/5)^h\rfloor$ with $0<c_J<t_J/8$. Within any precursor, averaging these forward windows changes the mean by at most $c_J$, by counting the two ends.

On a first failure in stage $k$ the precursor has mean above $\lambda+2t_k$. By (3), for all sufficiently large $N$ a fraction at least $c_J$ of its sites must then violate the corresponding moving-window bound at tolerance $t_k$, measured relative to $S(M_j)/M_j$. This uses only the unit range of the window means.

For each fixed $j$ the precursor intervals of these tiles are disjoint inside $[0,M_j)$. Thus their combined fraction of that prefix in upper limit is at most $c_J^{-1}$ times $T_+(R,t_k)$. This is $O_J(h^{-b_k/2})$, since $\log R\asymp h$ and there are only finitely many tolerances. Passing back to physical lengths costs at most $2h^{b_k/4}$ by (3) and (4). Summing over all $m=O_J(\log h)$ steps bounds the upper limiting physical fraction of failures by
$$
 O_J((\log h)h^{-b_J/4})=o(1).
$$
Together with the omitted tiles this gives an upper limiting fraction $O(h^{-\eta})$ of exceptions for some $\eta>0$ depending on the fixed choices.

## Counting the signs by the reverse clock

For $\lambda>q$ consider complete $h$-tiles and let $B=\lambda^{-m}\prod_{j=1}^m Y_j$ on each. Integrating $1/B$ against the uniform physical probability counts the precursor lengths exactly. Thus
$$
 \frac1{D_N}\sum_{x\text{ in complete tiles}}\frac1{B(x)}
 \le \frac{\lambda^m M_m}{D_N}\longrightarrow1
$$
by (3). If all steps succeed and at least $m/100$ of the $Y_j$ are at most $q$, then
$$
 \log B\le \frac{2t_0m}{\lambda}
 -\frac{m}{100}\log(\lambda/q)
 \le -\frac{g m}{125\lambda},
$$
since $\log(\lambda/q)\ge g/\lambda$ and $2t_0<g/500$. The physical fraction of these tiles in upper limit is at most $\exp(-g m/(125\lambda))$, also a negative power of $h$. Thus for either sign of the putative bias, except on a fraction $O(h^{-\eta'})$ for some $\eta'>0$, at most one percent of the precursor means fail to lie strictly on the desired side of $q$.

## Counting the possible addresses

An oriented $h$-tile consists of a seed and $h$ entering colors, each expansion replacing digits by alternating runs of the specified lengths. The oriented tile and an offset are in bijection with a digit and $h$ trits. Ascending the trits determines ancestor digits and child positions. Descending again, the color at the marked child and the number of preceding runs determine each entering color. Hence the uniform probability on all $D_h$ addresses gives an oriented tile of length $L_h$ weight $L_h/D_h$.

Fix the seed and colors through expansion $h-m-1$. The length $L_{h-m}$ is already fixed. At each row designate as preferred the color making the mean lie on the desired side of $q$. The two choices give complementary words. If both means equal $q$, designate either one. Thus a row on the desired side necessarily uses the preferred color. Reading from row $m$ down to row one, a list of positions at which to use the other color determines the whole list of these $m$ colors recursively. The final color is free. The number of admissible completions is at most
$$
 2\sum_{i\le m/100}\binom mi\le 2e^{m H(1/100)},\quad
 H(u)=-u\log u-(1-u)\log(1-u),
$$
each of length at most $2^m L_{h-m}$. The sum of $L_{h-m}$ over the shortened lists is $D_{h-m}/2$, by the same marked-address count with the last color omitted. The uniform fraction of addresses with at most one percent sign exceptions is therefore at most
$$
 \frac{2e^{m H(1/100)}\cdot2^m(D_{h-m}/2)}{D_h}=e^{m H(1/100)}(2/3)^m<e^{-m/3}.
$$
In every aligned physical block the fraction of such sites whose address has multiplicity at most $h^A$ is therefore at most $h^A e^{-m/3}\le h^{-1}$. Adding back the exceptional sites, the upper limiting fraction with multiplicity at most $h^A$ along our biased subsequence is $O(h^{-1}+h^{-\eta'})$. This contradicts (1) for arbitrarily large tested $h$. Hence every cluster value equals $q$, proving ordinary half-density.

## Two alternative tests

**A rate in first mean.** Suppose the fraction in (1) is bounded below by a fixed positive constant. Instead of (2) it suffices to have
$$
 G(R)=\limsup_{M\to\infty}\frac1M\sum_{i<M}
 \left|\frac{S(i+R)-S(i)}R-\frac{S(M)}M\right|
 =o(1/\log\log R).
$$
The fixed-tolerance upper-tail test above need not give this particular mean rate. Conversely a bound on the first mean at this rate alone gives no fixed positive power of $1/\log R$ by Markov's inequality.

Indeed (3) still holds. Set $m=\lceil C\log h\rceil$ with $C>3(A+1)$ and $R=\lfloor(7/6)^h\rfloor$. On every complete $h$-tile $T$ let $w_j(T)$ be the length of its precursor in row $j$, multiplied by $\lambda^j/D_N$. Thus $w_0$ gives physical mass and $w_{j-1}=Y_j w_j/\lambda$. For each $1\le j\le m$,
$$
 \limsup_N\sum_T |w_{j-1}(T)-w_j(T)|
 \le G(R)/\lambda + O(2^m R(3/4)^h).
$$
Here the limit is along (3). To check the inequality, multiply the absolute centered sum on each precursor by $\lambda^{j-1}/D_N$. Replacing the digits by the forward $R$-window means costs at most $R$ per precursor. The precursor intervals are disjoint inside $[0,M_j)$, where the mean tends to $\lambda$. The tile count and (3) give the estimate.

If a tile ever has a mean on the wrong side of $q$ or equal to $q$, at that step $|Y_j-\lambda|\ge g$, so $w_{j-1}\le (2/g)|w_{j-1}-w_j|$. Telescoping back to $w_0$ shows its physical mass is at most $(1+2/g)\sum_{j=1}^m|w_{j-1}-w_j|$. The total physical mass of such tiles therefore tends to zero since $mG(R)=o(1)$. All remaining tiles pass every sign test, giving the same contradiction by counting addresses.

**Power tails and distinct addresses.** Suppose instead that for every fixed $t>0$ there exists $\beta(t)>0$ with $T_+(R,t)=O_t(R^{-\beta(t)})$. Then it suffices that along arbitrarily large $h$,
$$
 \liminf_{N\to\infty}\frac1{D_N}
 \sum_{\text{aligned }D_h\text{-blocks in }[0,D_N)}
 \#\{\text{distinct addresses in the block}\}\ge e^{-o(h)}.
$$
Indeed choose $0<t_0<g/1000$ and use that single tolerance for $m=\lfloor\alpha h\rfloor$ steps. Choose $\alpha>0$ small enough that
$$
 2^\alpha<25/24,\qquad
 2t_0\alpha<\tfrac12\beta(t_0)\log(6/5).
$$
Then the same lower bound $(6/5)^h$ on precursor length holds for the retained tiles. The sampling cost at a first failure is at most $2\exp(2t_0m)$, whereas its moving-window tail decays as $O(\exp(-\beta(t_0)h\log(6/5)))$. The total exceptional fraction, including sign errors when $\lambda>q$, is exponentially small in $h$. The good sites in each block use at most $D_h e^{-m/3}$ distinct addresses, and the bad sites add at most their own number. This contradicts the distinct-address bound.
