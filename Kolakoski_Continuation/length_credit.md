# A finite energy bound from the lengths of actual Kolakoski tiles

**Research note, 14 December 2026.** The following inequalities hold on the original word at every finite prefix size specified below. They give new sufficient tests for ordinary half-density. I have not proved that the credited fractions pass any of the tests as the size tends to infinity.

The main observation is that a random expansion has a bounded total squared digit bias while its normalized length visits any one fixed multiplicative range. A physical address count transfers this estimate to actual aligned blocks. Lengths are computed from the observed addresses, so the resulting test uses no unknown probability law.

## The simplest test

Start with $W=221121\ldots$, indexed from zero, and $q=3/2$. This is the classical word after deletion of the initial 1 in the one-start convention. The runs have lengths $W$ again. A height-$h$ tile consists of the descendants of a digit $h$ run levels above the physical row. At each integration the current letter gives the run length and the colors of consecutive runs alternate. An address $z$ consists of the physical digit and the $h$ successive upward positions, each a singleton, first of a double or second of a double. Write
$$
 D_h=2\cdot3^h,\qquad
 M_h(z)=L_h(z)/q^h,
$$
where $L_h(z)$ is the full length of the containing $h$-tile. For a shorter depth $H$ use the tile at that depth containing the same site. These tiles generally have different seeds.

Choose a uniform site $x$ in $I_N=[0,D_N)$. At height $h$ divide $I_N$ into aligned blocks of size $D_h$. In the block containing $x$, let $n_z$ count address $z$, put $b_h$ equal to the block mean of $f(w)=(2w-3)/3$, and define
$$
 C_h=\frac1{D_h}\sum_z\min\left(n_z,\frac{h}{\sqrt{M_h(z)}}\right).
$$
Caps may be fractional. The theorem holds with floors as well.

**Theorem 1.** There is an absolute constant $C$ independent of the interval and $N$ such that
$$
 \boxed{\displaystyle \sum_{h=1}^N \frac{E[C_h b_h^2]}{h}\le C.} \tag{1}
$$
Consequently it would suffice to prove
$$
 \boxed{\displaystyle \sum_{h=1}^N C_h(x)/h\longrightarrow\infty
               \quad\text{in probability on } I_N.} \tag{2}
$$
This test permits decaying credit and gives the ordinary frequency $1/2$ without assuming convergence. For tiles of length $q^h$ the allowance is exactly $h$. A tile of length $q^h/4$ receives $2h$, and a tile of length $4q^h$ receives $h/2$. The allowance can be very small on unusually long tiles. The [earlier sublinear test](https://chatgpt.com/space/page_ca5c1cee3504819196a9f03d5aaa4f23) has no such length penalty. The two tests can be combined as described below.

## Why a length-dependent count works

A marked tile consists of its seed, its ordered list of $h$ entering colors and a marked offset. These data are equivalent to an $h$-address. The trits give all ancestor digits and within-run positions. Descending from the top, the index in each driver and the marked child's digit fix the entering color, and the previous digits determine the next index. Conversely the expanded tile and offset determine the address. Under the uniform address law $U_h$, every marked tile has probability $1/D_h$. Projection onto any shorter address preserves uniformity.

For a different experiment choose a seed and successive entering colors independently and fairly. Use $P$ for this probability. On a single list write $L_t$ for the length after $t$ expansions, $M_t=L_t/q^t$ and $B_t$ for the mean of $f$ there. Here the top seed stays fixed as $t$ increases. With the first $t$ bits revealed, counting the seed first, $M_t$ and $|B_t|$ are known. With the next fair bit $B_t$ takes opposite values $\pm z_t$ since the rows are complements. This includes $t=0$, where $M_0=1$. We have
$$
 0\le z_t\le1/3,\qquad M_{t+1}=M_t(1+B_t).
$$
Thus the likelihoods $M_t$ are a mean-one martingale. Let $Q$ weight the first $t$ bits by $M_t$. For every $g\ge0$, with $A_t$ the mean of $f$ on the full containing $t$-tile,
$$
 E_{U_t}[A_t^2 g(M_t)]=E_Q[B_t^2g(M_t)].
$$
In fact each unmarked oriented tile is weighted by $L_t/D_t$, and the possible terminal color has no effect on the square. This is an identity of single-depth marginals. The actual hierarchy at a site is never assumed to have distribution $Q$.

Since $(\sqrt{1+z}+\sqrt{1-z})/2\le1-z^2/8$ for $|z|\le1/3$ (square the left side and use concavity twice), telescoping under $P$ gives
$$
 \sum_{t\ge0} E_Q[B_t^2 M_t^{-1/2}]
 =\sum_{t\ge0} E_P[\sqrt{M_t}\, B_t^2]\le8. \tag{3}
$$

In an actual block allocate retention weight $r(x)=\min(1,h/(n_z\sqrt{M_h(z)}))$ at the occurrences of each occupied address. Its block mean is $C_h$. Counting occurrences gives
$$
 E[C_h b_h^2]/h
 \le 2 E_{U_h}[A_h^2 M_h^{-1/2}]+(2/h)E[(A_h-b_h)^2]. \tag{4}
$$
The first term sums by (3). This is the step where the deterministic count meets the random length calculation.

## Controlling tile and block averages together

Let $P_t$ be averaging on aligned $D_t$-blocks and $V_t=E(P_t f)^2$. These numbers are nonincreasing. Uniformly for $h/2\le H\le h$, set $k=\lfloor h/12\rfloor$. Then
$$
 E[(A_H-b_h)^2]\le V_k-V_h+C_1 e^{-c_1h}. \tag{5}
$$
Indeed, in each $D_h$-block discard the two possible partial $H$-tiles at cost $O(2^H/D_h)$. The number of complete $H$-tiles is at most $2+D_h(3/4)^H$. For $u$ consecutive digits the absence of triples gives expansion length at least $u+\lfloor u/3\rfloor\ge2+(4/3)(u-2)$. Apply this successively. On each complete tile $T$, replacing the mean of $f$ by the mean of $P_k f$ costs at most $4D_k/|T|$ since only two end blocks can be clipped. All means are bounded by one, so the squared difference costs at most $16D_k/|T|$ extra. Jensen on $T$ bounds the remaining sum by $E[(P_k f-P_h f)^2]=V_k-V_h$. The errors decay since $3^{1/12}(3/4)^{1/2}<1$.

Each single drop $V_i-V_{i+1}$ is counted with total weight at most $\sum_{i<h<12(i+1)}1/h\le1+\log12$. The drops sum to at most one. This proves (1) by (4). The same proof holds in a translated interval with its own aligned blocks in any full smooth hierarchy.

For the density conclusion, omit $h>N/2$ at bounded total harmonic cost. For fixed $\epsilon>0$, on any site with $|b_h|>\epsilon$ for every remaining height, the weighted energy is at least $\epsilon^2\sum C_h/h$. By (1), (2) and Markov's inequality these sites occupy $o(D_N)$ positions. Take maximal aligned blocks among the remaining heights with $|b_h|\le\epsilon$. They are disjoint and cover all other sites. In any prefix of length between $D_N/3$ and $D_N$ the possible last cut block costs at most $D_{\lfloor N/2\rfloor}=o(D_N)$. The mean of $f$ therefore tends to zero upon letting $\epsilon$ decrease. This proves the conclusion for every prefix length.

## A uniform bound for any band of log lengths

The following sharper lemma does not specify where the range must lie. Write $I_j=[j,j+1)$ for integers $j$, using natural logarithms here. Then
$$
 \boxed{\sum_{t\ge0} E_Q[B_t^2\,1_{\{\log M_t\in I_j\}}]
        \le C_2\min(1,e^j).} \tag{6}
$$
At current length ratio $u=M_t$ and next relative variation $z=|B_t|$, the conditional drop under $P$ of $\min(M_t,v)$ is exactly $(uz-|v-u|)_+/2$. For $u\in[e^j,e^{j+1})$ its support lies in $[2e^j/3,4e^{j+1}/3]$. Integrating against $dv/v$ on this interval gives at least $3uz^2/8$, by the triangle area and $v\le4u/3$ on the support. At all other $u$ the drop is nonnegative. Sum the drops and bound the initial integral by $\int\min(1,v)\,dv/v$ over the same finite interval. This is $O(\min(1,e^j))$. Change from $P$ to $Q$ to obtain (6).

Thus in (1) the cap may be $h\,w(\log M_h)$ for any nonnegative weight with
$$
 \mathcal L(w)=\sum_{j\in\mathbb Z}\min(1,e^j)\sup_{s\in I_j} w(s)<\infty, \tag{7}
$$
with the bound $C_3(1+\mathcal L(w))$. The weight can be chosen anew for each tested prefix at uniformly bounded cost. For example, one can give full linear credit up to a fixed multiple of normal length and penalize long tiles by $w(s)=(1+s)^{-1-\epsilon}$, with $\epsilon>0$ for $s>0$, taking $w=1$ for $s\le0$. One can also center a unit-width band at any arbitrarily large log length with a uniform bound. This does not authorize using a different band independently at each height for free.

## Counting at one depth with credit from many shorter depths

Use only $h=2^i\le N/2$ with $i\ge1$. Define a nonnegative allowance depending on a full $h$-address by
$$
 R_h(z)=g_h\sum_{h/2\le H<h} w(\log M_H(z)),\qquad g_h\ge1,
 \qquad
 C_h^*=\frac1{D_h}\sum_z\min(n_z,R_h(z)).
$$
For $w$ satisfying (7),
$$
 \boxed{\displaystyle \sum_{h=2^i\le N/2} \frac{E[C_h^* b_h^2]}{g_h}
      \le C_4(1+\mathcal L(w)).} \tag{8}
$$
This is useful when different shorter heights make different contributions to one allowance. In particular no single height must work for the entire block.

To see this, at each occupied $z$ distribute $\min(n_z,R_h(z))$ among the shorter heights in proportion to their contributions, using zero when $R_h(z)=0$. Distribute the resulting weights equally among the $n_z$ sites. Their sum per site is at most one. For each $H$ the weighted $A_H^2$ cost after dividing by $g_h$ is at most $E_{U_H}[A_H^2 w(\log M_H)]$ by projecting the uniform $h$-address. Each $H$ is used only once. For the errors it is necessary to bound the **maximum** of $|A_H-b_h|^2$ in the band, since the distribution across heights depends on the site.

Let $T_H$ average $f$ on intersections of $I_N$ with the actual $H$-tiles. These partitions nest. Put $a=h/2$. Doob's squared maximal inequality for the reverse martingale $T_H f-T_h f$ gives
$$
 E\max_{a\le H\le h}|T_H f-T_h f|^2
 \le4\big(\|T_a f\|_2^2-\|T_h f\|_2^2\big).
$$
These differences telescope on dyadic heights. Replacing clipped means by full means costs only $O(2^h/D_N)$ per band, since all clipped tiles lie in the end $h$-tiles. Apply (5) at $H=h$ and sum the drops over dyadic $h$ (bounded overlap). This proves (8). Any divergence in probability of $\sum C_h^*/g_h$ suffices for ordinary half-density by the same stopping argument.

For instance take $g_{2^i}=i$ and $w=1_{\{s\le \log K\}}$ for fixed $K>0$. Every address with $M_H\le K$ at a fixed positive fraction of its intermediate heights receives an allowance of order $h\log h$. A fixed positive average credit on most sites implies the required harmonic divergence if the positive-average condition holds uniformly **over earlier prefixes of the scale list on those sites**. A positive fraction of indices confined to the last half of the list would give only a bounded harmonic sum. The next argument also covers that case.

## The last band of indices and a separate fallback allowance

For a single fixed $w$ satisfying (7), the unweighted terms in (8) with $g_{2^i}=i$ obey
$$
 \frac1n\sum_{i\le n}E[C_{2^i}^*b_{2^i}^2]\longrightarrow0,
 \qquad n=\lfloor\log_2(N/2)\rfloor. \tag{9}
$$
Here is why a triangular array causes no difficulty. In the proof of (8) the tile terms before multiplication by $i$ are bounded by a **single summable sequence** of reference expectations over disjoint bands, independent of the interval. If its terms are $d_i$, then $n^{-1}\sum_{i\le n}i d_i\to0$ by truncation. The errors in the unweighted version sum to a constant because site weights total at most one even before division by $i$. Hence (9). It follows that a positive average of $C_h^*$ with probability tending to one suffices. More precisely for every $\eta>0$ one may allow a different $\delta>0$ provided the limiting lower probability of average credit at least $\delta$ is at least $1-\eta$.

One may add any allowance $r_h=o(h)$ to $R_h(z)$ in this last positive-average test. To justify combining the two results, let $\mathcal E$ consist of sites with $|A_H|\ge\epsilon$ for every $1\le H\le N/2$. Equation (5) at $H=h$ summed on dyadic heights and (9) imply
$$
 E[1_\mathcal E\sum_{i\le n} C_{2^i}^*]=o(n)
$$
by $\epsilon^2\le 2b_h^2+2|A_h-b_h|^2$ there. Equation (3) of the [sublinear-cap proof](https://chatgpt.com/space/page_ca5c1cee3504819196a9f03d5aaa4f23) gives the same estimate for the fallback credit. Use subadditivity of $\min(n_z,\cdot)$ and the probability hypothesis to obtain $\Pr(\mathcal E)\to0$. Stopping on maximal full tiles of small bias gives the conclusion, with at most $2^{N/2}$ sites clipped at a prefix endpoint. Only this fallback extension invokes the earlier five-selection argument.

The main open question is whether enough actual addresses receive credit. Length control alone cannot provide the required lower bound on how many times an address repeats.
