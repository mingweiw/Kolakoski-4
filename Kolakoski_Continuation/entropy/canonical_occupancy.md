# A credit test using canonical return probabilities

A selection made at a later height can tell us exactly which earlier selections failed. Under uniform addresses the condition that these earlier selections failed is nested as the later height varies. To make the first later hits disjoint one must include the hit itself. The resulting price is a ratio of two occupancy scores, one measured in the actual interval and one under the canonical law. No uniform lower bound on either score is assumed.

## Statement

Use the notation of the [two-selection estimate](https://chatgpt.com/space/page_e129f53a19988191ad3dfb9a5bbd04d8). Thus $D_h=2\cdot3^h$, $I$ has length $D_N$, $E$ uses a uniform physical site in $I$ and $a_h$ is its digit and $h$ trits in a smooth hierarchy. Write $b_h$ for the mean of $(2W-3)/3$ in the containing aligned $D_h$ block and $n_z(B)$ for the number of occurrences of address $z$ in $B$.

Let $U$ be the law of a uniform digit and independent uniform trits to infinite depth. This determines nested marked tiles. Almost surely these give all the addresses in any finite window around the mark. Indeed the chance that the mark is within $l$ sites of either end of its height $j$ tile is at most $2l(2/3)^j$, by counting oriented tile types. This law is horizontally stationary for finite windows. Conditional on the unmarked height $j$ tile the mark is uniform, so translating by a fixed distance changes window probabilities by a quantity tending to zero with $j$.

For each $h$ choose an integer $r_h$ between $1$ and $3^h$ and put $L_h=r_h D_h$. Define
$$
 \begin{aligned}
 q_h(z)&=\frac{1}{r_h}E_U\min\{n_z([0,L_h)),r_h\},\\
 w_h(z)&=\frac{1}{r_h|I|}\sum_{J\subset I:\ |J|=L_h}\min\{n_z(J),r_h\}.
 \end{aligned}
$$
In particular $r_h=1$ gives the canonical probability of seeing $z$ in a block of length $D_h$. The actual score $w_h$ uses all sliding windows and divides by $|I|$ to allow for the two ends. Both scores lie in $[0,1]$. Larger choices of $r_h$ permit repeated sightings in a longer block. Define the **actual** credit on an aligned block $B$ of length $D_h$ by
$$
 C_h^\delta(B)=D_h^{-1}\#\{z:n_z(B)>0,\ q_h(z)\ge\delta w_h(z)\}.
$$
For $0<\delta\le1$ and $1\le h_1<\cdots<h_n\le N/2$ increasing by factors at least two,
$$
 \boxed{\quad\sum_i E[C_{h_i}^\delta b_{h_i}^2]
 \le C(1+\log^*(1/\delta)).\quad} \tag{1}
$$
As usual $\log^*$ counts iterations of $\log_2$ to reach one or less. All constants in (1) are independent of the list, the choices of $r_h$, the interval and the hierarchy. The restriction is per address. It includes every address with $q_h(z)\ge\delta$, and allows much smaller $q_h(z)$ if the actual score is small too. There is no threshold on the actual fraction of distinct addresses in a block.

Consequently for every $\epsilon>0$ one can give each occupied address the credit
$$
 \big(1+\log^*\max(1,w_h(z)/q_h(z))\big)^{-1-\epsilon}
$$
and obtain a constant bound $C_\epsilon$ in (1). To see this, group according to $2^k\le1+\log^*\max(1,w_h(z)/q_h(z))<2^{k+1}$ and apply (1) at the reciprocal of the largest allowed ratio in the group. The canonical denominator is positive because the mark itself is one occurrence with probability $1/D_h$. Both conclusions hold for all heights through $N/2$ with weight $1/h$, by taking maximizers in dyadic bands and using separate lists for the even and odd bands. Divergence in probability of the resulting sum of actual credits, omitting $b_h^2$, implies ordinary half-density by the stopping argument of the two-selection estimate. That divergence remains open.

## A selector with an independent random offset

At a marked site choose an independent uniform offset in $[0,L_h)$ and take the length $L_h$ block $J$ with the mark at that offset. Use an additional independent uniform coin to accept the site with probability
$$
 \min\{1,r_h/n_{a_h}(J)\}. \tag{2}
$$
All randomness here is independent between heights. On the canonical law the conditional probability of acceptance given $a_h=z$ is exactly $q_h(z)$. Indeed by stationarity, summing over offsets, the probability of acceptance with address $z$ is
$L_h^{-1}E_U\min\{n_z([0,L_h)),r_h\}$. Divide by $1/D_h$.

The canonical table can be replaced by a finite one. Compute $q'_h(z)$ by the conditional acceptance procedure, using a uniform $16h$ address and rejecting when the sampled block is not fully contained in the height $16h$ tile. The margin estimate at the start, divided by the probability $1/D_h$ of conditioning, gives
$$
 0\le q_h(z)-q'_h(z)\le 2D_h L_h(2/3)^{16h}.
$$
Since $q_h(z)\ge1/D_h$, the relative error is at most $16(81(2/3)^{16})^h$, exponentially small uniformly in $z$. Thus the version with $q'_h$ is finite and conservative, and for sufficiently large heights its scores differ by at most a factor of two from the full ones.

In the actual hierarchy reject unless $J\subset I$. Summing over offsets and sites gives
$$
 P\{\text{actual acceptance},\ a_h=z\}
 =\frac{1}{L_h|I|}\sum_{J\subset I:\ |J|=L_h}\min\{n_z(J),r_h\}
 =\frac{w_h(z)}{D_h}.
$$
For expectations at a single uniform site this offset procedure is equivalent to placing a randomly shifted grid of length $L_h$ over $I$ and using the containing block. Inside every full block the expected number accepted per address is at most $r_h$. Thus on acceptance the address subprobability is dominated by $U_h$, the uniform height $h$ marginal. Also, if a parameter is constant on a block, this same domination holds within that block with that parameter fixed.

Work within one index class modulo four. If $h=h_i$ let $l_i$ be $D_{2h_{i-4}}$ when there is a previous height in the class, and zero otherwise. Impose the following further conditions on actual acceptances, denoting the resulting event by $G_i$.

* The address satisfies $q_h(a_h)\ge\delta w_h(a_h)$.
* The whole height $h$ tile is in $I$ and the mark has at least $l_i$ sites of the tile on either side.

On the canonical law impose the same threshold (using the precomputed table $w_h$ from $I$) and the same margin condition, with no interval restriction. Call this event $G_i^U$. The margin is determined by $a_h$. Its failure costs at most $2l_i(2/3)^h$ on actual acceptances by uniform domination. This decays exponentially since $l_i\le D_{\lfloor h/8\rfloor}$. The two clipped end tiles cost at most $2\cdot 2^h/D_N$.

Write $A_h$ for the whole height $h$ tile mean. We have
$$
 \sum_i E[C_{h_i}^\delta b_{h_i}^2]\le C+
 C\sum_i E[1_{G_i}A_{h_i}^2]. \tag{3}
$$
First replace $b_h$ by $A_h$ at one site of each counted address per aligned $D_h$ block. Use $b_h^2\le2A_h^2+2(b_h-A_h)^2$. The errors sum to a constant by the tile and block comparison (5) in the [length estimate](https://chatgpt.com/space/page_7e925f3ea4b881918500acadd0353ec2), telescoping with bounded overlap. The value $A_h^2$ is fixed by the address. For each shifted grid an $L_h$ block meets at most $r_h+1$ original blocks. The number of original representatives of each address in it is therefore at most $2\min(n_z(J),r_h)$. This proves the comparison to (2), apart from the two clipped grid blocks costing at most $2L_h/D_N$. These costs sum to a constant since $2h_i\le N$. The further trimming errors were bounded above.

## Transferring the first later hit

For fixed $i$ let $M_i=\bigcup_{j>i}G_j$ in its class. For every nonnegative function $F$ of the first $s\le16h_i$ trits and the digit,
$$
 E[1_{M_i}F]\le\delta^{-1} E_{U_s}F. \tag{4}
$$
At the first later hit $j$, the margin in the height $h_j$ tile ensures that every tested block at a strictly intermediate index $k$ lies in this tile. All the intermediate tile containment tests hold, since this large tile is contained in $I$. Thus given the $h_j$ address and the independent intermediate offsets and coins, the event of no intermediate hit is readable, and is exactly the same event as in the canonical construction on this address.

More explicitly, let $Z_j$ be the set of $h_j$ addresses satisfying the threshold and margin. Write $p_j(z)$ for the probability of no intermediate hit on such an address, averaging the earlier coins and offsets. The actual contribution at the first later hit $j$ is at most
$$
 E_{U_{h_j}}[F\,1_{Z_j}p_j w_{h_j}]
$$
by the exact actual acceptance formula at $j$, dropping the current tile containment test. The canonical contribution at its first later hit $j$ is exactly
$$
 E_{U_{h_j}}[F\,1_{Z_j}p_j q_{h_j}].
$$
Indeed the intermediate decisions read no randomness past the $h_j$ address other than their own offsets and coins. Conditional on the address they are independent of the current acceptance. The second display is at least $\delta$ times the first. Sum over the disjoint canonical first hits to obtain (4). Omitting $q_{h_j}$ would remove precisely the factor that makes these reference events disjoint.

## Finishing the estimate

Take $i_0=C_0+\lceil 3\log_2(2/\delta)\rceil$. The initial $i<i_0$ terms of the left side of (1) cost $O(1+\log^*(1/\delta))$ by (11) in the two-selection estimate at cap one. Apply (3) to the remaining terms. For $h=h_i$ put $d_h=\|P_h f\|_2^2-\|P_{9h}f\|_2^2$, where $f=(2W-3)/3$ and $P_t$ averages on clipped actual tiles. Then
$$
 E[1_{G_i\cap M_i} A_h^2]
 \le C d_h+C\delta^{-1}\left(e^{-ch}+e^{-cT}+(1+T)/h\right) \tag{5}
$$
for $T\ge1$.

Here are the details of the application of (4)–(6) of the two-selection estimate. Fix $8h\le H<9h$. On $M_i$ the height $H$ tile is complete in $I$ by the later hit. Discard sites within $L_h$ of its endpoints at cost $2\delta^{-1}L_h(2/3)^H$ by (4) here. This decays exponentially because $9(2/3)^8<1$. On all other sites the shifted block of (2) is inside the height $H$ tile, so its precursor vector $v$ is constant there. The lower-depth exception of the two-selection estimate costs $2e^{-cT}$ on $G_i$ by the block domination following (2). Its higher-depth exception costs $6\delta^{-1}e^{-cT}$ on $M_i$ by (4) here. Outside both exceptions the sum of squares of the first $\lfloor h/2\rfloor$ precursor means of this tile is at most $T$. The reference expectation of $A_H^2$ with this restriction, averaged over $H$, is $O((1+T)/h)$ by the vertical counting estimate. Apply (4) here once more and use $A_h^2\le2A_H^2+2|P_h f-P_H f|^2$ on complete tiles, paying at most $2d_h$ in expectation. This proves (5).

The $d_h$ telescope with bounded overlap. Taking $T=C_1 i$ for $C_1$ sufficiently large, the other terms sum to $O(\delta^{-1}\sum_{i\ge i_0}(1+i)2^{-i})=O(1)$. The sets $G_i\setminus M_i$ are disjoint within the class and hence cost at most one. Summing the four classes proves (1).
