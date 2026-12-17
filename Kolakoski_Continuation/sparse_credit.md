# Charging a sparse set of heights using the first selected block

The earlier [two-selection argument](background/916.md) bounds the sum of credited squared biases for distinct addresses by a constant times the iterated logarithm of the number of tested heights. The following estimate replaces the length of the entire list by a parameter of the **individual block**. Arbitrarily many intervening heights with very little credit have no cost in the fixed-threshold estimate.

## Statement

Write $D_h=2\cdot3^h$. On an interval of $D_N$ sites in a smooth hierarchy use the aligned $D_h$-blocks. Let $C_h$ be the number of different digit-and-trit addresses in a block divided by $D_h$ and $b_h$ the mean of $(2W-3)/3$ there. Expectations below refer to a uniform physical site. Take any list $1\le h_1<\cdots<h_n\le N$ with $h_{i+1}\ge 2h_i$. Write $\log^* t$ for the number of applications of $\log_2$ needed to reach at most one from $t\ge1$.

For $0<\delta\le1$ we have
$$
 \boxed{\ \sum_i E[C_{h_i} b_{h_i}^2\,1_{\{C_{h_i}\ge\delta\}}]
   \le K(1+\log^*(1/\delta)).\ } \tag{1}
$$
Consequently for every $\epsilon>0$,
$$
 \boxed{\ \sum_i E\left[
 \frac{C_{h_i}b_{h_i}^2}{(1+\log^*(1/C_{h_i}))^{1+\epsilon}}
 \right]\le K_\epsilon.\ } \tag{2}
$$
In (1) and (2) we can also sum over **all** integer heights with additional weight $1/h$. Divide the heights into dyadic bands and pick a height of maximum expectation in each band. Split these picks into two lists by parity of the band index. The sum of $1/h$ over each band is at most one.

Thus on the classical word it suffices that the sum of the weights in (2) with $b_{h_i}^2$ removed tend to infinity in probability. One may just as well use all heights with weight $1/h$. Use $h\le N/2$ in the prefix $[0,D_N)$. The minimum absolute mean tends to zero in probability by (2), and the maximal disjoint small-mean blocks cover almost all sites. Each prefix of length in $[D_N/3,D_N]$ cuts at most one stopped block of size at most $D_{\lfloor N/2\rfloor}$. This proves the usual half-density conclusion under the hypothesis.

The older list-length test and (2) can each be useful. Nothing here proves either required divergence.

## Preparing the selectors

In every $D_h$-block with $C_h\ge\delta$, take one complete copy of each oriented $h$-tile type occurring completely in the block. Each such copy gives all offsets once, so at most one representative per address is present. The loss from discarding the possibly clipped end tiles is at most $2\cdot2^h/D_h$. Within each chosen tile retain only whole aligned $D_{\lfloor h/8\rfloor}$-blocks. This extra loss is at most
$$
 2 D_{\lfloor h/8\rfloor}\,2^{h+1}/D_h=O(e^{-a h}),
$$
since there are $2^{h+1}$ possible types and $3^{1/8}(2/3)<1$. Set the selector empty on ineligible blocks. Call the resulting set $G_i$ at $h=h_i$. On an eligible block its relative mass is between $C_h-K_0 e^{-ah}$ and $C_h$. Moreover for $F\ge0$ depending on any first $r\le h$ trits and the digit,
$$
 E[1_{G_i} F\mid D_h\text{-block}]\le E_{U_r}F, \tag{3}
$$
where $U_r$ gives every address weight $1/D_r$. The geometric alignment is the only change needed in the local selections.

Put $i_0=C_0+\lceil4\log_2(2/\delta)\rceil$, taking $C_0$ large and absolute. For $i<i_0$, equation (11) of the [earlier estimate](background/916.md) at cap one gives total cost $O(1+\log^* i_0)=O(1+\log^*(1/\delta))$. For $i\ge i_0$ the selected fraction is at least $\delta/2$ on every eligible block since $h_i\ge 2^{i-1}$. Work separately in each residue class of $i$ modulo four among these later indices.

## A single domination for all future selections

Fix $i$ in the class, put $h=h_i$ and take $L_i=\bigcup_{j>i}G_j$ in the class. For every $r\le 16h$ and every nonnegative function of an $r$-address,
$$
 E[1_{L_i}F]\le(2/\delta)E_{U_r} F, \tag{4}
$$
whenever a later index exists. In fact, visit the larger heights in decreasing order, stopping at the first selection. The survival event before visiting $j$ is constant on each $D_{h_j}$-block. Each earlier visit, at height at least $16h_j$, selected a union of whole such blocks. Among surviving eligible blocks at $j$, at least fraction $\delta/2$ stops. Their total masses, summed over visits, are at most $2/\delta$ since the stops are disjoint. On each of these blocks apply (3) to the stopping sites. Summing gives (4). The bound uses no estimate on the length of the list beyond $i$.

## Using the two-selection inequality

Here are details of how to apply the earlier result. For fixed $8h\le H<9h$, write $A_{r,j}$ for the mean on the precursor at row $j$ of the containing $r$-tile. Put $v_j=A_{H,j}$, $u_j=A_{h,j}$, $K_j$ equal to the ancestor digit and $S=\sum_{1\le j\le\lfloor h/2\rfloor}v_j^2$. On a block contained in a single complete $H$-tile the vector $v$ is constant. Equations (4) and (5) in the earlier proof compare $\sum v_j u_j/K_j$ to $2S/3$ from below and to $(S+T)/100$ from above, with $T\ge1$. The first exception is an $H$-address event costing $O(\delta^{-1}e^{-cT})$ on $L_i$ by (4) here. The second costs $O(e^{-cT})$ on $G_i$ by (3) here. Outside those exceptions $S\le T$.

Use the earlier (6) to bound the reference expectation of $A_{H,0}^2 1_{\{S\le T\}}$ averaged over the indicated $H$ by $O((1+T)/h)$. On $L_i$ this costs at most $2/\delta$ times as much. The earlier (7) pays the block replacement error once, with $d_h=\|P_h f\|_2^2-\|P_{9h}f\|_2^2$ for projections onto the actual clipped tiles and $f=(2W-3)/3$. On blocks crossing a tile boundary every site is within $D_h$ of its own tile endpoint. As in the earlier (8) this costs $O(\delta^{-1}D_h(2/3)^H)$ by (4) here. The two end tiles cost $O(2^H/D_N)$. The presence of a later height ensures $16h\le N$. Thus
$$
 E[1_{G_i\cap L_i} b_h^2]
 \le K_1\left(d_h+\delta^{-1}\left[e^{-c'h}+e^{-c'T}+(1+T)/h\right]\right). \tag{5}
$$
If there is no later height the left side is zero.

The $d_h$ telescope with bounded overlap. Take $T=C_1 i$ with $C_1$ sufficiently large. The remaining terms cost at most $O(\delta^{-1}\sum_{i\ge i_0}(1+i)2^{-i})=O(1)$. Finally the sets $G_i\setminus L_i$ are disjoint in the class, so their total cost is at most one. Restore the exponentially small trimming errors and sum over the four classes to prove (1).

For (2), group the blocks by $2^k\le1+\log^*(1/C_h)<2^{k+1}$ for $k\ge0$. Each group lies above a fixed credit threshold with $1+\log^*(1/\delta)\le 1+2^{k+1}$, by inverting the iterated logarithm at an integer. Its cost after division is $O(2^{-\epsilon k})$. Summing proves the claim.

