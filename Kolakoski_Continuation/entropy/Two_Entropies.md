# Two address entropies at a single pair of heights

**Kolakoski density research, 14 December 2026.** For each sufficiently long prefix one can test just one short address height and one longer height. The result permits much more local repetition than the linear cap and does not require any moving-window convergence. The cost is a separate condition on the address frequencies across the whole prefix. The finite inequalities below are unconditional. I have not proved that the actual counts have the asymptotics needed to finish the conjecture.

## The two statistics

Let $W=221121\ldots$ be the classical word after deletion of the initial 1. It is its own run-length sequence. Set $D_h=2\cdot3^h$, $I_N=[0,D_N)$, and sample a physical site $x$ uniformly in $I_N$. The $h$-address $z_h(x)$ consists of its digit and its first $h$ successive positions in ancestral runs, each a singleton, first of a double or second of a double. There are $D_h$ possible addresses.

Choose any integers $h\ge2$ and $9h\le K\le N$. Divide $I_N$ into aligned blocks of length $D_h$. Let $n_h(x)$ count the sites in the same block with the same $h$-address. Let $p_K(z)$ be the fraction of the **entire** prefix with $K$-address $z$. Put
$$
 d=E_x\log n_h(x),\qquad
 g=E_x\log(D_Kp_K(z_K(x))),\qquad
 L=1+d+g .
$$
All logarithms are natural. Both $d$ and $g$ are nonnegative. The first is the average entropy deficit in the small blocks, since an occupied address there has probability $n_h/D_h$. The second is the deficit from the maximum possible entropy $\log D_K$ in the entire prefix. If $K=N$, $g$ is the mean log multiplicity of the full $N$-address.

**Theorem.** Suppose for each sufficiently large $N$ there is a choice $h,K$ such that
$$
 \boxed{\qquad L=o(h),\qquad g=o\big(\log(h/L)\big).\qquad} \tag{1}
$$
Then the ordinary frequency of 2 is $1/2$.

For example, it suffices that $h\to\infty$, $d=O(h^{1-\epsilon})$ for a fixed $\epsilon>0$ and $g=o(\log h)$. One may always test $h=\lfloor N/9\rfloor$ and $K=N$ if those bounds hold there. At $\epsilon=1/2$ the allowed geometric mean of the local multiplicities is as large as $\exp(C\sqrt h)$ for any fixed $C$. The geometric mean of the long-address frequencies relative to uniform must then be $h^{o(1)}$.

There is also a collision version. Write
$$
 \Gamma=D_K\sum_z p_K(z)^2=E_x[D_Kp_K(z_K(x))].
$$
It suffices that $\Gamma L=o(h)$. This conclusion can be used even if $g$ is a positive fraction of $\log h$. The two sufficient hypotheses are different.

## A finite bound

Normalize the letters by $f(w)=(2w-3)/3$ and put
$$
 B_N=\sup_{D_N/3\le m\le D_N}
       \left|\frac1m\sum_{x<m} f(W_x)\right|.
$$
The supremum uses integer $m$. For every $T>0$,
$$
 \boxed{\displaystyle
 B_N\le \frac{2^{9h}}{D_N}
     +\frac{48L}{T}
     +\min\left\{1,\sqrt{\frac{27\Gamma(1+T)}h},
                   \frac{2(g+\log2)}{\log(h/[27(1+T)])}\right\}.} \tag{2}
$$
Omit the last entry of the minimum when its denominator is nonpositive. The constants are deliberately loose. Small numerical instances can give a vacuous bound.

For (1) use $T=\sqrt{hL}$. The last denominator is $\tfrac12\log(h/L)-O(1)$ as $h/L\to\infty$. For the collision version use $T=(hL^2/\Gamma)^{1/3}$. The two nonconstant errors then cost $O((\Gamma L/h)^{1/3})$ when $\Gamma L/h\le1$. The endpoint cost tends to zero because $N\ge9h$ and $h\to\infty$. Every large prefix belongs to one of the ranges defining $B_N$. The mean of $f$ is $(2\,\mathrm{freq}(2)-1)/3$.

## A comparison of precursor means

Here is a proof including the reference calculations used in the [earlier two-selection argument](https://chatgpt.com/space/page_e129f53a19988191ad3dfb9a5bbd04d8). The new step is to pay for the same squared means with two relative entropies.

Let $U_r$ be the uniform distribution on $r$-addresses. The digit is fair and the trits are independent uniform. An oriented tile of height $r$ consists of a seed digit and $r$ entering colors for expansion. At each step read the current word as run lengths and alternate colors starting with the chosen one. The tile with one offset marked is equivalent to an address. Indeed the trits give the ancestor digits and within-run positions. Descending from the seed, the marked parent index and the child's digit determine the entering color by parity, and expansion gives the next marked index. Conversely the expanded hierarchy and offset determine the address. Thus under $U_r$ an oriented tile is weighted by its length and its offset is uniform. Projection to any shorter address is uniform.

Fix an integer $8h\le H<9h$ and let $m_0=\lfloor h/2\rfloor$. For a physical site let $A_{r,j}$ be the mean of $f$ in the precursor on row $j$ of its containing $r$-tile. Count rows from the physical row 0. Write $A_H=A_{H,0}$, and for $1\le j\le m_0$ put
$$
 v_j=A_{H,j},\qquad u_j=A_{h,j},\qquad K_j=\text{digit of the row-}j\text{ ancestor},\qquad
 S=\sum_j v_j^2 .
$$
Both means at row $j$ change sign if the marked row-$j$ digit is flipped at fixed higher trits. Indeed the entering color at that final expansion changes, complementing the whole word. Thus their squares and product use only the higher trits.

Use the four sums
$$
 Z_1=\sum_j(v_j-v_j^2),\quad Z_2=\sum_j(v_j-v_ju_j),\quad
 Z_3=\sum_j(1/K_j-2/3)v_ju_j,\quad
 Z_4=\sum_j v_j u_j/K_j.
$$
Pointwise,
$$
 S=Z_2-Z_1+\tfrac32(Z_4-Z_3). \tag{3}
$$
Under $U_H$ each of the first three satisfies
$$
 E\exp(\theta Z_l-\theta^2 S/2)\le1,\qquad \theta\in\mathbb R. \tag{4}
$$

To see this for $Z_1$, reveal the seed and colors from the top. At step $j$ the two possible means are $a,-a$ and their probabilities are $(1+a)/2,(1-a)/2$. The row has a known length before its color is revealed. Its next expansion multiplies the length by $(3/2)(1\pm a)$. Every further fair color choice averages to another factor $3/2$ by complementarity, giving exactly these weights when counting final marks. Hence the conditional mean of $v_j$ is $v_j^2$.

For $Z_2$ also reveal the index of the marked ancestor in row $h$ when reaching that row. The two pairs of means are $(a,a')$ and $(-a,-a')$. Only marks descending from that particular letter now count, so the weights are $(1\pm a')/2$. Thus the conditional mean of $v_j$ is $v_j u_j$ in this revelation. For $Z_3$ reveal the trits in decreasing index order. The product $v_j u_j$ is already known, while $K_j=1,2$ with probabilities $1/3,2/3$ and $E(1/K_j)=2/3$. In each case the centered difference has conditional range at most $2|v_j|$ and $v_j^2$ is predictable. Conditional Hoeffding and iteration prove (4).

For the fourth sum take any fixed vector $w$. Under $U_h$ the quantities $u_j/K_j$ are centered given higher trits, since the two possible values of $u_j$ are opposite. Consequently
$$
 E_{U_h}\exp\left(\theta\sum_j w_j u_j/K_j-\theta^2\sum_j w_j^2/2\right)\le1. \tag{5}
$$

## Paying with the two empirical entropies

For probabilities $P,Q$ and any $F$ with $E_Q e^F\le1$ we have $E_P F\le D(P\Vert Q)$ by Jensen applied after change of measure. Use this on (4) with $P$ the full-prefix empirical $K$-address law, projecting onto its $H$-address. The reference law projects to $U_H$. Each signed expectation $E_x[\pm Z_l]$ for $l=1,2,3$ is therefore at most
$$
 g/\theta+(\theta/2)E_x S\qquad(\theta>0). \tag{6}
$$

Call a small block good if wholly contained in one $H$-tile. On good blocks the vector $v$ is constant. In (5) use $w=v$ on each such block, and $w=0$ on the remaining blocks. The same Jensen estimate with the empirical $h$-address law in each block gives, after averaging blocks,
$$
 E_x Z_4\le d/\theta+(\theta/2)E_x S + m_0\,\Pr(\text{bad block}).
$$
The last term restores the omitted blocks, using $|Z_4|\le m_0$.

There are no triples in any row. A segment of $t$ letters expands to at least $t+\lfloor t/3\rfloor\ge2+(4/3)(t-2)$ letters. Iterating gives at most $2+D_N(3/4)^H$ complete $H$-tiles in the prefix. Since the prefix begins at a full boundary, the bad fraction is at most $D_h[(3/4)^H+3/D_N]$. In particular $m_0\Pr(\text{bad block})\le1$ for $h\ge2$, using $3(3/4)^8<0.301$ and $N\ge9h$.

In (3) use (6) with the indicated signs and the fourth estimate. At $\theta=1/8$ we obtain
$$
 \frac{11}{16}E_x S\le 28g+12d+\frac32,\qquad
 E_x S\le48L. \tag{7}
$$
This holds individually at every indicated $H$.

## Counting opportunities under the uniform address law

Now sample $H$ uniformly from $8h$ through $9h-1$, independently. Under uniform addresses,
$$
 E_{H,U_K}\left[A_H^2\,1_{\{S\le T\}}\right]\le\frac{3(1+T)}h . \tag{8}
$$
Indeed, take a single uniform string of $9h$ trits, writing $X_s=A_{9h,s}^2$ for $1\le s\le h+m_0$. For $s=9h-H$, the joint law of $X_s,\ldots,X_{s+m_0}$ equals the law of $A_H^2,v_1^2,\ldots,v_{m_0}^2$. This uses only that the higher trits are independent uniform and the squares ignore the marked digit in their own row.

Scan the possible $s=1,\ldots,h$. Take the first index whose next $m_0$ terms sum to at most $T$ and cover that index and those next terms. Continue after the covered interval. There are at most three such disjoint intervals and each carries mass at most $1+T$ since $X_s\le1$. Every eligible index is covered. Divide by $h$ and average to get (8).

## Returning to every physical prefix length

Put $Y=3|A_H|1_{\{S\le T\}}\in[0,1]$. Its reference second moment is at most $27(1+T)/h$. By Cauchy–Schwarz the empirical expectation of $Y$ is at most $\sqrt{27\Gamma(1+T)/h}$, since the squared reference norm of the empirical likelihood is $\Gamma$.

For the entropy alternative, use a coin with conditional success probability $Y$ under each law. Let $p$ be its empirical success probability and $u$ its reference probability. Relative entropy decreases when only the coin is retained, by the log-sum inequality, so
$$
 g\ge p\log(1/u)-\log2,\qquad u\le\sqrt{27(1+T)/h}.
$$
If $u=0$, also $p=0$. This proves the other entry of the minimum in (2). By (7) and Markov the excluded event $S>T$ has empirical probability at most $48L/T$.

Finally replacing $f$ by its full $H$-tile mean over the first $m$ sites changes the sum only in the tile cut by $m$. The change is at most $(2/3)2^H$. Divide by $m\ge D_N/3$ to bound this cost by $2^{9h}/D_N$. The absolute mean of the remaining sum is at most $3E_x|A_H|$. Average over $H$ and apply the preceding estimates. This proves (2).

## Discarding arbitrary exceptional sites and choosing the long height separately

There is a version that only needs a count bound on most sites. Let $M,R\ge1$. For each $9h\le k\le N$ form the histogram $p_k$ in the whole prefix and put
$$
 G=\left\{x:n_h(x)\le R,\quad
              \min_{9h\le k\le N}D_kp_k(z_k(x))\le M\right\},\qquad
 \delta=\Pr_x(G^c),\qquad J=1+\log R+\log M .
$$
The minimum may also use any fixed nonempty subset of the indicated heights. Then for every $T>0$,
$$
 \boxed{ B_N\le \frac{2^{9h}}{D_N}+\delta+
       \frac{48J}{T}+\sqrt{\frac{27M(1+T)}h}.} \tag{9}
$$
Thus $\delta\to0$ and $M(1+\log R+\log M)=o(h)$ suffice. One can take $T=(hJ^2/M)^{1/3}$ as before. In particular for any fixed nonnegative $\alpha,\beta$ with $\alpha+\beta<1$, the thresholds $M=h^\alpha$, $R=\exp(h^\beta)$ work. The exceptional sites may have arbitrarily large multiplicities.

To verify the minimum over heights, on an auxiliary infinite address stop at the first $k$ in the list whose observed frequency is at most $M/D_k$. The stopped address cylinders are disjoint. A stopped cylinder has empirical mass at most $M$ times its uniform mass. Therefore the empirical subprobability of sites in $G$ projected to any $H\le9h$ is bounded by $M U_H$. Dropping the local condition enlarges that subprobability, so dependence of the block condition on the site creates no problem. In each small block the projected $h$-address subprobability of $G$ separately is bounded by $R U_h$.

For clarity, if a subprobability $\nu$ has density $r\le C$ relative to a probability $U$, $C\ge1$, and $E_U e^F\le1$, then
$$
 \int F\,d\nu\le 1+\log C .
$$
Indeed $r F\le r\log r-r+e^F$ and $\int r\le1$. Thus the first three changes of measure now cost $1+\log M$ each, and the last costs $1+\log R$. More precisely a subprobability of mass $p$ costs at most $p\log C-p\log p$ by normalizing first, with zero cost when $p=0$. Applying this sharper estimate with $-p\log p\le1/e$ shows that the right hand side of the first inequality in (7) becomes at most
$$
 28\log M+12\log R+40/e+3/2 .
$$
In particular $E_x[1_G S]\le48J$. The reference bound (8) transfers with factor $M$ on $G$. By Cauchy–Schwarz this pays the square root in (9). Dropping $G^c$ costs at most $\delta$ because $3|A_H|\le1$. The same endpoint calculation proves (9).

The stopping rule uses nested cylinders measured against the **same** prefix histogram at every depth, meaning all histograms use the same set of physical sites. It cannot be replaced in this proof by a first hit of the aligned local count in a different physical partition at every depth. The latter hit can depend on data outside the address cylinder.

## A concrete target

For instance, set $h=\lfloor N/9\rfloor$, take only $k=N$ in (9), and choose $\alpha=1/3,\ \beta=1/2$. Ordinary half-density would follow if the fraction of sites satisfying both
$$
 n_h(x)\le e^{\sqrt h},\qquad n_N(x)\le h^{1/3}
$$
tended to one. Here $n_N$ counts exact $N$-addresses in the full prefix, which is a single $D_N$-block. No assumption about a prescribed distribution of tile lengths enters this test. The constants make it an asymptotic target, far outside the heights of the finite scans.


## What remains

The argument needs the two statistics on the same prefixes. Establishing the local estimate for one subsequence and the global estimate for a different one would not imply (1). An isolated pair of successful heights in a single finite prefix also cannot suffice. The theorem gives a count problem with no unknown reference-law constants or moving-window assumptions.

