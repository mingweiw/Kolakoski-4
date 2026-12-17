# A two-scale density test with intervals chosen separately at every site

The [two-selection comparison](https://chatgpt.com/space/page_e129f53a19988191ad3dfb9a5bbd04d8) gives a bounded total energy for the following test. The two intervals witnessing small repetition can have different lengths, different endpoints and arbitrary positions around the marked site. The shorter address depth can be chosen after seeing the site. A single threshold allows an exponential of a power of the depth for one count when the other count is small.

The test is conditional. I have not proved its divergence for the classical word, or a constant bound for the original single count at fixed cap.

## Definitions and the finite estimate

Let $I$ be any finite interval of a smooth row with its full hierarchy. An $H$-tile consists of the descendants of one letter $H$ rows above the physical sites. Write $T_H(x)$ for the whole such tile containing $x$, and $A_H(x)$ for the mean of $(2w-3)/3$ over its letters. The $H$-address records the physical digit and the successive positions through $H$ generations, each a singleton, first of a double, or second of a double. There are $D_H=2\cdot3^H$ possible addresses.

For any integer interval $J\subset I$ containing $x$, define
$$
 d_r(J,x)=\frac{D_r}{|J|}\#\{y\in J:\ a_r(y)=a_r(x)\}.
$$
This is the local frequency relative to a uniform address. At $|J|=D_r$ it is just the multiplicity, including the occurrence at $x$.

Define two scores, for $H\ge64$,
$$
 U_H(x)=\max\left(1,\min_{x\in J\subset I}d_H(J,x)\right),
 \qquad
 L_H(x)=\max\left(1,\min_{\substack{\lceil H/8\rceil\le k<H\\
                       x\in J\subset I\cap T_H(x)}} d_k(J,x)\right).
$$
Logs are natural. For any $\epsilon>0$ put
$$
 G_H(x)=1\left\{ U_H(x)(1+\log L_H(x))\le
                  \frac{H}{(\log H)^{2+\epsilon}}\right\}.
$$

**Theorem.** With uniform sampling on $I$ and any finite upper depth,
$$
 \boxed{\displaystyle
 \sum_{H\ge64}\frac{1}{H} E_I[G_H A_H^2]\le C_\epsilon .} \tag{1}
$$
The sum may be extended to infinity by nonnegativity. For example, one may accept $U_H\le H^\gamma$ and $L_H\le\exp(H^\beta)$ for any fixed nonnegative exponents with $\beta+\gamma<1$, for all sufficiently large $H$.

On the classical word $W=221121\ldots$, use $I=[0,D_N)$. The following is sufficient for ordinary half-density, with no assumption of convergence:
$$
 \sum_{64\le H\le N/2}\frac{G_H(x)}H\ \longrightarrow\ \infty
 \quad\text{in probability under uniform sampling on }I. \tag{2}
$$
Indeed the probability that every enclosing tile in this range has absolute mean at least $\eta$ tends to zero, by (1), (2) and Markov. Take maximal tiles in this range with absolute mean below $\eta$. They are disjoint and cover all but $o(D_N)$ sites. At any prefix length between $D_N/3$ and $D_N$, at most one of the tiles is cut at the right end, costing at most $2^{N/2}$ sites. The complete tiles have total absolute charge bounded by $\eta$ times their total length. Send $\eta$ to zero.

## Counting on intervals without paying for all their endpoints

Write $\mathcal U_r$ for uniform address law at height $r$. Fix a nonempty integer interval $B$ and $R\ge1$. Let $F$ be the sites $x\in B$ admitting any $x\in J\subset B$ with $d_r(J,x)\le R$. For every nonnegative function $g$ of the $r$-address,
$$
 E_B[1_F g]\le2R E_{\mathcal U_r}g. \tag{3}
$$
For one address $z$, cover all qualifying occurrences by the union of their witnessing intervals. Take a subfamily minimal for covering that union. Its multiplicity is at most two. If three intervals share a site, the one reaching farthest left and the one reaching farthest right cover the third, or one interval contains both others. Thus the sum of the lengths is at most $2|B|$. The number of sites with address $z$ covered is at most $2R|B|/D_r$. Sum over $z$. The subfamily can be chosen separately for each address.

## The two probability bounds

Let $m=\lfloor H/32\rfloor$. Let $A_{s,j}$ be the mean of $(2w-3)/3$ on the precursor at row $j$ of the containing $s$-tile. For fixed $k$ in the allowed range and $1\le j\le m$, set
$$
 v_j=A_{H,j},\quad u_j=A_{k,j},\quad K_j=\text{digit at the marked ancestor in row }j,
 \quad S_H=\sum_{j=1}^m v_j^2,\quad Z_k=\sum_{j=1}^m v_j u_j/K_j.
$$
The vector $v$ is constant throughout each $H$-tile. It will be a parameter when (3) is applied on its intersection with $I$.

For $T\ge1$ take $\eta=1/100$. The two bounds needed are
$$
 \begin{aligned}
 \mathcal U_H\{Z_k<2S_H/3-(7\eta/3)(S_H+T)\}&\le6e^{-cT},\\
 \mathcal U_k\left\{\sum_{j=1}^m w_j u_j/K_j>
              \eta\left(\sum_{j=1}^m w_j^2+T\right)\right\}
 &\le2e^{-cT}\qquad\text{for fixed }w.
 \end{aligned} \tag{4}
$$
These are (4)–(5) of the [two-selection argument](https://chatgpt.com/space/page_e129f53a19988191ad3dfb9a5bbd04d8). Only $m<k<H$ is needed here. The first estimate uses the three centered quantities
$$
 v_j-v_j^2,\qquad v_j-v_ju_j,\qquad
 (1/K_j-2/3)v_j u_j
$$
in decreasing order of $j$, each in its own filtration. A uniform address is a tile sampled in proportion to its length followed by a uniform offset. This is because the seed, entering colors and marked offset correspond bijectively to the digit and ordered trits. Revealing entering colors from the top, the two terminal orientations at row $j$ have conditional probabilities $(1\pm v)/2$ for opposite signed means $\pm v$. The length in the next row multiplies by $(3/2)(1\pm v)$ and further complementary choices average out. If the chosen $k$-subtile position is also revealed when row $k$ is reached, only marks in that subtile count, so the probabilities instead use its own signed means. These two revelations prove the first two centerings. The third uses the trits in descending order. Both means change sign together when the digit changes at fixed higher trits, and $E(1/K_j)=2/3$. The conditional ranges have lengths at most $2|v_j|$ with $v_j^2$ predictable. Conditional Hoeffding gives the first bound by subtracting the first two sums and using the third. For the second, $u_j/K_j$ is centered given the higher trits, because the probabilities of $K_j=1,2$ are $1/3,2/3$ and $u_j$ changes sign. Apply conditional Hoeffding again.

Set $F_H(M,R)=\{U_H\le M,\ L_H\le R\}$, for $M,R\ge1$. The first exception in (4) has physical mass at most $12M e^{-cT}$ on $\{U_H\le M\}$ by (3) on $I$. For the second, apply (3) separately within each $I\cap T_H$ with $w=v$. It costs at most $4R e^{-cT}$ on sites witnessing the lower condition with this $k$. Sum over at most $H$ choices of $k$. If the site belongs to $F_H(M,R)$ and neither exception applies for a witnessing $k$, (4) forces $S_H\le T$. Apply (3) once more on $I$ to get
$$
 E_I[1_{F_H(M,R)} A_H^2]
 \le C H(M+R)e^{-cT}
       +2M E_{\mathcal U_H}[A_H^2 1_{\{S_H\le T\}}]. \tag{5}
$$
There is no cost for boundary tiles. The second test used the intersection with the observed interval and the true full-tile vector as a fixed parameter on that intersection.

## Coupling all depths in one band

For $D=2^i\ge64$ couple the uniform laws for $D\le H<2D$ by a common uniform address at depth $2D$. In its tile put $X_j=A_{2D,j}^2$. The squares do not depend on the marked digit at their own level, since changing that digit complements the full precursor word and preserves the higher trits. Thus for $s=2D-H$, the list $X_s,\ldots,X_{s+m}$ has the joint law of $A_H^2,v_1^2,\ldots,v_m^2$ by the independent uniform trits.

Scan the positions $1\le s\le D$ that meet the condition on the sum of the following $m$ entries. From the first eligible position take an interval of length $1+\lfloor D/32\rfloor$, then resume immediately after that interval. There are at most $33$ intervals, each costing at most $1+T$ including its first entry. All eligible positions are covered. Hence
$$
 \sum_{D\le H<2D} E_{\mathcal U_H}[A_H^2 1_{\{S_H\le T\}}]\le33(1+T). \tag{6}
$$

Within this band put $P_D=2D/(\log D)^{2+\epsilon}$. The desired event is empty when $P_D<1$. Otherwise split it by $M\le U_H<2M$ with $M$ a power of two from one through $P_D$. In this group $L_H\le R=\exp(P_D/M)$. Apply (5) with upper cutoff $2M$, choosing $T=C'(\log D+P_D/M)$ with $C'$ sufficiently large. The first term costs $O(D^{-3})$ uniformly. By (6) the second term, after weighting by $1/H$ and summing in the band, costs at most
$$
 C\frac{M\log D+P_D}{D}
$$
per group. Summing over powers of two costs $O(P_D\log D/D)=O((\log D)^{-1-\epsilon})$, plus the negligible first terms. This is summable over dyadic $D$, proving (1).

## A variation allowing an address depth above the tested tile

The upper test in (5) can also be made by an adaptive partition. Start at the whole interval $I$ and each fixed depth-$H$ address $z$, with the product cell $I\times[z]$. Split any cell by a partition of its physical interval, by the three possible extensions of its address, or by both. The choices can depend on all actual counts. Stop on cells $J\times[y]$ where the frequency of the extended address $y$ in $J$ is at most $M/D_{|y|}$, with $|y|$ denoting its trit depth. Discard any other cells at a finite horizon. The physical sites captured with their own address in a stopped cell obey (3) at depth $H$ with factor $M$ in place of $2M$. Indeed the cells are disjoint in the product, and their product masses sum to at most $|I|/D_H$ for each initial $z$. The argument of (5)–(6) is unchanged. Arbitrary overlapping cells varying both depth and position independently are not covered by that partition argument.
