# A finite inequality for one native prefix

Let $W=221121\ldots$, $S(n)=\sum_{i<n}W_i$, $P(n)=\max\{k:S(k)\le n\}$, and $D_h=2\cdot3^h$. Fix integers $1\le m<h\le N$, a window length $R\ge1$ and a cap $L\ge1$. In each aligned block of $D_h$ sites in the first $D_N$ sites, credit at most $L$ copies of each digit and $h$-trit address. Write $c$ for the credited fraction of all sites. Let
$$
 M_j=P^j(D_N),\qquad
 \lambda_j=M_{j-1}/M_j,\qquad
 B=\#\{1\le j\le m:|\lambda_j-3/2|\ge g\}
$$
for $g>0$. Use the ordinary observed moving deviations
$$
 G_j=\frac1{M_j}\sum_{i<M_j}
 \left|\frac{S(i+R)-S(i)}R-\frac{S(M_j)}{M_j}\right|.
$$
Then
$$
 \boxed{\displaystyle c\le \frac{2^h}{D_N}+L(2/3)^B+
 (1+2/g)\left(\sum_{j=1}^m\frac{G_j}{\lambda_j}+
 C R\left[(3/4)^{h-m}+\frac{2^m}{D_N}\right]\right).}
$$
Here $C$ is absolute. The bias signs may vary from step to step. All observations use the same classical word and every size is finite.

For each complete $h$-tile $T$, write $I_j(T)$ for its precursor interval at row $j$, $Y_j$ for that precursor's digit mean and $w_j(T)=|I_j(T)|/M_j$. The precursor intervals at a given row are disjoint in $[0,M_j)$. We have $w_{j-1}=Y_j w_j/\lambda_j$. Thus
$$
 \sum_T|w_{j-1}-w_j|
 \le G_j/\lambda_j+(1+R\,\#\{T\})/M_{j-1}.
$$
Indeed replacing interval digits by forward window means costs at most $R$ in the sum on each interval. The difference between $S(M_j)$ and $M_{j-1}$ is at most one. The number of complete tiles is at most $C(M_j(3/4)^{h-j}+1)$ by iterating the parent bound from the absence of triples. Since $M_j\ge D_N/2^j-1$, summation gives the parenthesized expression in the box.

On a step counted by $B$, if $Y_j$ fails to lie strictly on the prescribed side of $3/2$, then $|Y_j-\lambda_j|\ge g$ and $w_{j-1}\le(2/g)|w_{j-1}-w_j|$. By telescoping, $w_0$ is bounded by $1+2/g$ times the total variation of its weights. Summing gives the last term in the box. The clipped tile costs at most $2^h/D_N$.

Finally under uniform addresses, each oriented tile has weight proportional to its length by the marked-tile bijection. Reveal the entering colors in expansion order, from the seed toward the physical row. The two complementary choices at a precursor have probabilities proportional to their digit means. Indeed summing lengths over any remaining free colors multiplies the current digit sum by a common factor at that depth. The two means sum to three and are at most two each. Thus the conditional chance of matching any prescribed strict sign is at most $2/3$. Requiring the $B$ signs leaves at most $D_h(2/3)^B$ addresses, by successive conditioning. Each contributes at most $L$ credited sites in a block. This proves the inequality.

For example, let $N=h\to\infty$ and $m=\lfloor h/2\rfloor$, use $R=\lfloor(11/10)^h\rfloor$. If the credited fraction stays bounded below for $\log L=o(h)$ and $\sum_{j=1}^m G_j\to0$ on that same subsequence, then $B=o(h)$ at every fixed $g>0$. Consequently any existing ordinary mean must equal $3/2$, even though the estimate used only one physical prefix at each selected height.
