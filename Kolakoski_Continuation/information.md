# The information in a biased Kolakoski prefix under a one-sided window bound

The two directions of the nested prefix sums give different conclusions. A condition on **upward deviations alone** fixes the information rate of a physical address at the logarithm of the limiting prefix mean. A condition on **downward deviations alone** makes the future color lists have zero information rate. The conditions concern ordinary moving windows, with an exponent allowed to tend to zero. No count assumption is made.

Use $W=221121\ldots$, $q=3/2$, $S(n)=\sum_{i<n}W_i$. Let $T_+(R,t)$ be the upper limit as $M\to\infty$ of the fraction of $i<M$ for which $(S(i+R)-S(i))/R>S(M)/M+t$. For $T_-$ use the strict lower inequality with $-t$. Put
$$
 b_\pm(t)=\min\left(1,\liminf_{R\to\infty}
         \frac{-\log T_\pm(R,t)}{\log R}\right).
$$
Write $(+)$ or $(-)$ for the respective condition
$$
 \int_0^{1/4} b_\pm(t)\frac{dt}{t^2}=\infty.
$$
For instance, $T_\pm(R,t)=O_t(R^{-ct/\log(1/t)})$ at all sufficiently small fixed $t$ suffices for any $c>0$.

Suppose $S(M)/M\to\lambda\ne q$ along some subsequence. Sample $i$ uniformly below $M$. Its physical $h$-address consists of $W_i$ and $h$ positions in successive ancestral runs. Its outward list consists of the parities of $i,S(i),\dots,S^{\circ(h-1)}(i)$. Take any further limit law of all finite addresses and lists along the given subsequence, with marginals $\mu_h$ for addresses and $\nu_h$ for lists. Logs are natural.

**Theorem.** For every $\epsilon>0$ there is $c_\epsilon>0$ such that
$$
 \begin{array}{ll}
 (+)&
 \displaystyle\Pr_{\mu_h}\!\left\{
 \left|-\frac1h\log\mu_h(z)-\log\lambda\right|>\epsilon
 \right\}=O_\epsilon(e^{-c_\epsilon h}),\\[4pt]
 (-)&
 \displaystyle\Pr_{\nu_h}\!\left\{
 -\frac1h\log\nu_h(s)>\epsilon
 \right\}=O_\epsilon(e^{-c_\epsilon h}).
 \end{array}
$$
The rates consequently hold almost surely and for Shannon entropy divided by $h$. For entropy, the residual set of exponentially small mass contributes $o(1)$ even to the unnormalized entropy because the alphabets have size at most $2\cdot3^h$.

In particular under $(+)$ an entropy rate strictly above $\log\lambda$ along even a subsequence of address depths refutes that biased limit. Under $(-)$ a positive upper phase entropy rate suffices. Either argument by itself leaves the corresponding extremal information case open.

## A common device

Each integral condition implies concentration in first mean of the moving-window means about the prefix mean. The signed difference averages to $O(R/M)$, so the average absolute difference has upper limit at most $2t+2T_\pm(R,t)$, which can be made arbitrarily small. Thus all prefix lengths comparable by fixed factors along the given subsequence have mean tending to $\lambda$. Indeed replacing the first $L$ digits of a length-$M$ prefix by their forward windows costs at most $R/L$ in the mean, and the remaining error is at most $M/L$ times the average absolute error for the larger prefix. This applies to every fixed number of forward or inverse clock steps. All limits in $M$ below are taken with $h$ fixed first.

Here is the tolerance choice used in both arguments. Given any small $t_0>0$, let $t_k=2^{-k}t_0$, $b_k=b_\pm(t_k)$. Given a fixed small $a>0$, run stages $J,J-1,\ldots,0$ with numbers of steps
$$
 \left\lfloor \frac{a h d_k}{16t_k}\right\rfloor,\qquad
 d_J=b_J,\qquad d_k=b_k-b_{k+1}\quad(k<J).
$$
These can cover $h+1$ steps with $J$ fixed independently of $h$, since
$$
 \sum_{k=0}^J d_k/t_k=b_0/t_0+\tfrac12\sum_{k=1}^J b_k/t_k\longrightarrow\infty.
$$
Truncate at the desired step count. Throughout stage $k$, the sum of $4t_\ell$ over all steps so far, with multiplicities, is at most $a h b_k/4$.

For an interval of length at least $e^{2ah}$ use windows of size $R=\lfloor e^{ah}\rfloor$. The mean changes by at most $e^{-ah}$ on averaging forward windows within the interval. If the interval mean violates the chosen one-sided bound about $\lambda$ with tolerance $2t_k$, then at least a fixed positive fraction of its sites violate the corresponding window bound relative to the ambient prefix mean at tolerance $t_k$. The fraction can be taken $t_J/2$ for large $h$ and then large $M$, by the unit range of the digits. The upper limiting fraction of such window violations is at most $\exp(-a h b_k/2)$ for large $h$. Only finitely many tolerances occur.

## The physical direction

Fix $0<\alpha<1/2$, put $m=\lfloor(1-\alpha)h\rfloor$, $g=|\lambda-q|$, and take $a>0$ with $4a<\alpha\log(4/3)$. Use $(+)$ and $0<t_0<g/8$. For a complete $h$-tile in the physical prefix let $Y_j$ be the mean on its precursor in row $j$, $1\le j\le m$. Its physical length divided by its row-$j$ length is $\prod_{i=1}^jY_i$. In stage $k$ stop at the first row with length below $e^{2ah}$ or $Y_j>\lambda+2t_k$. Up to and including that first failure,
$$
 \lambda^{-j}\prod_{i=1}^jY_i\le 2e^{a h b_k/4}.
$$
Indeed each earlier multiplier divided by $\lambda$ is at most $e^{2t_\ell}$ and the failing one is bounded by two.

The row-$j$ precursors are disjoint inside $[0,M_j)$, with $M_j=\max\{n:S^{\circ j}(n)\le M\}$ and $M_j/M\to\lambda^{-j}$. The number of its $(h-j)$-tiles is at most $C((3/4)^{h-j}M_j+1)$ by iterating the parent bound from absence of triples. Short precursors therefore occupy at most $C e^{2ah}(3/4)^{h-j}$ of that row in upper limit. The others that fail occupy at most $C_J e^{-a h b_k/2}$ by the window argument. Transferring back to physical mass costs at most $2e^{a h b_k/4}$ by the product bound. Both terms remain exponentially small after summing over all $j$. The clipped endpoint costs at most $2^h/M$.

Write $B=\lambda^{-m}\prod_{i=1}^mY_i$. Summing $1/B$ over complete tiles with physical weights gives at most $\lambda^m M_m/M\to1$. Thus for any $\eta>0$, $B<e^{-\eta h}$ has exponentially small physical probability. On the remaining successful tiles
$$
 e^{-\eta h}\lambda^m\le\prod_{i=1}^mY_i\le(\lambda+2t_0)^m .
$$
For $\lambda<q$ all $Y_i$ are below $q$. For $\lambda>q$, the number at most $q$ is at most $(\eta h+2t_0m)/\log(\lambda/q)$ by taking logs. Hence for any chosen $\delta\in(0,1/2)$ we can arrange at most $\delta m$ sign exceptions by taking $t_0,\eta$ sufficiently small.

Fix the seed and the first $h-m-1$ expansion colors, which determine the row-$m$ length $L$. The two choices at each next row give complementary words. Designate as preferred the color giving the desired sign, choosing either one in a tie. A set of positions at which to use the other color specifies the next $m$ colors recursively. The terminal color is free, so there are at most $2\exp(m H(\delta))$ choices with $H$ the binary entropy in nats. Each resulting tile supplies at most $L(\lambda+2t_0)^m$ addresses. The sum of $L$ over all fixed prefixes of colors and seeds is $3^{h-m}$, since oriented tiles with an offset are in bijection with a digit and trits, and the unused terminal color would double the count. In this bijection the trits identify ancestor digits and child positions, and descending from the top the color at the marked child determines each entering color by run parity. Thus a set of at most
$$
 2\cdot 3^{h-m} e^{mH(\delta)}(\lambda+2t_0)^m
$$
addresses has all but exponentially small mass. Also each such good address has mass at most $e^{\eta h}\lambda^{-m}$ because its tile has at least $e^{-\eta h}\lambda^m$ offsets and every complete occurrence supplies all of them with equal multiplicity. Goodness is determined by the oriented tile. Take $\alpha,\delta$ and then $t_0,\eta$ small enough that the cardinality is at most $e^{(\log\lambda+\epsilon/2)h}$ and the atom bound at most $e^{-(\log\lambda-\epsilon/2)h}$. Atoms of mass below $e^{-(\log\lambda+\epsilon)h}$ inside this set have aggregate mass at most $e^{-\epsilon h/2}$. This proves the first assertion.

## The outward direction

Use $(-)$, fix a small $a>0$ and take $K=\lceil e^{2ah}\rceil$. From the $K$-letter word starting at each $i<M$ expand along its own entering colors. Its row-$j$ length is $L_j=S^{\circ j}(i+K)-S^{\circ j}(i)$ and mean $Y_j=L_{j+1}/L_j$. The lengths never decrease. At stages $j=1,\ldots,h$ use the lower requirement $Y_j\ge\lambda-2t_k$.

On the first failure at $j$, $K\lambda^j/L_j\le 2e^{ah b_k/4}$, since $Y_0\ge1$ and earlier successful ratios give $\lambda/Y_i\le e^{4t_\ell}$ when $t_0<1/8$. Sum interval lengths on the failing starts. Each site belongs to at most $K$ row-$j$ intervals, all contained in the prefix of length $S^{\circ j}(M+K)\sim M\lambda^j$. The window estimate therefore bounds the upper limiting fraction of failing starts by $2C_J e^{-a h b_k/4}$. Summing over $j$ still gives an exponentially small bound.

Also $E[L_{h+1}/(K\lambda^{h+1})]\to1$ by the same covering, since all interior points are covered exactly $K$ times. Hence the ratio exceeds $e^{\eta h}$ only with exponentially small probability. If $\lambda>q$, choosing $2t_0<g=|\lambda-q|$ ensures all successful $Y_j$ exceed $q$. If $\lambda<q$, each $Y_j\ge q$ adds at least $\log(q/\lambda)$ to the log ratio, whereas each other successful step costs at most $4t_0$. Including $Y_0$ costs at most $\log2$. Thus at most $\delta h$ exceptions occur off an exponentially small set, by taking $\eta,t_0$ sufficiently small.

The number of possible seed words is at most $C K^D$ for an absolute finite $D$. A length-$K$ window uses at most $3K/4+4$ parent letters, by the no-triple bound. Pad the driver on the right to that rounded length, record the initial color and offset, and repeat until the size is bounded. This uses $O(\log K)$ bits. Given the seed word, the $h$ future colors are determined by the preferred sign and the exception set, as before. Hence all but exponentially small mass lies on at most $C K^D e^{hH(\delta)}$ lists. Taking $a,\delta$ sufficiently small proves the second assertion by the same atom-counting argument.

## A consequence for raw words

Let $\rho_n$ be the distribution of the length-$n$ forward window along any further empirical limit on the same prefixes. Under $(+)$, for every $\epsilon>0$ there is $d_\epsilon>0$ such that
$$
 \rho_n\{w:n^{-1-\epsilon}\le \rho_n(w)\le 40/n\}
 \ge1-O_\epsilon(n^{-d_\epsilon}).
$$
In particular $H(\rho_n)/\log n\to1$. The upper atom bound uses the elementary repetition estimate proved below.

Choose $h=\lceil(1+u)\log n/\log\lambda\rceil$ with $u>0$ small. The proof for physical addresses gives, except for mass exponentially small in $h$, tiles of length at least $e^{(\log\lambda-\eta)h}$ and addresses of mass at least $e^{-(\log\lambda+\eta)h}$. Choose $u$ and then $\eta$ so the first is at least $n^{1+u/2}$ and the second at least $n^{-1-\epsilon}$ for large $n$. The last $n$ sites of those long tiles cost at most $n^{-u/2}$ in mass. At any other site the address fixes the forward window, giving the lower atom bound. The polynomial count of raw words used above controls the remaining entropy.

For completeness, the repetition estimate follows by ruling out a fortieth power. Suppose a periodic row of integer period $p$ agrees on $[12,40p-12)$ with an actual segment. This holds initially if there is such a power. The periodic row has no triples and cannot be constant, by agreement. Number its run starts $i_j$ with $i_0$ the first nonnegative one, so $i_0\le1$ and $i_{j+p'}=i_j+p$ for the number $p'\ge2$ of runs per period. The run lengths on $[14,40p'-14)$ agree with the genuine derivative, as $i_{14}\ge14$ and $i_{40p'-14}\le40p-13$. The range contains all triples of the periodic run-length row. Thus three successive runs cover at least four sites, implying $i_{12}\ge16$ and $i_{40p'-12}\le40p-15$. Agreement in the next row therefore holds on $[12,40p'-12)$, with $p'\le3p/4$ by cyclic summation. Indefinite descent is impossible. Repeated length-$n$ words at distance at most $n/40$ would contain such a power, giving $\rho_n(w)\le40/n$ in the empirical limit.
