# Concentration of expansion growth when linear address credit coexists with bias

The [linear cap argument](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3) extracts polynomially large length weights on a set of positive reference probability. This note upgrades the conclusion to **almost every list on a single deterministic subsequence**, with a fixed positive exponent. It also proves that in the logarithmic entropy case one sees many large digit deviations on distinct dyadic scales with probability tending to one.

Throughout, $P$ is the fair law of the seed and successive entering colors. The length after $n$ integrations is $L_n$, $q=3/2$, $M_n=L_n/q^n$, and $Q$ has density $M_n$ on the first $n$ bits of the list. Write

$$
 B_t=M_{t+1}/M_t-1,\quad a_t=E_Q B_t^2,\qquad I_n=E_Q\log M_n.
$$

Here $B_t$ is the average of $(2w-3)/3$ after $t$ integrations. Its sign uses the last color and its magnitude ignores that color. The first seed choice plays the same role at $t=0$. Logs are natural.

## Statement

Assume the credit hypothesis of the [linear cap argument](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3) on the classical word. More explicitly, at heights $h_j=2^j\le N/2$ credit at most $C h_j$ occurrences per address in each aligned block of $2\cdot3^{h_j}$ sites. For a uniform site in the prefix of $2\cdot3^N$ sites, assume that for every $\eta>0$ some $\delta>0$ gives limiting lower probability at least $1-\eta$ that the average credited fraction in its blocks exceeds $\delta$.

**Theorem.** If ordinary half-density fails, there are $c>0$ and deterministic $N_k\to\infty$ such that

$$
 Q\left\{\inf_{m\ge N_k} M_m\ge N_k^c\text{ for all sufficiently large }k\right\}=1. \tag{1}
$$

Moreover either $I_{N_k}/\log N_k\to\infty$, in which case $c$ can be replaced simultaneously by every fixed exponent after thinning, or for some $\epsilon,d>0$ and $Q$-almost every list, at least $d\log N_k$ disjoint bands $[2^j/16,2^j/8)\subset[1,N_k)$ contain a time $t$ with $|B_t|\ge\epsilon$, for all sufficiently large $k$.

Thus the linear cap criterion suffices for half-density if for each $c>0$ there is a positive lower limit of $Q\{M_N<N^c\}$ as $N\to\infty$. The lower limit can depend on $c$. Neither this additional control nor the credit hypothesis has been proved for the classical word.

## Exact input from the address argument

All we import from the [earlier proof](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3) is the following finite conclusion, immediately after its equation (2). There exist $\epsilon,\delta>0$ and arbitrarily large $N$ for which at least $\delta\log N$ distinct indices $j$, with $h_j\le N/2$, satisfy

$$
 Q\{G_j\ge\epsilon\}\ge\delta,\qquad
 G_j=\max_{h_j/16\le t<h_j/8}|B_t| . \tag{2}
$$

Indeed each extracted chunk lies in one such band, and a given band has only boundedly many possible predecessors. Discarding finitely many small heights does not matter. Below we use $j\ge 6$.

## A lower tail for the log likelihood

For either ordered pair $(A,D)=(Q,P)$ or $(P,Q)$ write $X_n=\log(dA_n/dD_n)$ and $J_n=E_A X_n$. Thus in the first direction $X_n=\log M_n$ and $J_n=I_n$. With $b=\log(3/2)$, for $u,v>0$ and $J_n>0$,

$$
 A\{X_n\le u-v\}\le (u+b)/J_n+e^{-v}. \tag{3}
$$

To prove this, conditional on any fixed history through time $t$, the likelihood $M_{t+s}/M_t$ on the next $s$ bits under $P$ is an average of $M_s$ over permutations of $s$ fair bits. In fact the $L_t$ letters at time $t$ each contribute one summand. The first unrevealed color gives the digit of that letter, up to the known alternating flip. The remaining colors are transported past the preceding letters by a triangular binary permutation. Convexity, using $x\log x$ or $-\log x$ according to the direction, gives

$$
 0\le E_A(X_n-X_t\mid\mathcal F_t)\le J_{n-t}\le J_n. \tag{4}
$$

The last inequality is monotonicity of relative entropy on the increasing finite fields. The same estimate holds at a bounded stopping time by applying it on every possible history.

Stop at the first crossing of $u$ through time $n$, or $n$ if none. At the stop $X$ is at most $u+b$, since each upward log increment is bounded by $b$ in both directions. By (4), $J_n\le u+b+J_n A\{\text{crossing}\}$. On crossing, the conditional probability of a drop of at least $v$ from the crossing value by time $n$ is at most $e^{-v}$ by the inverse likelihood martingale under $A$. This proves (3). The identical estimate holds with $\inf_{m\ge n}X_m$ on the left by the same maximal inequality.

If $I_N/\log N$ is unbounded on the sequence in (2), select a subsequence on which it tends to infinity. For any fixed $c>0$ use $u=2c\log N$ and $v=c\log N$ in (3), with the infimum version. The probability of the lower event tends to zero. Choose successively larger $N_k$ for exponents $k$ with failure probabilities at most $2^{-k}$. This proves the first alternative by Borel–Cantelli.

## Independent trits and shifted expansion lists

For a list $x=(a,c_1,c_2,\ldots)$ the first expansion gives $a$ children. The child at position $i=0,\ldots,a-1$ receives list

$$
 y=(c_1,g_{c_1}^{\,i}(c_2,c_3,\ldots)),\qquad
 g_d(cz)=(3-c)g_c^d(z).
$$

The maps $g_d$ are permutations of all finite prefixes, compatibly in their length, by induction. For each of the three possible labels $(a,i)$ there is an inverse map $\phi_{a,i}$ reconstructing $x$ from $y$. It determines one extra initial bit of the output for each known input prefix.

A sequence of independent uniform labels $\tau_1,\tau_2,\ldots$ determines a list $x$ by composing these inverse maps in that order, with the first map outermost. The first $t$ bits need only $t$ labels. Every prefix of $t$ bits has exactly $L_t$ label histories reaching it, one for each marked leaf of its tile. Its probability is therefore $L_t/3^t$, exactly $Q$. Deleting $k$ labels gives a new list $x'$ of law $Q$ independent of the deleted labels. This is the list of the selected child after $k$ descents.

In a common realization, for $t\ge k$,

$$
 E\left( |B_t(x)|-|B_{t-k}(x')|\right)^2
       \le a_{t-k}-a_t. \tag{5}
$$

Conditional on the top $t$ bits, the mark is uniform on the $L_t$ leaves, so its enclosing descendant tile after $k$ steps is picked proportionally to its length. Supply a fair common last color to all leaves, carrying it through the successive descendant tiles. The signed mean of the picked descendant then averages to the signed whole-tile mean. Its magnitude agrees with $|B_{t-k}(x')|$, because that value ignores the last color. The mean squared difference of the signed quantities is consequently $a_{t-k}-a_t$. Taking magnitudes gives (5), including monotonicity of $a_t$.

Under $Q$, the sign of $B_t$ given magnitude $z$ and the history of $t$ bits has probabilities $(1\pm z)/2$. The mean contribution to $I_n$ is at least $z^2/2$, by two differentiations of the binary relative entropy as a function of $z$. In particular

$$
 \sum_{t<n} a_t\le 2 I_n. \tag{6}
$$

## Many separated bands when entropy is at most logarithmic

It remains to treat $I_N\le C\log N$ on the sequence in (2). Monotonicity and the disjoint intervals $[h_j/64,h_j/32)$ give

$$
 \sum_{6\le j:\ h_j\le N/2} h_j a_{h_j/32}\le128 I_N .
$$

Discard bands with $h_j a_{h_j/32}>256 C/\delta$. There remain at least $(\delta/2)\log N$ indices satisfying (2), henceforth denoted by $\mathcal J_N$.

For $i<j$ in $\mathcal J_N$ with $j-i\ge 2$ take $k=h_i/8\le h_j/32$. The earlier $G_i$ depends only on the first $k$ labels. Replace $G_j$ by $G'_j$ computed on the remaining independent list $x'$ using times $t-k$ in its maximum. By (5),

$$
 E(G_j-G'_j)^2
 \le\sum_{h_j/16\le t<h_j/8}(a_{t-k}-a_t)
 \le k a_{h_j/32}\le C'2^{i-j}.
$$

The telescoping in the second inequality is important. It avoids paying a separate error of size $a_{t-k}$ for each time. Independence and Cauchy–Schwarz now give $|\operatorname{Cov}(G_i,G_j)|\le C''2^{(i-j)/2}$. Adjacent indices use the trivial constant bound. Thus the variance of the sum of the retained maxima is $O(\log N)$, while its expectation is at least $\epsilon\delta^2(\log N)/2$.

By Chebyshev, with probability $1-O(1/\log N)$ a fixed positive multiple of $\log N$ bands have a maximum above a fixed positive threshold. To see this, the number of bands is at most $2\log N$ and each maximum at most $1/3$, so take a threshold below $\epsilon\delta^2/16$. The bands are disjoint, hence with the same probability $\sum_{t<N} B_t^2\ge c_1\log N$ for some $c_1>0$.

Finally,

$$
 E_Q\left[M_N^{-1/2}\exp\left(\tfrac18\sum_{t<N}B_t^2\right)\right]\le1 .
$$

At each step the conditional expectation of the inverse square-root multiplier is $(\sqrt{1+z}+\sqrt{1-z})/2\le e^{-z^2/8}$, which follows by squaring. Therefore $M_N\ge N^{c_1/8}$ except with probability $O(1/\log N)+N^{-c_1/16}$. By the inverse likelihood maximal inequality the probability of a subsequent fall below $N^{c_1/16}$ from that event is at most $N^{-c_1/16}$. Pass to a subsequence with summable failure probabilities. This proves (1) and the second alternative.

## A general distributional consequence

In either direction of (3) suppose $J_n\to\infty$. The variables $X_n/J_n$ have only nonnegative, mean-one subsequential distributional limits $Z$. Each satisfies

$$
 E[(Z-u)_+]\le \Pr(Z>u),\qquad E[(Z-u)_+]\le e^{-u}\quad(u\ge0). \tag{7}
$$

In particular $\Pr(Z\le u)\le u$. The second inequality says that $Z$ is dominated by a mean-one exponential variable in convex order.

Here are details for uniform integrability and the first inequality. Given any stopping history, the future log likelihood increase $Y$ to time $n$ has $E(Y_-)\le1$ by the inverse likelihood inequality and $EY\le J_n$ by (4). Starting from that history, the conditional probability of reaching a further increase $w>0$ by time $n$ is at most $(J_n+1)/w$. Indeed the log likelihood is a submartingale, so its conditional terminal expectation on crossing is at least the crossing value. Iterating at successive increases $2(J_n+1)$, allowing overshoot at most $b$ each time, gives an exponential upper tail for the normalized maximum. The negative tail of $X_n$ is bounded by $e^{-v}$ at depth $-v$. This proves the assertions about the possible limits and their means.

Stop at the first crossing of $uJ_n$. Conditional on crossing, the expected terminal positive excess over $uJ_n$ is at most $b+J_n+1$. The crossing probability is at most $A\{X_n>(u-\nu)J_n\}+e^{-\nu J_n}$ for every $\nu>0$. Divide by $J_n$, take a convergent subsequence, then let $\nu$ decrease to zero at continuity points. This gives the first inequality of (7) initially at continuity points $u>0$. Approximation from above gives it for all $u\ge0$. For $F(u)=E[(Z-u)_+]$ the first bound says $F'(u)\le-F(u)$ almost everywhere, giving the second bound since $F(0)=1$. Finally $F(u)\ge1-u$ gives the stated probability inequality.

The concentration result does not exclude the coexistence of linear credit with rare biased epochs. It describes how large the length weights would then have to be, including in the case of zero entropy rate.

## Quantitative lower tails and a fair-list consequence

Here is a stronger finite conclusion at **every sufficiently large** $N$ satisfying (2). Write $m=\log N$ and $R_N=-E_P\log M_N$. There are constants $c,d>0$ depending only on $\epsilon,\delta$ such that

$$
 Q\left\{\inf_{t\ge N}M_t<N^d\right\}\le e^{-c\sqrt m},
 \qquad R_N\ge c\sqrt m. \tag{8}
$$

If $I_N\le m^A$ for a fixed $A$, both occurrences of $\sqrt m$ can be replaced by $m/\log m$, adjusting constants depending on $A$. In particular $R_N=o(\sqrt{\log N})$ suffices to close the linear cap argument. This is a condition on the **fair** log loss and makes no upper-growth assumption on $I_N$.

First suppose $I_N>e^{\sqrt m}$. Use (3) in its infimum form with $u=2m,v=m$ to get the first conclusion of (8). Otherwise use **all** the indices satisfying (2), listed in increasing order. Their number $s$ lies between $\delta m$ and $2m$. By (6) and monotonicity, the preceding comparison of maxima, for $j-i\ge2$, gives

$$
 E|G_j-G'_j|\le C_0\sqrt{I_N}\,2^{-(j-i)/2}. \tag{9}
$$

When coupling a whole tail of this list against an earlier index $i$, use the same deleted prefix of $h_i/8$ trits for every later comparison. The resulting vector is independent of all the earlier maxima, although its individual time windows have shifted.

Split the list by its ordinal positions modulo $r=\lceil C_1\sqrt m\rceil$. Each class has $l$ entries with $c_2\sqrt m\le l\le C_2\sqrt m$ when $m$ is large. For each class, retain its initial maximum unaltered. Replace each other maximum by the shifted variable computed after deleting the trits through the end of its preceding band in that class. All replacements and the initial maximum are independent, as their trit intervals are disjoint. By (9), with $C_1$ sufficiently large the mean absolute error per replacement is at most $e^{-2\sqrt m}$. Every replacement has mean at least $\epsilon\delta/2$ for large $m$. Hoeffding's inequality and then Markov's inequality for the total replacement error show that the original sum in this class is at least $\epsilon\delta l/8$ except with probability $O(e^{-c_3\sqrt m})$. A union bound over the classes gives a total of order $m$ with the same type of exception. The disjoint-band argument and the inverse likelihood maximal inequality used above prove the first assertion of (8).

For the stronger estimate assume $I_N\le m^A$. Set $\theta=1/\log m$, $\mu=\epsilon\delta$. Select a binary subdivision of the ordered list. A leaf is a packet of $b=\lceil\log m\rceil$ consecutive entries. For a node with $2^p$ leaf packets put two copies of its child pattern side by side and skip the following number of original list positions between them.

$$
 r_p=\left\lceil C_4(\log m+\theta b2^p)\right\rceil . \tag{10}
$$

More explicitly, for a pattern with $2^L$ leaf packets, the number of required positions is

$$
 2^L b+\sum_{p=1}^L2^{L-p}r_p\le C_5 2^L b
$$

whenever $L\le\log_2(2m)$, since $\theta L$ is bounded. Take $2^L$ the greatest power of two below $s/(2C_5 b)$. The number $b2^L$ of retained entries is at least a fixed positive multiple of $m$.

For each node let $Z$ be the exponential of $-\theta$ times the sum of its retained maxima. At a leaf, convexity on $[0,b]$ gives

$$
 E Z\le 1-(1-e^{-\theta b})\mu\le e^{-\mu/2}.
$$

At an internal node with children $Z_1,Z_2$ apply (9) with $i$ the last retained index of the left child, using the same shifted list for the right child. Since the exponential is $\theta$-Lipschitz in the sum and the ranks on the right are distinct, the geometric series yields

$$
 |E Z-E Z_1 E Z_2|\le C_6\theta m^{A/2} 2^{-r_p/2}.
$$

Indeed comparison with the independent copy costs this amount twice, absorbed in $C_6$. The product of the two expectations is at least $\exp(-\theta b2^p)$. Take $C_4$ large depending on $A$. By (10) the error divided by that product is at most $m^{-2}$ uniformly in $p$. Iterating the relative upper bound gives $E Z_{\rm root}\le \exp(-\mu 2^L/3)$ for all large $m$. Exponential Markov now bounds the probability that the retained sum is below $\mu 2^L/(6\theta)$ by $\exp(-\mu 2^L/6)$. The threshold is of order $m$, and the exponent is of order $m/\log m$. This proves the stated improvement for $Q$.

Finally, $P\{M_N\ge N^d\}\le N^{-d}$. Apply the binary relative entropy inequality to the event $E=\{M_N<N^d\}$,

$$
 R_N\ge P(E)\log(1/Q(E))-\log 2.
$$

This gives both reverse entropy claims. It also follows directly that the Hellinger affinity $E_P\sqrt{M_N}$ is at most $\sqrt{Q(E)}+N^{-d/2}$ by splitting the expectation at this same event and applying Cauchy–Schwarz.

## Uniform contraction of short source words under a fair directive

There is an opposite simultaneous conclusion on the same sequence of $N$ satisfying (2). Let $w$ range over factors of all right-infinite smooth rows with an infinite run hierarchy, including the classical row. Let $L_t(w,v)$ denote the length obtained by expanding $w$ with **one common** fair infinite color list $v$, taken independently of any source row. There are constants $a,b,c>0$ such that, with fair probability at least $1-e^{-c\sqrt{\log N}}$,

$$
 \sup_{1\le |w|\le e^{a\sqrt{\log N}}}\ 
 \sup_{t\ge N} \frac{L_t(w,v)}{q^t |w|}\le e^{-b\sqrt{\log N}}. \tag{11}
$$

In the additional polynomial-in-log entropy case all three occurrences of $\sqrt{\log N}$ in (11) and its probability bound can again be replaced by $(\log N)/\log\log N$. Along a common sufficiently sparse deterministic subsequence (11) holds eventually for almost every fair directive.

Indeed, let $r=\sqrt{\log N}$ and $E=\{M_N<N^d\}$ as in (8). For any $0<b<c_0$, where $Q(E)\le e^{-c_0r}$, the fair martingale maximal inequality gives
$$
 P\{\sup_{t\ge N} M_t>e^{-br}\}
 \le N^{-d}+e^{br}E_P[1_E M_N]
 \le N^{-d}+e^{-(c_0-b)r}.
$$
Conditioning the seed on either of its two possible values costs at most a factor two. Advancing the list past any fixed preceding word preserves the fair law of colors by the carry permutation at every depth. Thus the same estimate with this factor two holds for the contribution from any specified site of any fixed source word.

The family of words under consideration has polynomial factor complexity with an elementary uniform bound. If $p(l)$ counts all their length-$l$ factors, then
$$
 p(l)\le 4p(\lceil 3l/4\rceil+3).
$$
In fact any length-$l$ factor meets at most $3l/4+3$ runs by grouping complete runs in triples, each of total length at least four. Read a parent factor of the stated fixed length starting with the run containing the first site, extending to the right if necessary. Its initial color and offset have at most four choices together, and its expansion determines the required factor. Iteration yields $p(l)\le C l^D$ for some absolute $C,D$. Hence a union bound over all words through length $e^{ar}$ and all their positions costs at most $C'e^{(D+2)ar}$. Choose $a$ sufficiently small and sum the individual contributions within each word. This proves (11).

In particular, if for the same types of finite words the probability of a violation of (11) has positive lower limit for every $a,b>0$, the linear credit hypothesis suffices for half-density. The deterministic directive of the original word is a single list. No conclusion about that directive follows directly from a fair-probability estimate.

## Concentration at many successive source levels inside the same actual tile

Here is a strengthening of the [linear-cap obstruction](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3) on the actual word. It uses no entropy upper bound.

Use the same hypothesis and failure of half-density as in the theorem. For arbitrarily large $N$, at least $c\log N$ distinct indices $j$ have the following property for a fraction at least $c$ of the integer heights $H\in[h_j/16,h_j/8)$. At least fraction $c$ of the physical prefix of $2\cdot3^N$ sites is covered by complete, biased $H$-tiles with all the properties below. The constants $c,\epsilon,d,\alpha,\tau>0$ and $K<\infty$ are fixed, with $c$ allowed to decrease in the proof.

Write $w_u$ for the intermediate word after $u$ expansions of the tile's seed, $0\le u\le H$. There is an index $t_0$ with $H-t_0\ge cH$ such that

$$
 |B_H|\ge\epsilon,\quad M_H\ge N^d,\qquad
 \sum_{u=t_0}^{H-1} B_u^2\le K,\qquad
 K^{-1}\le M_v/M_u\le K\quad(t_0\le u\le v\le H).
 \tag{12}
$$

Put $r=\sqrt{\log N}$, $\zeta=e^{-\alpha r}$. There is a spacing $U\le H N^{-\tau}$ and a consecutive interval $J\subset[t_0,H-U]$ of at least $cH$ source levels such that the following holds at **all but fraction $\zeta$ of the levels** $u\in J$.

There is a set $D_u$ of letters of $w_u$ whose neighborhood of radius $\lfloor e^{\alpha r}\rfloor$ occupies at most fraction $\zeta$ of $w_u$. For every $v$ from $u+U$ through $H$, at least fraction $1-\zeta$ of $w_v$ descends from $D_u$. In particular the same tiny subset suffices for **all** those future words, while their total lengths relative to the source stay within the constant factors in (12).

For each time $v$ define the probability $\nu_v$ on final sites by taking a uniform letter of $w_v$, then choosing a uniform final descendant of that letter. Among the levels in (12), including the final level, at least $N^{\tau/2}$ can be taken with pairwise total variation distance between the $\nu_v$ at least $1-2\zeta$. Among these one can choose at least $\lfloor e^{\alpha r/2}\rfloor$ levels, including the final level, with **disjoint sets** on which their respective probabilities are at least $1-2e^{-\alpha r/2}$.

### Choosing earlier and later ranges

We use the finite extraction from the [linear-cap obstruction](https://chatgpt.com/space/page_2839ebd946f88191ad612034918fecd3), including its final section on partial sums. At each of at least $c_0\log N$ distinct indices $j$ there is a predecessor $i$ with $10\le j-i\le D$ for a fixed $D$. For a uniform $H$ in the $j$th band, independent of a physical site, there is probability at least $c_1$ of selection at height $h_j$ and the following tests on its $H$-tile. Set $l=h_i/128$. Split the band into whole chunks $[L-l,L)$, integer endpoints, and put $t_0=L-2l$ in each chunk. Then

$$
 |B_H|\ge\epsilon,\qquad
 \sum_{t=t_0}^{H-1}B_t^2\le K_0,\qquad
 K_0^{-1}\le M_H/M_t\le K_0\quad(t_0\le t\le H).
 \tag{13}
$$

The formula $H-t_0=l+(H\bmod l)$ is exactly the range used in that proof. The earlier indices supply (2) with fixed parameters, since every fixed chunk has only boundedly many successful endpoints on a single list. Indeed, in (13) the largest successful endpoint has to pay at least $\epsilon^2$ for each earlier one in that chunk. Thus there are at most $C_* = 1+K_0/\epsilon^2$ successes.

Let $j_0$ be the index one quarter of the way down the sorted list of successful indices, starting from the smallest, and put $U=2^{j_0+1}$. The earlier quarter gives (2) at size $U$ after changing $\delta$ by a fixed factor. In the later half of the indices we have $U\ge N^{c_2}$ and $l\ge U N^{c_2}$ for some $c_2>0$ and all sufficiently large $N$, by the separation of the ranks. Also $l\ge c_3H$ with a constant depending only on $D$. Thus (8) and (11) are available at size $U$ with $\sqrt{\log U}$ comparable to $r$.

At a fixed $H$, selection at height $h_j$ dominates the selected address subprobability by $C h_j$ times the uniform address law. Its projection to the first $H$ top bits is therefore dominated by $C h_j Q$. Averaging over $H$ and using the bound $C_*$ in each chunk shows that the selected probability of (13) and $M_H<U^{d_0}$ is at most

$$
 C(h_j/l)C_* Q\{\inf_{t\ge U} M_t<U^{d_0}\}=O(e^{-c_4 r})
$$

for a suitable $d_0>0$, by (8). Here $h_j/l$ is bounded in terms of $D$. This proves the growth part of (12), with $d=c_2 d_0$, up to a vanishing loss. The remaining bounds of (12) follow from (13) with $K=K_0^2$.

### Changing to fair future colors in a chunk

In a fixed chunk let $J$ consist of the integers from $t_0$ to $t_0+\lfloor l/2\rfloor$. For $u\in J$ let $p_{u,H}$ be the fraction of letters of $w_u$ that have more than

$$
 e^{-b r}q^{v-u}
$$

descendants at **some** $v\in[u+U,H]$. The positive constant $b$ is sufficiently small. These fractions use only the first $H$ bits. Indeed lengths at time $H$ ignore its last color. Write $p_H$ for their average over $u\in J$.

Condition on the first $t_0$ top bits under $Q$ and for the moment make all future bits fair. Denote this combined law by $Q^*$. The derivative of $Q$ against $Q^*$ on the first $H$ bits is $M_H/M_{t_0}$, at most $K_0$ on (13). Under $Q^*$, for each $u\in J$ reveal through the color producing $w_u$. The remaining colors are fair. At any one specified position, advancing the colors past its preceding letters preserves this fair law. The single-letter maximal bound in the proof of (11) at depth $U$ therefore shows that the expected fraction of letters violating the displayed bound at any $v\ge u+U$ is at most $C e^{-c_5r}$. This is uniform in the revealed word and its length. Let $p_\infty$ average these infinite-horizon fractions over $J$. Thus $p_H\le p_\infty$ and $E_{Q^*}p_\infty\le C e^{-c_5r}$.

For the event $A_H$ in (13) this gives

$$
 \sum_{H=L-l}^{L-1} E_Q[1_{A_H}p_H]
 \le K_0 E_{Q^*}\left[p_\infty\sum_{H=L-l}^{L-1}1_{A_H}\right]
 \le C K_0 C_* e^{-c_5r}.
$$

It matters that $Q^*$ is the same throughout this chunk. Return to selected actual sites using the factor $C h_j$ and average over the heights. The loss is at most $C'(h_j/l)e^{-c_5r}$. Hence, by Markov, $p_H\le e^{-c_5r/2}$ except for vanishing joint selected probability on (13). At least fraction $1-e^{-c_5r/4}$ of $u\in J$ then have $p_{u,H}\le e^{-c_5r/4}$.

Take the offending positions defining $p_{u,H}$ as $D_u$. Their neighborhoods cost at most $(2\lfloor e^{\alpha r}\rfloor+1)e^{-c_5r/4}$ in relative size. The remaining positions contribute at most fraction $K e^{-br}$ of any $w_v$ with $v\ge u+U$, using the lower length bound of (12). Choosing $\alpha>0$ sufficiently small proves the stated concentration. The total loss from clipped $H$-tiles is at most $2^{H+1}/(2\cdot3^N)$, uniformly negligible. All joint losses leave a fixed positive probability at each of the later indices. Averaging over $H$ gives the claimed positive fraction of heights and then the positive physical mass of the indicated complete tiles.

### Different source laws on a common final word

Choose good levels of $J$ greedily in increasing order at spacing at least $U$, and include $H$. Since $|J|\ge cH$ and $U\le H N^{-\tau}$ for sufficiently small $\tau>0$, there are at least $N^{\tau/2}$ levels for large $N$. For each chosen $u<H$ take $E_u$ to be the set of final sites descending from $D_u$. We have $\nu_u(E_u)\le\zeta$ and $\nu_v(E_u)\ge1-\zeta$ whenever the chosen $v$ is later, because every letter of $w_v$ has just one ancestor at level $u$. This gives the pairwise total variation bound.

Select $\lfloor e^{\alpha r/2}\rfloor$ of these levels including $H$. Assign to each level the intersection of all the earlier selected $E_u$, minus its own $E_u$ when the level is not final. These sets are disjoint. The union bound under the probability for each level gives the claimed simultaneous estimate.

All these conclusions are necessary consequences under the credit hypothesis and failure of half-density. The separation of the lifted uniform-site laws is compatible with bounded total length ratios in the argument. An independent exclusion of this concentration would suffice to close the linear case.
