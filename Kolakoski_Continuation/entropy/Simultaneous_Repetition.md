# A biased site would need exponential repetition at every intermediate height

**14 December 2026.** This consequence of [the two-entropy proof](Two_Entropies.md) allows each site to choose its own useful scale. Under a condition on full-prefix counts, failure of ordinary half-density would require heavy repetition, rapid expansion and a large family of different precursor profiles on the **same sites**. The count hypotheses are open.

## A test using just two kinds of counts

Use $W=221121\ldots$, $D_k=2\cdot3^k$ and a uniform site $x$ in the prefix $I_N=[0,D_N)$. The address $z_k(x)$ comprises the site's digit and the first $k$ upward run positions. For any interval $J\subset I_N$ containing $x$, set
$$
 d_k(J,x)=\frac{D_k}{|J|}\#\{y\in J:z_k(y)=z_k(x)\}.
$$
For $|J|=D_k$ this is ordinary multiplicity. Put $h=\lfloor N/9\rfloor$ and $\Lambda_N(x)=d_N(I_N,x)$. Choose any integers $k_0=k_0(N)\to\infty$ with $k_0\le2h$.

**Theorem.** The following two conditions together suffice for ordinary half-density.

1. The global multiplicities are tight in physical probability,
$$
 \lim_{M\to\infty}\limsup_{N\to\infty}\Pr_x(\Lambda_N>M)=0.
$$
A uniform bound on $E_x\Lambda_N$ would suffice for this part.

2. On most sites some intermediate height has subexponential local repetition, in the precise sense
$$
 \boxed{\displaystyle
 \min_{\substack{k_0\le k\le2h\\ x\in J\subset I_N,\ |J|\le D_{2h}}}
          \frac{\log^+d_k(J,x)}{k}\longrightarrow0
              \quad\text{in probability}.} \tag{1}
$$
Here $\log^+ u=\max(0,\log u)$. It suffices to use just the aligned $D_k$-block containing $x$ at each $k$. The height can vary freely from site to site.

An alternative to the two conditions is $E\log\Lambda_N=o(\log N)$ together with the following local test. For some fixed $0<\alpha,\eta<1$, with probability tending to one some $h^\alpha\le k\le2h$ and interval as above have $d_k(J,x)\le\exp(k^{1-\eta})$.

The tests remain valid with any $h=h(N)\to\infty$ satisfying $9h\le N$, using $o(\log h)$ in the alternative. The global count can also be replaced by the smallest $d_r(I_N,x)$ over $9h\le r\le N$, with the same interval $I_N$ at every depth.

## A simultaneous obstruction

Let $H$ be uniform from $8h$ to $9h-1$, independent of $x$. Let $A_H$ be the mean of $(2W-3)/3$ in the full $H$-tile containing $x$. For each $k$ in the tested range put $m_k=\lfloor k/2\rfloor$. Write $v_j$ for the mean of $(2W-3)/3$ in the row-$j$ precursor of this $H$-tile and $S_k=\sum_{j=1}^{m_k} v_j^2$.

Suppose the global tightness condition holds but ordinary half-density fails. Then there are fixed $b,p,\delta>0$ and an unbounded subsequence of $N$ for which a fraction at least $p$ of pairs $(x,H)$ satisfy $|A_H|\ge b$ and, **simultaneously for every** $k_0\le k\le2h$,
$$
 \begin{aligned}
 S_k&>\delta k,\\
 \frac{\text{physical tile length}}
 {(3/2)^{m_k}\ \text{row-}m_k\text{ precursor length}}&\ge e^{\delta k/8},\\
 d_k(J,x)&>e^{\delta k/16}
        \quad\text{for every allowed }J\text{ at }x .
 \end{aligned} \tag{2}
$$
The lower starting height $k_0$ can even be a sufficiently large constant in this obstruction.

In addition, for each $H,k$ prescribe any family of at most $\exp(\delta k/10)$ vectors in $\mathbb R^{m_k}$. The families may use the entire actual prefix. The pairs can be required to have $\|(v_j)_{j\le m_k}-u\|_2>\sqrt{\delta k}/10$ for every template $u$ in the appropriate family at every tested $k$. The probability bound is uniform for any one choice of the families.

Since the local count requirement depends on $x$ alone, a positive fraction of physical sites must then have all the indicated repetitions. That contradicts (1).

## The only vertical counting argument needed

Suppose ordinary half-density fails. On a subsequence, some prefix of length in $[D_N/3,D_N]$ has absolute mean of $(2W-3)/3$ bounded away from zero. Replacing the letters by full $H$-tile means costs $O(2^{9h}/D_N)$, uniformly in $H$. Thus $E_{x,H}|A_H|$ stays positive. There are fixed $b,p_0>0$ for which the probability of $|A_H|\ge b$ is at least $p_0$ there.

Use uniform $N$-addresses, denoted $U_N$, with the same independent $H$. For arbitrary positive thresholds $T_k$,
$$
 \boxed{\displaystyle
 E_{H,U_N}\!\left[A_H^2 1_{\{\exists k:S_k\le T_k\}}\right]
 \le2\sup_k\frac{1+T_k}{1+m_k}.} \tag{3}
$$
In particular a choice of the shorter height after observing the site has no factor counting the available heights.

To prove (3) take a single uniform string of $9h$ trits and write $X_s=A_{9h,s}^2$ for $1\le s\le2h$, where $A_{r,j}$ is the mean on the row-$j$ precursor of the containing $r$-tile. The squares ignore the digit at their own row by complementarity. For $s=9h-H$, the joint law of $X_s,X_{s+1},\ldots,X_{s+h}$ is therefore that of $A_H^2,v_1^2,\ldots,v_h^2$. This couples the sums for **all** $k$ at once.

Scan $s=1,\ldots,h$. At the first index for which some next $m_k$ terms have sum at most $T_k$, choose one such $k$, cover $[s,s+m_k]$ and resume after that interval. Every eligible index is covered. Each chosen interval has mass at most $1+T_k$, hence at most its length times the supremum in (3). The disjoint intervals lie in $[1,2h]$. Divide by $h$ and take expectations. This proves (3).

## Transferring the exceptional events

For any event of $H$ and the first $9h$ trits and digit, of reference probability $u$, its physical probability is at most
$$
 \Pr_x(\Lambda_N>M)+M u . \tag{4}
$$
This follows by restricting to sites of global multiplicity at most $M$. For the version using the minimum of the full-prefix relative frequencies, stop at the first qualifying address cylinder at any tested depth. Those cylinders are disjoint and on each the empirical mass is at most $M$ times the reference mass. This proves the same inequality.

Under tightness choose $M$ fixed and large to make the first term smaller than $p_0/4$ for all large sizes under consideration. Set $T_k=\delta k$. By (3) the reference probability of $|A_H|\ge b$ and at least one $S_k\le T_k$ is at most $4b^{-2}(\delta+1/k_0)$. Take $\delta$ sufficiently small and $k_0$ sufficiently large that $M$ times this cost is below $p_0/4$. We will apply (4) once to the union of all reference exceptions.

For the alternative test take $k_0=\lceil h^\alpha\rceil$, $T_k=k^{1-\eta/2}$. The preceding reference probability is $O_b(h^{-\alpha\eta/2})$. Any inverse power $u=O(h^{-a})$, $a>0$, transfers to $o(1)$ by (4) with $M=h^{a/2}$ and Markov on the positive log. Even for the minimum version the negative log part has expectation at most one, since a first crossing below $e^{-t}$ has physical mass at most $e^{-t}$. Thus the stated mean log hypothesis suffices.

## Growth in the last generations

The first exponential comparison in the two-entropy proof gives, with $Z_1=\sum_{j\le m_k}(v_j-v_j^2)$, reference probability at most $e^{-T_k/128}$ for $S_k>T_k$ and $Z_1<-S_k/8$. Use parameter $-1/8$ there. Outside this exception,
$$
 \sum_{j=1}^{m_k}\log(1+v_j)\ge
 \sum_j (v_j-3v_j^2/4)\ge S_k/8 .
$$
The elementary inequality follows from the logarithm series since $|v_j|\le1/3$. The left side is the logarithm of the length ratio in (2).

In what follows, all additional reference probabilities at each $k$ are bounded by $C e^{-c T_k}$ with positive absolute constants. Their sum over $k\ge k_0$ is arbitrarily small for sufficiently large $k_0$ in the tightness case with fixed $\delta$. In the alternative test this sum is smaller than any fixed inverse power of $h$. The same holds for additional physical exceptions bounded in this way.

## All local counts on the same sites

Put $u_j=A_{k,j}$, $Y_j=u_j/K_j$ for $j\le m_k$, where $K_j$ is the digit of the marked ancestor at row $j$. The first three exponential comparisons in the two-entropy proof require only $m_k<k<H$. The identity
$$
 S_k=Z_2-Z_1+\tfrac32(\langle v,Y\rangle-Z_3)
$$
and those comparisons show that except on reference probability at most $6e^{-T_k/2048}$, whenever $S_k>T_k$ we have
$$
 \langle v,Y\rangle\ge S_k/2 . \tag{5}
$$
Indeed each of the three absolute errors can be bounded by $S_k/32$ off that exception using parameters $\pm1/32$.

Now $v$ is fixed throughout one $H$-tile. At a uniform $k$-address and for any fixed vector of squared norm $S_k>T_k$, (5) costs at most $e^{-T_k/8}$ by the fourth exponential inequality with parameter $1/2$.

Use the following local bound on the actual intersection of the tile with $I_N$. If a site admits an interval inside that intersection with $d_k(J,x)\le R$, its selected $k$-address subprobability is bounded by $2R$ times uniform when sampling in the intersection. For each address separately, cover the qualifying sites by their witnessing intervals. A minimal subfamily covering the union overlaps at most twice, since at a common point the intervals extending farthest left and right already cover any third one. Their summed length is at most twice the intersection length. Counting the specified address on these intervals proves the bound.

Take $R=\exp(T_k/16)$. The physical probability of (5), $S_k>T_k$ and a qualifying interval within the tile is at most $2e^{-T_k/16}$. This remains summable over $k$ as stated above. In the alternative test $T_k/16>k^{1-\eta}$ for all sufficiently large tested $k$.

Any interval containing the site of length at most $D_{2h}$ lies inside its $H$-tile unless the site is within $D_{2h}$ of an endpoint. The number of tiles intersecting $I_N$ is at most $3+D_N(3/4)^H$ by absence of triples. The resulting physical cost is $O(D_{2h}[(3/4)^{8h}+1/D_N])=o(1)$ since $9(3/4)^8<1$. This proves the simultaneous count assertion for all intervals.

## Many distinct precursor profiles

For any nonzero template normalize it to a unit vector $w$. In the first revelation of entering colors, $v_j-v_j^2$ is conditionally centered with range at most $2/3$. Conditional Hoeffding gives
$$
 \Pr_{U_N}\left\{\sum_{j=1}^{m_k} w_j(v_j-v_j^2)\ge t\right\}
       \le e^{-9t^2/2}.
$$
If $\|v\|>\sqrt{T_k}$ and a template is within $\sqrt{T_k}/10$ of $v$, the normalized template has $\langle w,v\rangle\ge(9/11)\|v\|$. Also $(\sum_j v_j^4)^{1/2}\le\|v\|/3$. Thus the displayed sum exceeds $0.4\sqrt{T_k}$. A zero template cannot qualify. Taking at most $\exp(T_k/10)$ templates per $H,k$ leaves an exponentially small reference exception for each $k$, uniformly in $H$.

Average over $H$, sum over $k$ and transfer the reference exceptions together using (4). The remaining probability of biased pairs is at least $p_0/4$ for a sufficiently large starting height and sufficiently large prefix sizes on the subsequence. This proves (2), the template assertion and both density tests.

The count assumptions still require proof on the classical word. The result is about ordinary digit density. It does not establish the stronger conclusion of all canonical word frequencies.


## A joint quantitative version

Let $\tau_N\ge0$, $M_N\ge1$. Suppose with probability tending to one that $\Lambda_N\le M_N$ and the minimum in (1) is at most $\tau_N$. A sufficient condition is
$$
 M_N\left(\tau_N+\frac{\log k_0}{k_0}\right)\longrightarrow0 .
$$
Indeed set $a_N=\tau_N+\log(k_0)/k_0$ and $T_k=k\sqrt{a_N/M_N}$. The right side of (3) times $M_N$ tends to zero. Uniformly in the tested range, $\tau_N k=o(T_k)$ and $T_k/\log k\to\infty$, the latter since $k/\log k$ is increasing there and $a_N k_0/\log k_0\ge1$. Also $M_N\le k_0$ eventually. Therefore the additional exponential tails, even summed over all $k$ and multiplied by $M_N$, tend to zero. The proof above applies.
