# Any sublinear repetition cap in the Kolakoski prefix test

https://chatgpt.com/space/page_ca5c1cee3504819196a9f03d5aaa4f23

**A sufficient test for half-density with any repetition cap $R_h=o(h)$.** A positive average credited fraction at almost every site suffices for ordinary density. This removes the logarithmic loss in the near-linear case of the [two-selection argument](https://chatgpt.com/space/page_e129f53a19988191ad3dfb9a5bbd04d8). Two different preceding selections control the ends of the same sum. The asymptotic count hypothesis remains open.

# Statement

Let $W=221121\ldots$ be the two-start Kolakoski word. Read its run lengths to obtain the next row and repeat. Equivalently each letter of the next row produces that many copies of one color in the current row, with the colors alternating from run to run. The argument works in any such hierarchy on the digits 1 and 2. A height $r$ tile is the contiguous set of descendants of a single letter $r$ rows up. The $r$-address of a site records its digit and $r$ successive positions in ancestral runs, each a singleton, the first of a double, or the second of a double.

Let $D_h=2\cdot3^h$. Choose any interval $I$ of $D_N$ consecutive physical sites and divide it from the left into blocks $B$ of $D_h$ sites at each $h\le N$. Expectations $E$ use a uniform site $x$ in $I$. Write $n_z(B)$ for the number of sites with $h$-address $z$ in the block containing $x$, and use the normalization

```math
 b(w)=\frac{2w-3}{3},\qquad
 b_h(x)=\frac1{D_h}\sum_{y\in B}b(W_y),\qquad
 C_h(R,x)=\frac1{D_h}\sum_z\min\{n_z(B),R\}.
```

Use $h_i=2^i$ for $10\le i\le n$ where $2^n\le N/2<2^{n+1}$.

**Theorem.** Suppose the integer caps $R_h\ge1$ satisfy $R_h=o(h)$ on the sampled heights. If for some $\delta>0$ on $I=[0,D_N)$

```math
 \Pr\{\sum_{i=10}^n C_{h_i}(R_{h_i},x)\ge\delta n\}\longrightarrow1, \tag{1}
```

then the ordinary frequency of 2 in W is $1/2$. It also suffices that for every $\eta>0$ some $\delta>0$ give limiting lower probability at least $1-\eta$. The proof only needs $R_h\le h$ eventually and $n^{-1}\sum_{i=10}^n R_{h_i}/h_i\to0$.

# Uniform addresses and selected sites

For an integer cap choose a set $G_h$ by retaining up to $R_h$ sites per address in each block, taking exactly the credited number in each class. Under the uniform law $U_h$ on addresses the digit is fair and all trits are independent uniform. For every nonnegative function $F$ of an $h$-address and each $D_h$ block,

```math
 E[1_{G_h}F\mid B]\le R_h E_{U_h}F. \tag{2}
```

The proof is the count bound for each address separately. A function used in (2) may have parameters fixed within the block.

An oriented $h$-tile consists of a seed and the $h$ entering colors, one for each expansion. Its marked versions distinguish individual physical sites. The correspondence between marked tiles and addresses is bijective. The trits give the digits of all ancestors and the child indices. Starting at the seed and descending the marked path, the digit of the marked child and its parent’s offset determine the entering color. Conversely the expansion and the mark give the address. Thus each marked version has probability $1/D_h$ under $U_h$, and an unmarked tile has probability its length divided by $D_h$. Marginalizing to any shorter address gives its uniform law.

For a site and $r>j\ge0$, write $A_{r,j}$ for the mean of $b$ in the word obtained from its height $r$ ancestor by expanding down to row $j$, counting from the physical row $0$. This is a function of the digit $K_j$ at the marked site of row $j$ and trits $t_{j+1},\ldots,t_r$. Put $A_r=A_{r,0}$. Flipping $K_j$ at fixed later trits complements the entire final row $j$ of this word and negates $A_{r,j}$. In particular $A_{r,j}^2$ depends only on the indicated trits. For $j\ge1$, $K_j$ is 1 on a singleton and 2 otherwise, with probabilities $1/3,2/3$ under the reference law.

We use the abbreviation $C_h=C_h(R_h,x)$, and write $G_i^*=G_{h_i}$ for selection at index $i$. Fix $\epsilon>0$ and define

```math
 \mathcal E=\{x: |A_H(x)|\ge\epsilon\text{ for every integer }1\le H\le N/2\}.
```

We will prove under the cap assumptions alone

```math
 \frac1n E\left[1_{\mathcal E}\sum_{i=10}^n C_{h_i}\right]\longrightarrow0 . \tag{3}
```

This is the unconditional bound on sites whose enclosing tiles remain biased. Constants may depend on $\epsilon$.

# Auxiliary heights

Treat each index class modulo ten separately, so successive heights differ by a factor of at least 1024. Assign to each possible pair $i<j$ of the class an independent integer $H_i$ uniform in $[h_j/16,h_j/8)$, independently of the site. The notation $H_i$ refers to this pair when $j$ is the stated successor. Put

```math
 q_i=h_i/128,\qquad m_i=q_i+(H_i\bmod q_i),\qquad
 S_i=\sum_{t=1}^{m_i} A_{H_i,t}^2 .
```

On each chunk $H_i=L-r$ for $1\le r\le q_i$, $L$ a multiple of $q_i$, we have $m_i=2q_i-r$. The full range consists of whole chunks and $H_i\ge64h_i$.

Under $U_{h_j}$, averaging over this auxiliary choice, for $B\ge0$ we have

```math
 \Pr_{\rm ref}\{|A_{H_i}|\ge\epsilon,\ S_i\le B\}
 \le C_\epsilon(1+B)/h_i . \tag{4}
```

Indeed on one common uniform string of $L$ trits put $X_t=A_{L,t}^2$. Sum $X_r$ over those $r$ with $\sum_{t=r+1}^{2q_i} X_t\le B$. The sum is at most $1+B$ by considering the least eligible index. Divide by $q_i\epsilon^2$ and take expectation. Here shifting the trit suffix by $r$ realizes the same squares, since the digit at that level does not affect the square. Signed variables at strictly positive levels also shift with the corresponding trits.

# Five successive selections

Take indices $a<b<p<i<j$ in one class with these adjacent pairs defining the auxiliary heights. We first bound events on any such tuple before imposing consecutiveness. For $1\le t\le m_i$ set

```math
 v_t=A_{H_i,t},\qquad u_t=A_{H_p,t},\qquad
 Y_t=u_t/K_t,\qquad Z=\sum_{t=1}^{m_i}v_tY_t .
```

Here $H_p\ge h_i/16>m_i$. The vector $v$ is constant in any $D_{h_i}$-block inside one $H_i$-tile. The vector $Y$ is readable from the $h_i$-address.

For $T,B\ge1$ consider the event

```math
 G_i^*,\quad G_j^*,\quad T\le S_i<2T,\quad S_p,S_a\le B,\quad
 |A_{H_i}|,|A_{H_a}|\ge\epsilon,
```

also requiring that the $D_{h_i}$-block lie inside one $H_i$-tile. We claim its probability, including the auxiliary choices, is at most

```math
 C_\epsilon e^{-cT}\left(\frac{R_{h_j}}{h_i}+
 R_{h_i}(1+B)\left(\frac1{h_p}+\frac1{h_a}\right)\right). \tag{5}
```

## Upper address when the scalar product is small

First bound $Z<S_i/3$. Under the uniform law with top height $L$ and a marked subtile of height $D<L$, put $v'_t=A_{L,t}$, $u'_t=A_{D,t}$. For $1\le t<D$ the following are martingale differences in decreasing order of $t$, each for its own filtration,

```math
 v'_t-(v'_t)^2,\qquad v'_t-v'_tu'_t,\qquad
 (1/K_t-2/3)v'_tu'_t .
```

For the first reveal the seed and then successive colors down to row $t$. The two possible values of $v'_t$ are $\pm z$ with probabilities $(1\pm z)/2$. Indeed the next row length multiplies by $(3/2)(1+v'_t)$ and each further step averaged over complementary colors contributes the same factor $3/2$. Counting marked versions therefore gives these probabilities. For the second also reveal at row $D$ the position of the selected subtile. Only marks in its descendants now count. The possible pairs are $(z,z')$ and $(-z,-z')$ with probabilities $(1\pm z')/2$. For the third reveal the trits from above. The product is unchanged by flipping $K_t$ given the later trits, and $E(1/K_t)=2/3$.

Each difference has conditional range length at most $2|v'_t|$ with $(v'_t)^2$ predictable. By conditional Hoeffding the exponential of $\theta$ times the partial sum minus $\theta^2/2$ times the partial sum of $(v'_t)^2$ is a nonnegative supermartingale. Start at $t=2q_i$ and run down. The maximal inequality at $\theta=\pm1/100$ gives a random variable $W_*$ with $\Pr(W_*>z)\le6e^{-cz}$ such that each of the three partial sums, in absolute value, at every ending index is at most

```math
 \tfrac1{100}\sum(v'_t)^2+W_* .
```

One can take the maximum positive excess over the six signed sequences.

On one chunk $H_i=L-r$, group choices of $H_p$ by $D=H_p+r$. There are at most twice as many possible $D$ as original choices of $H_p$, and $2q_i<D<L$. At fixed $D$ both top heights are now fixed in a common shifted realization. The sum $S_i$ becomes $\sum_{t=r+1}^{2q_i}(v'_t)^2$ and $Z$ uses the corresponding range of $v'_tu'_t/K_t$. Subtract the first two partial sums and use the third. If $Z<S_i/3$ and $S_i\ge T$ then $W_*\ge c' S_i$ for an absolute $c'>0$. For fixed trits and $D$ the sum of $X_r=(v'_r)^2$ over eligible $r$ is at most

```math
 (1+W_*/c')\,1_{\{W_*\ge c'T\}},
```

by considering the least eligible index as in (4). The expectation is $O(e^{-c''T})$. Divide by $q_i\epsilon^2$ and average over $D$, incurring at most a factor two. This bounds the reference probability including $|A_{H_i}|\ge\epsilon$. Use selection $G_j^*$ and (2) to obtain the first term of (5). The common shift only evaluates reference probabilities after taking out the cap.

## Lower address when the scalar product is large

Work separately in each $D_{h_i}$-block and fix $H_i$ for which the block is inside an $H_i$-tile. The vector $v$ is now deterministic and independent of $H_p,H_a$. Assume $T\le\sum v_t^2<2T$. On $Z\ge S_i/3$, either the part through $d=h_p/256$ or the part after $d$ is at least $T/6$. In both cases use the uniform $h_i$-address law before multiplying the result by $R_{h_i}$ according to (2).

For the later part the exponential martingale estimate for the centered variables $v_tY_t$ gives probability at most $e^{-cT}$, uniformly over fixed $H_p$. Indeed $u_t$ flips sign with $K_t$ given later trits, so division by $K_t$ gives conditional mean zero. This score uses only trits numbered above $d$. The event $|A_{H_a}|\ge\epsilon$, $S_a\le B$ uses only trits through $H_a\le h_b/8<d$, and has probability at most $C_\epsilon(1+B)/h_a$ averaged over $H_a$ by (4). Thus their product is a valid bound.

For the first part, with $1\le t\le d$, use the predictable indicator

```math
 I_t=1_{\{\sum_{s=t}^{2d}u_s^2\le B\}} .
```

It is known before trit $t$ is revealed, since each square ignores the digit at its own level. The condition $S_p\le B$ implies all these indicators equal one as $2d\le m_p$. Under $U_{h_i}$ the sum $M$ of $v_tY_t I_t$ is a martingale sum in decreasing order of $t$. It agrees with the early part of the score on the event being bounded.

We need an exponential estimate retaining the small factor due to $I_t$. Write $\phi(z)=e^z-1-z$. For a fixed small $\lambda>0$ and a single step, with $M_-$ and $M_+$ the sums just before and after it, the inequality $e^z\le1+z+Cz^2$ on bounded arguments and conditional centering give

```math
 E\phi(\lambda M_+)\le E\phi(\lambda M_-)
    + C\lambda^2 v_t^2 E[e^{\lambda M_-}u_t^2 I_t].
```

Use $e^z\le 2\phi(z)+C$ and $u_t^2 I_t\le1$. Iterating the resulting inequality from zero yields

```math
 E\phi(\lambda M)\le C\lambda^2 e^{C\lambda^2T}
        \sum_{t=1}^d v_t^2 E[u_t^2 I_t] . \tag{6}
```

Since $\phi$ is increasing on the positive half-line, division by $\phi(\lambda T/6)$ costs at most $C_\lambda e^{-\lambda T/6}$ for $T\ge1$.

For fixed $t$ the mean of $E[u_t^2 I_t]$ over the choices of $H_p$ is at most $C(1+B)/d$. To verify this, shift trits to a common upper endpoint as $H_p$ ranges over its consecutive values. Then $u_t^2$ scans consecutive entries of one list of squares, and $I_t$ requires at least the next $d$ entries together with the current one to have sum at most $B$. Greedily take the first eligible entry and the next $d$ entries and restart just beyond them. These disjoint stretches cover all eligible entries. Each costs at most $B$, and the scan length is at least $d$. Averaging proves the estimate. The extra range from $d$ to $2d$ in the indicator is essential to this argument.

Choose $\lambda$ small so that $C\lambda^2<\lambda/12$. Substituting into (6), summing $v_t^2\le 2T$ in total and absorbing $T$ into the exponential, bounds the first-part probability by $C e^{-cT}(1+B)/h_p$. This proves (5).

# Summing along a chain of selections

Use only indices with $64h_i\le N/2$, losing at most a bounded number. Omit the fixed initial range where $R_{h_i}>h_i$ if necessary. Call a $D_{h_i}$-block eligible when it lies inside one $64h_i$-tile and on it $|A_H|\ge\epsilon$ for every $64h_i\le H\le N/2$. These are block conditions, since all those larger tiles are constant on the block in the sense of membership.

Blocks crossing a $64h_i$-tile boundary cost in total at most

```math
 O(D_{h_i}/D_N+D_{h_i}(3/4)^{64h_i})
```

as a fraction of sites at this index. Indeed $r$ consecutive drivers expand after $s$ steps to length at least $2+(4/3)^s(r-2)$, by the absence of three equal successive digits. This bounds the number of cuts by $O(1+D_N(3/4)^{64h_i})$. The displayed fractions sum to a constant over all indices. A site of $\mathcal E$ away from these exceptional blocks belongs to an eligible block. Thus to prove (3) it suffices to bound the expected number of indices where the site is selected in an eligible block. This follows because on each eligible block the selected proportion is precisely $C_{h_i}$.

In one residue class let the chain at a site consist of these selected eligible indices in increasing order. It is chosen without using any auxiliary heights. Use the preassigned independent heights for its adjacent pairs. At each member with a successor the sum $S_i$ is now defined. On five consecutive members $a<b<p<i<j$, the high-bias and block conditions in (5) hold.

We record precisely how (5) controls the sums. For each fixed $i$ there is a nonnegative random variable $L_i$ with $E L_i\le C_\epsilon$ such that whenever the indicated five members occur,

```math
 S_i\le C_\epsilon\left(1+j-a+\log(1+S_p+S_a)\right)+L_i . \tag{7}
```

Indeed use (5) on each fixed tuple with dyadic $T$ and $B=2^r$, $r\ge0$, the least dyadic bound at least one on the two earlier sums. Since the caps are at most their heights, the right side of (5) is at most $C_\epsilon\exp(-cT+C(j-a+r))$. At fixed $i$ the number of tuples with span $s=j-a$ is at most $(s+1)^4$. Sum over $s,r$ and dyadic $T$ exceeding a sufficiently large multiple of $1+s+r$ plus $z$. This costs $C_\epsilon e^{-c'z}$. Taking the positive excess in (7), increasing the constants to account for rounding, gives the claimed bound.

Sum (7) along the chain except for the first three and last positions. Each gap is used at most four times, so the spans sum to at most $4n$. Each preceding sum occurs in the logarithms at most twice. The first three may be huge, but their logarithms are bounded by $C n$ since $S_i\le h_i$. For the others use $\log(1+s)\le \alpha s+C_\alpha$ with sufficiently small $\alpha>0$ and absorb those terms into the left side. Taking expectations yields

```math
 E\sum_{\text{chain except first three and last}} S_i \le C_\epsilon n . \tag{8}
```

Fix a gap limit $D\ge10$ and an energy threshold $K\ge1$. The number of members with next gap greater than $D$ is at most $n/D$. By (8) the expected number with $S_i>K$ apart from the endpoints is at most $C_\epsilon n/K$. The remaining members of the chain have successors $j$ with $1\le j-i\le D$. For any potential pair, selection at $j$, (2), and (4) give the bound

```math
 C_\epsilon(1+K) R_{h_j}/h_i
 \le C_\epsilon(1+K)2^D R_{h_j}/h_j
```

on its probability with $S_i\le K$ and $|A_{H_i}|\ge\epsilon$. Sum over all such pairs. For fixed $D,K$ this is $o(n)$ by the assumed cap condition. Divide by $n$, then let $D,K$ increase without bound. Summing over the ten classes proves (3).

# Passing to prefixes

Under (1) or its weaker version, (3) implies $\Pr(\mathcal E)\to0$. For each $\epsilon>0$ choose maximal tiles among the heights $1,\ldots,\lfloor N/2\rfloor$ whose absolute mean is below $\epsilon$. These tiles are disjoint by nesting. Inside the prefix $I$ they cover every site outside $\mathcal E$. For any prefix length between $D_N/3$ and $D_N$, at most one of the chosen tiles is clipped by its right endpoint, at cost at most $2^{N/2}$ sites. The uncovered sites cost $o(D_N)$ uniformly and the complete tiles have total normalized charge at most $\epsilon D_N$ in absolute value. Sending $\epsilon$ to zero proves half-density under the stated count condition.

The gap is now a count on the original word. For example, one may take $R_h=\lceil h/\log\log(h+10)\rceil$ and ask for positive average credit in the sense of (1). This choice illustrates the theorem and has not been verified at unbounded depths.
