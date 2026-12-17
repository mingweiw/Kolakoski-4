# Ancestry cancellation for deterministic machines with arbitrary state updates

This extends the [local unitary theorem](https://chatgpt.com/space/page_ebea05d923f0819187d914727e420990) to state transitions that can merge distinct states. The proof uses the geometric comparisons and numerical certificates of the [singleton proof](https://chatgpt.com/space/page_99ed032b08608191a7be5e8a9c13d5c0) and [joint proof](https://chatgpt.com/space/page_b9417c9e83dc8191946c74acfa9a3af0). The numerical inputs are inherited. The new steps are an entropy estimate conditioned on the outgoing state, an estimate for long paths with nearly certain choices, and recovery of an incoming state inside each matched tile.

## The estimate

There exist absolute $\epsilon,c,C>0$ with the following property. In an arbitrary height-$h$ expansion from seed 2, let $a_i$ be the digit and bottom $k$ trits at physical site $i$, with $k\le h/1000$. Use a deterministic machine with $M\le 1+\epsilon h$ states, arbitrary initial state and rules

$$
 s_{i+1}=f_{a_i}(s_i),\qquad
 D_0=I,\qquad D_{i+1}=D_i U(s_i,a_i).
$$

Here $f_a$ is **any** function on the state set. The $U(s,a)$ are unitary operators on a common complex Hilbert space, and the vectors $F(s,a)$ have norm at most one. With $N$ sites, $b_h(i)=z^{U_h(i)}w^{R_h(i)}$ for the counts of singleton and second-of-double steps and $|z|=|w|=1$, set $\Delta=\max(|1-z|,|1-w|)$. Then

$$
 \boxed{\left\|N^{-1}\sum_{i=0}^{N-1} b_h(i)D_iF(s_i,a_i)\right\|
              \le C\exp(-c h\Delta^2).} \tag{1}
$$

The corresponding assertion holds on every interval of $N$ sites in a smooth row with $h=\lfloor(\log_2 N)/2\rfloor$, $k\le h/2000$ and $M\le1+\epsilon h/2$, adjusting $C,c$. Thus a scalar predictor reading the raw digits with $o(\log N)$ states cannot guess singleton parity with any fixed positive advantage along unbounded intervals. The state updates, labels, unitaries and test may be chosen separately for each interval. The argument supplies no numerical lower bound on $\epsilon$ and gives no cancellation at the trivial character.

## Descent along the actual computation

If no such triple of constants works on tiles, use $\epsilon=c=1/\nu$, $C=e^\nu$ to obtain counterexamples with $h\to\infty$, $M/h\to0$, $\Delta>0$, and negative log of the left side of (1) equal to $o(h\Delta^2)$. All limits below concern this sequence. Natural logarithms are used.

Write $k_0=\max(k,360)$, $d=h-k_0$. Give each subtree $x$ of height at least $k_0$ its actual entry and exit states, its transition as a function on all $M$ states, its internal unitary product $D(x)$ evaluated from the actual entry, and its vector sum $S(x)$ starting the product at the node's own left endpoint and including only trit factors inside $x$. The whole lower label list is specified by the tile type. If $y_i$ are the children in physical order, then

$$
 S(x)=\sum_i \chi_i D(y_1)\cdots D(y_{i-1})S(y_i)
$$

with $\chi_i$ the corresponding trit multiplier. All these formulas use the fixed original direction of the input stream. The recursion is used only above stopping height $k_0$.

Descend by the law $P$ proportional among children to $\|S(y_i)\|$ and put $\rho(x)=\|S(x)\|/\sum_i\|S(y_i)\|$. The physical law $Q$ uses child length shares. The usual likelihood calculation, using $\|S\|$ at stopping height at most the tile length, gives

$$
 D(P\Vert Q)+E_P\sum_x-\log\rho(x)\le
 -\log\big(\|S(\mathrm{root})\|/N\big)=o(h\Delta^2).
$$

Only nonzero nodes are visited. For $\phi(x)=S(x)/\|S(x)\|$, the conditional mean squared error between the child direction transported by its scalar and unitary multiplier and the parent direction is $2(1-\rho(x))$. In all chain-rule estimates below condition on the **full descent history** to the current node. The tilted probabilities can depend on the incoming state.

Recall the length bounds $L_j\le C_1 b^j$ for either seed and $L_j\ge c_1\ell^j$ for seed 2, with $\ell=1.49992$, $b=1.50008$. The terminal $Q$ probabilities are length shares, so

$$
 H_P(\text{descent})\ge h\log\ell-k_0\log b-O(1)-o(h),\qquad
 \liminf H_P(\text{descent})/d\ge H_0=\log\ell-\log(b/\ell)/999.
$$

For the reference law $R_0$ of the singleton proof the transition lower bound $v(\mathrm{child})/(1.50008001\,v(\mathrm{parent}))$ telescopes, with $\log v$ bounded. Hence the upper limit of mean relative entropy per step to $R_0$ is at most $\log(1.50008001)-H_0<0.000107$. By the chain rule, averaged over starts of any fixed width $B$, the conditional block relative entropy to $R_0$ has upper limit at most $0.000107B$. For $Q$ it tends to zero. The conditional expected sum of direction losses $-\log\rho$ in that block is $o(\Delta^2)$ on average. No Markov property of the tilted law on bare types is used.

## Outgoing states cost only a telescoping term

Fix $n=10000$. At height $m$ on the path let $Z_m$ consist of the type $\tau_m$ and the actual state **after** that tile. Let $T_m$ be the next $n$ upward trits and $I_m$ the marked $m$-tile index in the window root at height $m+n$. From $Z_m,T_m$ one recovers $Z_{m+n},I_m$. The ordinary inverse color maps recover the root type and position. The marked tile's outgoing state is then advanced through the known suffix of the root. It follows that

$$
 H(T_m\mid Z_m)\ge H(Z_{m+n})-H(Z_m)+H(I_m\mid Z_{m+n}).
$$

The last term is at least the mean entropy of the next $n$ descents conditional on full history to the window root, since that history specifies $Z_{m+n}$. Average over $m$ with any fixed margins needed below. The first difference telescopes. Its loss in the numerator is at most $n((k_0+O(1))\log2+\log M)$, where the fixed constant may depend on the margins and $n$. Since $\log M=o(h)$, the lower limiting mean entropy **per trit** is at least

$$
 H_0-\log2/999=0.4047178\ldots>0.4046. \tag{2}
$$

The use of the outgoing state avoids paying $\log M$ separately in every window.

## Finding two pieces with sufficient length and unchanged rank

The rank of a physical word is the cardinality of the image of all states under its transition. Rank cannot increase when the word is enlarged at either end. Along any downward path the rank therefore increases at most $M-1$ times. For each fixed width $W$, the averaged $P$ probability of any such change in a window of width $W$ is at most $WM/d+o(1)=o(1)$. Conditional closeness to $Q$ shows that, outside a set of window roots of vanishing mean probability, **every** descendant having a fixed positive length share has the same rank as its window root. This follows because a single violating descendant of share at least $\xi$ gives conditional $Q$ probability at least $\xi$ of a rank change.

One further fact is needed. A tile with substantial share must supply two disjoint smaller tiles of substantial share, except on a small set of windows. The following finite argument controls that exceptional set. All shares in this paragraph are conditional $Q$ probabilities.

Let $p$ be a large auxiliary integer, fixed first as $h\to\infty$. Set

$$
 K=n+9,\quad \alpha=\eta=1/p,\quad \beta=\alpha\eta,\quad
 L=p,\quad B=p^5,\quad \delta=p^{-2},\quad W=K+B.
$$

Call a downward transition good if its $Q$ probability is at least $1-\delta$. For a window root, consider the following two bad events.

* **A.** The root has an all-good path of length $L$.
* **B.** Some descendant at depth at most $K$, of root share at least $\beta$, has a further depth-$B$ descendant of conditional share at least $1-\delta$ relative to itself.

For A, the entropy of the $Q$ distribution after $L$ steps is at most $\log 2+L\delta\log(C_1 b^L)$ since one atom has mass at least $(1-\delta)^L$. On the other roots the entropy is at most $\log(C_1 b^L)$ by the number of leaves. For fixed $L$ the conditional $P$ and $Q$ entropies differ in mean by $o(1)$ by total variation and continuity on a fixed finite simplex. The conditional $P$ entropy averaged over the roots has lower limit at least $LH_0$ by the chain rule. Thus the upper limiting probability of A, taking $h$ then $p$ to infinity, is at most

$$
 1-H_0/\log b=0.000263301\ldots <0.00027. \tag{3}
$$

For B outside A, the path to the specified descendant followed by its length-$B$ continuation has conditional $Q$ probability at least $\beta(1-\delta)$. Its last $B$ transitions are all good. Some transition before them must fail to be good, since $B\ge L$ and A fails. Its last failure before the good continuation occurs among the first $K$ steps. On any path of length $d$, at most $1+d/B$ positions can fail to be good and be immediately followed by $B$ good steps, by separation. Each such position is among the first $K$ steps at most $K$ times. Passing from $Q$ to $P$ on the fixed width $W$ by the averaged conditional variation estimate therefore bounds the limiting probability of B outside A by $K/(B\beta(1-\delta))$, which tends to zero with $p$.

On the remaining roots, each tile of share at least $\beta$ at depth at most $K$ has two different depth-$B$ subtiles each of **relative** share at least $\delta/2^B$. Indeed there are at most $2^B$ of them, and the mass outside a largest one exceeds $\delta$. Choose two such tiles by a fixed rule depending only on the given tile type, then put them in the original physical order. Both have root share at least $\xi=\beta\delta/2^B$. This selection works identically in any comparison of two copies, even when their root lengths differ.

## Retention with the additional depth

For fixed $p$ omit the last $W$ levels when choosing window starts, as needed to stay above the stopping height. Besides A and B discard roots violating the rank requirement through width $W$ at share $\xi$. Discard also roots on which conditional variation exceeds $\xi/2$ or the conditional expected sum of $-\log\rho$ is not $o(\xi\Delta^2/W)$, taking a threshold tending to zero slowly. These extra discards cost $o(1)$ for each fixed $p$. At every descendant of share at least $\xi$, conditional $P$ mass is at least $\xi/2$. Cauchy–Schwarz along the transported directions bounds the mean squared error at any one depth by $2W$ times the conditional expected sum of losses. Thus at **every** such descendant the transported direction is within $o(\Delta)$ of the window root direction. Finally omit paths whose marked $m$-tile has share below $\alpha$, at average cost at most $2^n\alpha+o(1)$.

Take a diagonal subsequence sending $p$ to infinity sufficiently slowly. All assertions for fixed $p$ hold with errors tending to zero, the margins are $o(h)$, $\eta\to0$, and the rejection probability has upper limit at most $0.00027$. In particular the exponentially small $\xi$ is used as a fixed threshold before taking the limit in $p$. The additional levels do not appear in the 116-step estimate below.

## Recovering the state inside matching tiles

Record the last three positions of each of L and R in the $n$ upward trits, padding by zeros. Compare two retained paths with the same $Z_m$, records and a common upward prefix, competing at the next trit. Let $x$ be their common current tile, $a$ the common marked $m$-tile inside it, and $y$ a binary witness from either cited comparison, of length at least $\eta$ times that of $x$. The usual geometry gives the entire common segment from $x$ through $y$ in the two contexts. Briefly, three further direct steps on the relevant side are ensured by the records. At the cut of $x$ the outward colors coincide. The first differing neighbors have digits 1 and 2, so one more descent expands the existing common segment and appends a common first outward child. Repetition and then the identical unary chain to the binary witness give the common oriented tiles and all their lower labels.

Both $a$ and $y$ have root share at least $\beta$ in each realization. Their depths are at most $K$. In $a$ choose the ordered pair $u_a,z_a$ supplied above. In $y$ similarly choose $u_y,z_y$. The two auxiliary tiles in each pair have the same rank as their realization's window root. All four have transported directions controlled by retention.

Here is the needed state identity. For the anchor $z_a$, compare the state at its left endpoint with the known state at the right endpoint of $a$. The word from the beginning of $u_a$ to the beginning of $z_a$ has rank equal to the root rank, since it contains $u_a$ and lies in the root. Extending that word through the end of $a$ preserves the rank for the same reason. The intervening transition from the beginning of $z_a$ through the end of $a$ is therefore injective on the image of the first word. The first word is identical in both realizations, as is the extension and its output state. The actual input state at $z_a$ must agree.

If $y$ is to the left of $a$, apply exactly this argument starting at $u_y$, using $z_y$ and extending to the end of $a$. The whole segment is common. If $y$ is to the right, advance directly from the known output of $a$ to the beginning of $z_y$. In both cases the actual input at $z_y$ agrees. The actual ordered unitary product between the beginnings of $z_a$ and $z_y$ is identical because all labels and the state at the earlier beginning agree. This only uses ordinary forward computation.

Write $V_t$ for the product from the window start to the beginning of $t$ and $\chi_t$ for the scalar descent multiplier to $t$. In each realization retention implies

$$
 \left\|\phi(z_a)-
 (\chi_{z_y}/\chi_{z_a})V_{z_a}^{-1}V_{z_y}\phi(z_y)\right\|=o(\Delta).
$$

For the left witness the operator in this expression is the inverse of the forward product on the common segment. For the right witness it is the forward product itself. Both endpoint directions agree across the two realizations since the tile types and input states agree. Subtraction forces the two scalar ratios to agree up to $o(\Delta)$. The extra trit factors from $x$ to $z_a$ and from $y$ to $z_y$ coincide respectively, so the original ratios $\chi_y/\chi_x$ agree to the same accuracy. This recovers each individual witness and each pair comparison needed in the two scalar arguments.

## Applying the geometric certificates

Use the original orientation for the singleton test and for the near-$z=1$ joint test. For $|1-z/w|\le10^{-8}|1-w|$ reverse the **geometric** descriptions of tiles and trits and use the joint test with parameters $z/w,1/w$. The removed common factor per level cancels between realizations of every fixed-depth comparison. Physical computation, rank, output states and the preceding injectivity argument remain in their original direction. A reversed type determines the original type bijectively since one reverses every finite level and reads its first color. In particular a reversed marked tile and its upward trits recover the original marked position and suffix needed for the output entropy inequality.

Reversing the hierarchy preserves the seed, every partial expansion length $L_j$, the number of initial unary steps and the corresponding lengths after that delay. Thus the reference weight $v$ built from $L_{180}/b^{180}$ at binary nodes and the delay formula at unary nodes is unchanged at the heights used. So are the physical probabilities and $R_0$ after permuting the children. The truncated entering colors, right jump labels, direct steps and prices are **recomputed in the chosen orientation**. Their transition rules and pressure bounds apply there. No inverse state update is assumed.

Away from the two near-resonant regions the singleton separation $\min(|1-z|,|1-z/w|)$ is bounded below by a positive constant times $\Delta$ by the triangle inequality. In each near-resonant region the joint separation $|1-w|$ is comparable to $\Delta$. The effective integer tests use only the original $n+9$ levels, as the added trit factors have already canceled. Hence on retained paths the same short or missing witnesses are forced at every required comparison.

For precision, the scalar upper entropy estimates now apply with one additional term. The rejection bit and records cost at most $(\log2+6\log(n+1))/n<0.0056$. Rejected windows use the full word bound of $\log3$ per trit, contributing at most $0.00027\log3$ in the limit. The retained conditional trit prices are the original nonnegative prices and the charges on rejected paths are zero. The same sliding 116-step test dominates every charged position pointwise. Its hole term still uses the **unconditional** path law. The mean $P$ mass of its holes tends to zero by $2^{116}\eta$ and mean variation to $Q$. There is no conditioning cost for A or B in the comparison with $R_0$.

In detail, putting $C_*=83,94$ in the singleton and joint arguments respectively and $\gamma=\log(1+31/C_*)/31$, their overlap and boundary inequalities bound the charge contribution by

$$
 \frac{11}{88\gamma}\left(116\cdot0.000107+
             \frac{0.35}{C_*}\overline E\,m(u)\right)+o(1).
$$

Here $m(u)$ is the scalar boundary function of the truncated root. The certified pressure bounds on the price plus the indicated boundary contribution use the actual conditional descent probabilities, with entropy lower bound $H_0$ and a telescoping positive vector. They are $5(\log 1.572-H_0)<0.235$ and $5(\log 1.568-H_0)<0.222$ respectively, using coefficient $0.053$ or $0.051$ for the boundary function. The remaining charge constants are below $0.152$ or $0.169$. Thus the upper limit in (2) is at most

$$
 \max(0.235+0.152,\ 0.222+0.169)+0.0056+0.00027\log3
 <0.397.
$$

This contradicts (2) and proves the existence of the constants in (1).

For intervals, use the actual state on entry to each complete tile and factor off the entire ordered unitary prefix to that tile. Two clipped tiles cost $2^{h+1}/N$. There are $O(N\ell^{-h}+1)$ complete tiles since the driver has no triples. Those with initial unary delay at least $h/2$ cost $O((N\ell^{-h}+1)b^{h/2}/N)$. Both errors decay exponentially in $h$. Each remaining tile has a binary part of height at least $h/2$, and the removed top trits give just one scalar factor. Applying the tile estimate proves the stated result.
