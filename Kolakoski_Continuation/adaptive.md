# Adaptive repetition allowances and increasing chains of log lengths

**14 December 2026.** This strengthens the [finite length estimate](length_credit.md). Allowances can be chosen separately in each physical block after examining the entire prefix. The cost can be bounded by a longest increasing subsequence computed on a random expansion, averaged over both the expansion and the actual site. A simple corollary permits a superlinear repetition allowance all the way up to any prescribed subpolynomial normalized length threshold. The remaining lower bound on the credited fraction is open.

## Setup

Use the two-start word $W=221121\ldots$, $q=3/2$, $D_h=2\cdot3^h$ and a uniform site $x$ in $[0,D_N)$. Write $h_i=2^i$ and $n=\lfloor\log_2(N/2)\rfloor$. Let $B_i(x)$ be its aligned block of size $D_{h_i}$ and $b_i$ the block mean of $f=(2W-3)/3$.

Fix the auxiliary law of the [length estimate](length_credit.md). Under $P$ the successive bits are the seed followed by independent fair entering colors. At time $t$ the length $L_t$ after $t$ integrations, its ratio $M_t=L_t/q^t$, and the squared mean $a_t^2$ of $f$ on the expanded word are determined by the first $t$ bits. The next bit determines the sign of the mean $a_t$. The process $M_t$ is a fair martingale and gives the likelihood of $Q$ with respect to $P$ on the first $t$ bits. Denote a node of this binary tree by $\tau$, with $|\tau|=t$, and write $k(\tau)=\lfloor\log M_t(\tau)\rfloor$.

Use disjoint sets of integer times $J_i=[h_i/2,h_i)$ for $1\le i\le n$. One can equally take $[h_i/16,h_i/8)$ for $i\ge4$, or another fixed dyadic shift. At each block $B$ of size $D_{h_i}$ and time $t\in J_i$ specify any finite nonnegative weight $w_{B,t}(\tau)$ for each node at time $t$. These may be designed using any actual prefix data. Only the evaluation on the auxiliary tree is restricted to the specified node.

The digit and $h_i$ trits of an address $z$ give the containing $t$-tile for every such $t$. Let $\tau_t(z)$ be the seed and all entering colors of that tile except the terminal one. Define
$$
 R_B(z)=\sum_{t\in J_i} w_{B,t}(\tau_t(z)),\qquad
 C_i(x)=\frac1{D_{h_i}}\sum_z\min(n_z(B),R_B(z)),\qquad B=B_i(x).
$$
The top of the tile is reset for each $t$. Frequencies $n_z(B)$ are counts in that actual block.

For the cost calculation take an independent, single list $\omega$ under $Q$, keeping its top fixed. For a fixed $x$ abbreviate $w_t=w_{B_i(x),t}(\omega|_t)$ and $k_t=k(\omega|_t)$. Put
$$
 \mathcal A(x,\omega)=
 \max_{\substack{t_1<\cdots<t_d\\ k_{t_1}<\cdots<k_{t_d}}}
      \sum_{\ell=1}^d w_{t_\ell}
$$
using tested times and allowing the empty list.

**Theorem.** With absolute constants for either displayed choice of time bands,
$$
 \boxed{\quad \sum_{i=1}^n E_x[C_i b_i^2]\le
     K+K' E_{x,Q}\mathcal A(x,\omega).\quad} \tag{1}
$$
Thus $E_{x,Q}\mathcal A=o(n)$ together with a positive average credited fraction on most sites suffices for ordinary half-density. More precisely it suffices that for each $\eta>0$ some $\delta>0$ give limiting lower probability at least $1-\eta$ for $n^{-1}\sum_i C_i\ge\delta$. Both the weights and their evaluation horizon may vary with $N$.

## A moving length interval

At $u=M_t$, set
$$
 F_j(u)=\int_{2e^j/3}^{4e^{j+1}/3}\min(u,v)\frac{dv}{v}.
$$
This function is increasing in the integer $j$ by scaling $v$ inside the integral, and $0\le F_j(u)\le \log(2e)u$. On any node with $k_t=j$, the conditional drop under $P$ with this same $j$ is at least $3u a_t^2/8$. Indeed the pointwise drop of $\min(u,v)$ is $(u|a_t|-|v-u|)_+/2$, a triangle inside the indicated integration range. The same drop is nonnegative for all $j$.

Consider a rule that marks some nodes using only the revealed bits at each time, with the property that along each path the $k_t$ of marked nodes are nonincreasing. Let $\sigma$ be the first mark. Start the potential at $F_{k_\sigma}(M_\sigma)$ there. On every subsequent mark replace its index by the new $k_t$ before paying the next conditional drop. At an unmarked step hold the index fixed. An index replacement only decreases the potential. Thus on the finite tree, summing expected drops gives
$$
 \frac38 E_Q\sum_{t\ {\rm marked}}a_t^2
 \le \log(2e)E_P[1_{\{\sigma<\infty\}}M_\sigma]
 =\log(2e)Q\{\text{there is a mark}\}. \tag{2}
$$
The equality follows by summing over first-mark nodes. No optional limit at infinite time is involved.

## Turning weights into marking rules

Fix $x$. At each time $t$ let $d_t$ be the maximum weight of an earlier strictly increasing sequence whose last bin is strictly smaller than $k_t$, with zero allowed. It is determined from the current node and its ancestors. Give this node the interval $(d_t,d_t+w_t]$ on the positive real line. For each fixed real $r>0$ mark exactly the nodes whose interval contains $r$.

If $s<t$ and $k_s<k_t$ on a path, then $d_t\ge d_s+w_s$. Hence two marks for the same $r$ must have nonincreasing bin indices. Equation (2) applies. Integrate over $r$. Each time appears with weight $w_t$, and the measure of all $r$ ever used on the path is at most $\mathcal A(x,\omega)$ because every right endpoint is the weight of an increasing sequence. We get
$$
 \sum_t E_Q[w_t a_t^2]\le \tfrac83\log(2e)\,E_Q\mathcal A(x,\omega). \tag{3}
$$
Using the probability of a first mark in (2) is what gives an expectation in (3) in place of the maximum over all auxiliary lists.

## From actual blocks to the tree

In block $B$, divide the retained amount for each occupied address $z$ among $t\in J_i$ proportionally to its contributions to $R_B(z)$, using zero when the cap vanishes. Split this amount equally among the sites with that address. At a site the resulting weights sum to at most one. For each $t$, the total assigned to each address is at most $w_{B,t}(\tau_t(z))$. Under uniform $h_i$-addresses the truncated $t$-address is uniform, and the first $t$ bits of its top list have law $Q$. Thus, if $A_t$ is the mean on the actual containing $t$-tile,
$$
 E_{x\mid B}[C_i b_i^2]\le
 2\sum_{t\in J_i} E_Q[w_{B,t}a_t^2]+
 2E_{x\mid B}\max_{t\in J_i}|A_t-b_i|^2 .
$$
The second term sums to a constant after averaging over blocks by the maximal estimate in the proof of (8) in [the length note](length_credit.md). For the shifted bands, use clipped tile projections from $h_i/16$ through $h_i$. The squared norm losses overlap at most four times. The endpoint comparison remains at height $h_i$ itself. Averaging the first term over $x$, then applying (3) for each fixed $x$, proves (1). The usual maximal disjoint small-mean blocks give the density conclusion.

## A superlinear allowance on subpolynomial lengths

Take any nonnegative nondecreasing $U_i=o(i)$ and nondecreasing $g_i\ge1$ with
$$
 g_n(1+U_n)=o(n).
$$
For $t\in J_i$ give weight $g_i$ when $\log M_t\le U_i$ and zero otherwise. In this example all negative bins can be pooled at constant total expected cost per unit weight. For $j<0$ the initial value $F_j(1)$ is at most $C e^j$, so summing the fixed-bin drop bound over negative bins and multiplying by $g_n$ costs $O(g_n)$. For nonnegative bins the increasing sequence in (1) has at most $1+\lfloor U_n\rfloor$ nonzero entries. Applying (1) to the nonnegative part and the same allocation to the negative part proves the desired $o(n)$ bound.

Each address having a fixed positive fraction of its intermediate heights with $M_t\le e^{U_i}$ thus receives an allowance of order $h_i g_i$. For example, if $\log^+ M_t\le C\sqrt{\log h_i}$ on that fraction, any power $g_i=i^\alpha$ with $0<\alpha<1/2$ works. At a fixed bound one can take any nondecreasing $g_i=o(i)$, and the separate fixed-weight argument in the length note even permits $g_i=i$.

For **every** prescribed $U_i=o(i)$ there is some diverging nondecreasing $g_i$ satisfying the requirement. Replace $U_i$ by its running maximum $\bar U_i$, still $o(i)$, and use for large $i$ the square root of $\inf_{k\ge i} k/(1+\bar U_k)$. The finite initial segment can use weight one. This includes every subpolynomial normalized length threshold $h_i^{\gamma_i}$ with $\gamma_i\to0$.

## An observable obstruction to failure

Given any rule, set weights to zero at nodes that never occur among the actual shorter tile lists in their block. This leaves the actual credit unchanged and can only lower the cost. For example take $w_{B,t}=2$ on the observed nodes and zero elsewhere, with the unshifted bands. This gives the ordinary cap $h_i$ on every occupied address. If the positive-average hypothesis at that cap holds and density fails, (1) forces $E_{x,Q}\mathcal A\ge c n$ along some sequence of prefix sizes, by the small-mean stopping argument. This is a constraint on how the **same** auxiliary expansion can encounter observed lists in different actual blocks. It does not imply that any one physical site's own changing lists are a single auxiliary path.

The same obstruction holds with the additional restriction $|a_t|\ge\epsilon$ on the nodes, for some fixed $\epsilon>0$. Here are the details. If ordinary density fails, along a subsequence the event $|b_i|\ge 2\epsilon$ for every $i$ must have probability at least $\eta>0$ for suitable fixed $\epsilon,\eta$, by the stopping argument. On that event the unmodified credit has sum at least $\delta n$ on a subset of mass at least $\eta/2$ for all large members of that subsequence. In a block with $|b_i|\ge2\epsilon$ any site whose address loses credit has $\max_{t\in J_i}|A_t-b_i|\ge\epsilon$. The difference in block credits is bounded by the fraction of such sites. The summed expectation of this difference on blocks with $|b_i|\ge 2\epsilon$ is therefore $O(\epsilon^{-2})$ by the same maximal estimate. The modified left side of (1) is still at least a positive constant times $n$ along the subsequence.

In particular the necessary increasing chain may be required to hit only actually observed, substantially biased tile lists. The estimate controls its expected length. It does not exclude such chains for the classical word.
