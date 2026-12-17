# Recovering internal states of two deterministic readers

**14 December 2026.** The preceding [unitary estimate](https://chatgpt.com/space/page_ebea05d923f0819187d914727e420990) applies to reversible machines. The [rank argument](irreversible_machines.md) treats arbitrary forward updates with linearly many states in the tile height. Here we allow exponentially many states in the height and simultaneous independent passes in both directions. The new idea is to decode a state at an intermediate cut by ordering the candidate states by their probabilities. Correct decoding at the far end guarantees correct decoding from every earlier output along the way.

## Result

Use the labels $a_i$ consisting of the digit and first $k$ ancestral trits. Let one deterministic machine read the labels from left to right, and a second one independently from right to left. Each starts from an arbitrary state at its end of the interval. Write $s_i^+,s_i^-$ for the two states just before each machine reads $a_i$. Arbitrary label-dependent update maps, including maps that merge states, are permitted. Let $U_i$ be a unitary on a Hilbert space and $F_i$ a vector in its unit ball, each a prescribed function of $(s_i^+,s_i^-,a_i)$. Put $D_i=U_0\cdots U_{i-1}$ with $D_0=I$. Let $u_i,r_i$ be the numbers of singleton and right-child steps in the first $h$ trits. For unit complex $z,w$ put $\Delta=\max(|1-z|,|1-w|)$.

**Theorem.** There are absolute $\kappa,c,C>0$ such that on every seed-two tile of height $h$, with $k\le h/1000$, the product of the numbers of machine states can be as large as $\exp(\kappa h)$, and
$$
 \boxed{\left\|\frac1N\sum_{i=0}^{N-1} z^{u_i}w^{r_i}D_iF_i\right\|
                  \le C e^{-ch\Delta^2}.} \tag{1}
$$
Here $N$ is the tile length. On every interval of $N$ sites of a smooth hierarchy, use $h=\lfloor(\log_2 N)/2\rfloor$, $k\le h/2000$ and product of state counts at most $\exp(\kappa h/2)$. The same conclusion holds with adjusted constants. Consequently even a pair of machines with $N^{o(1)}$ states cannot predict singleton parity with fixed positive advantage on unbounded intervals. Output functions and machines can vary with the interval. The argument does not give a useful numerical value of $\kappa$.

The proof inherits only the scalar geometry, growth estimates and finite pressure bounds specified in [the rank proof](irreversible_machines.md). We spell out the changes because direct reversal of a noninvertible state update would be invalid.

## Tilt and entropy

If the tile assertion fails, choose $\kappa=c=1/\nu,\ C=e^\nu$ in violating examples. Then $h\to\infty$, $h\Delta^2\to\infty$, the log of the product of state counts is $o(h)$, and the negative log of the left side is $o(h\Delta^2)$. In the actual computation, both boundary input states and the type of each tile determine all its internal data. As in the rank proof, descend by probabilities $P$ proportional to child vector-sum norms, with $Q$ the child length law, down to $k_0=\max(k,360)$. The ordered product recursion is unchanged. In particular
$$
 D(P\Vert Q)+E_P\sum -\log\rho=o(h\Delta^2),
$$
where $\rho$ is the norm at a node divided by the sum of child norms. As in the rank proof, the left side is bounded above by the root cost. The type determines the whole lower label list at heights at least $k_0$.

For an encountered tile of height $t$, let $\tau_t$ be its type and $O_t$ its pair of **outgoing** states, at the right edge for the forward reader and the left edge for the backward reader. Given the type of a larger tile, the location of the smaller tile and $O_t$, one recovers both outgoing states of the larger tile by traversing its two remaining segments in the appropriate directions. Thus the entropy calculation with $Z_t=(\tau_t,O_t)$ in the rank proof is unchanged. The endpoint term $\log M$ there becomes the log of the product of the state counts. In particular for the fixed window $n=10000$ the lower limit of mean upward conditional entropy per trit still exceeds $0.4046$.

## A decoder that also works at every earlier stopping cut

Work with one of the readers, writing $O_t$ temporarily for its single outgoing state and $E_t=H_P(O_t\mid\tau_t)$. All distributions in this paragraph are at a specified height within the given complete computation. Take a fixed depth $d\ge1$ down from a window root of height $l$. Let $R=\tau_l$, $I$ the index of its sampled subtree at height $l-d$, $T=\tau_{l-d}$, $X=O_{l-d}$ and $Y=O_l$. We have
$$
 T=T(R,I),\qquad Y=g_{R,I}(X).
$$
The function $g$ simply advances the state through the suffix in the reader's order. Consequently
$$
 I_P(X;R,I\mid T)+H_P(X\mid Y,R,I)
   = E_{l-d}-E_l + I_P(Y;I\mid R). \tag{2}
$$
The first term on the left is mutual information, with the letter $I$ inside the parentheses denoting the position variable. To verify the identity subtract $H_P(X\mid R,I)$ from $E_{l-d}$ and use the deterministic map to decompose this conditional entropy.

The last term on the right is bounded by the mean conditional relative entropy of the $d$ steps against the physical descent, conditioning on the full history to this root. Indeed that history specifies $R,Y$, and the reference position probabilities depend only on $R$. This follows by conditioning the log likelihood first on $R$ and then on the history. Averaged over $l$, this term is $o(1)$ by the path chain rule at fixed $d$. The difference of the $E$ terms telescopes with total endpoint cost at most $d$ times the log state count. Both nonnegative terms on the left therefore have mean $o(1)$.

For a given subtree type $T$ order all states by decreasing $p=P(X=\cdot\mid T)$ with fixed tie choices. Given the output $Y$, guess the first state in this order that maps to $Y$ under $g_{R,I}$. Write $q'=P(X=\cdot\mid R,I)$. At fixed $R,I$, the optimal error using $q'$ is bounded by the conditional entropy of $X$ given $Y$ there, since $1-\max p_i\le-\log\max p_i\le H(p)$ on every fiber. Replacing the optimal ordering by the $p$ ordering costs at most $2\|p-q'\|_{\rm TV}$, by comparing the two decision rules under both distributions. By Pinsker's inequality and (2), the mean error tends to zero. All probabilities here concern the tilted path. There is no assertion of uniform counting over states.

If the actual $X$ wins this comparison, it also wins when one is told the output along **any initial segment** of the same suffix. Indeed the candidate fiber for the shorter map and that actual output is a subset of the full fiber and contains $X$. The same fixed ordering applies. The decoder for that shorter map therefore needs only $T$, the labels up to the stopping cut and the known state at that cut. It does not need the rest of the root.

Apply this separately to both readers and all depths up to a fixed $W$. Outside a set of window roots of vanishing mean probability, both decoders are correct for **every** subtree of any fixed positive physical share through depth $W$. To see this, the mean $P$ probability of a failing path tends to zero by the finite union bound. Conditional variation from the physical law tends to zero on average at fixed width. A failing visible subtree would contribute at least its share to the corresponding conditional physical probability. These statements use the full root history when determining the actual states.

## Three visible pieces

The retention argument needs a middle tile with an earlier and a later visible subtile. We explain the extension of the [two-piece calculation](irreversible_machines.md). Use $K=n+9$, $\beta=p^{-2}$, $\delta=p^{-2}$ and the bad event A of an all-good path of length $p$, where a good transition has physical probability at least $1-\delta$. Its limiting cost is at most $0.00027$ as $p\to\infty$. Outside A the probability that some descendant through depth $K$ of share at least $\beta$ has a further depth-$B$ descendant of relative share at least $1-\delta$ is at most
$$
 K/(B\beta(1-\delta))+o(1)
$$
by the separated last failures in that calculation. Take $B=p^5$. On the remaining roots any such visible tile has two depth-$B$ descendants of root share at least $\xi=\beta\delta/2^B$.

Apply the same last-failure estimate outside the **same** A with $K'=K+B$, threshold $\xi$, and $B'\ge pK'/(\xi(1-\delta))$. Its additional limiting cost is at most $1/p$. Both descendants can now be split again. Choose three of the resulting four pieces by a fixed type-dependent rule and order them from physical left to right as $u,z,v$. They are disjoint and have root share at least $\xi\delta/2^{B'}$. The choices can be made by taking the two largest relative masses, with fixed tie breaking, at both splits.

Take $W=K+B+B'$. For fixed $p$ all widths and thresholds are fixed. Retain on these pieces the direction estimates of the rank proof, replacing its rank test by the two decoder tests above. Discard marked tiles of share below $1/p$. Pass to a diagonal sequence with $p\to\infty$ sufficiently slowly. The only nonvanishing rejection cost is still at most $0.00027$ in the limit. The effective comparison depth for the charges stays nine.

## Comparison in the original reading order

At a common upward prefix, the marked tile $a$ has the same type and the same two outgoing states in both contexts. Let $y$ be any visible witness from the scalar comparison, meaning $|y|\ge |x|/p$ for the current common tile $x$ containing $a$. Thus both $a$ and $y$ have root share at least $p^{-2}$. The ordered segment from $a$ through $y$ is identical in the two contexts, including its lower labels. Choose triples in $a$ and $y$ as above. The matching triples coincide across realizations.

* For the forward reader, decode the output of $u_a$ using the known forward output of $a$. Advance to $z_a$. If $y$ is left of $a$, decode the output of $u_y$ from that same known state at the end of $a$, then advance to $z_y$. If $y$ is right of $a$, just advance to $z_y$.
* For the backward reader, decode the output of $v_a$ from the known backward output of $a$. If $y$ is right of $a$, use $v_y$ and that same stopping state. For $y$ on the left, simply advance backward from $a$.

The intermediate-cut property is essential. Only the common segment is needed, and its labels coincide. The resulting incoming states on both $z$ pieces are identical across contexts. Both state streams on the intervening segment are determined by an input at each of its outer ends. Thus the ordered unitary transport between the beginnings of the two middle pieces is the same. Their normalized internal directions are likewise the same.

The two retained comparisons can now be subtracted exactly as in the rank proof. The added scalar path factors from the original two tiles to their middle pieces cancel between realizations. This gives the identical short-witness implications for the singleton and joint comparisons, with reversal only in the geometry. In particular the upper entropy bound remains
$$
 \max(0.235+0.152,\,0.222+0.169)+0.0056+0.00027\log3<0.397,
$$
contradicting the lower bound. This proves (1). On an interval the two incoming states at every complete tile are taken from the actual passes, and the prefix unitary factors out on the left. The clipped tiles and long unary delays have exponentially small total fraction as in the rank proof. The shorter unary delays leave at least $h/2$ binary-rooted levels, explaining the stated restrictions.

## Scope

The result allows separate passes that do not feed their states into each other's updates. Only the scoring and unitary rule combine the states. Reading in both directions does not remove the factor $\Delta^2$. Setting both characters to one leaves ordinary letter density unresolved.
