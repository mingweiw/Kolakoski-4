# Recovering the component entropy from counts on the original word

This note uses only the global tightness assumption (G) and the canonical interval lemma in [the half-depth proof](Half_Depth.md). Work on any unbounded sequence of prefix parameters $N$ on which (G) holds. There is no assumption on the gaps for the assertion below. Write $h=\lfloor N/9\rfloor$ and use natural logarithms. Define
$$
 R_{N,m}(x)=\min_{\substack{m\le k\le2h,\ J\subset I_N\\
                     x\in J,\ |J|\le D_{2h}}}
             \frac{\log^+d_k(J,x)}{k}.
$$
Here $x$ is uniform in the classical prefix $I_N$, $D_j=2\cdot3^j$ and $d_k$ is the address frequency relative to uniform. Use $N$ large enough that $m\le2h$.

If $r$ is the vertical entropy of the canonical horizontal components in nats per trit, then for every $\epsilon>0$,
$$
 \boxed{\displaystyle
 \lim_{m\to\infty}\limsup_{N\to\infty}
 \Pr_x\{|R_{N,m}(x)-r|>\epsilon\}=0 .}
$$
The inner limit superior uses the indicated sequence. This recovers either zero or a value greater than $\log(3/2)$ by the dichotomy in the main proof. The observation length tends to infinity before the lower height. There is no general rate here for replacing this order by a prescribed diagonal.

To verify it, use a marked row with the canonical law $\rho$. The unrestricted infimum $a_k$ of relative frequency over all finite intervals containing its origin satisfies $\log^+a_k/k\to r$ almost surely by the main proof. Thus $\inf_{k\ge m}(\log^+a_k)/k$ tends to $r$ almost surely as $m\to\infty$. This gives the lower bound even if the intervals included in the observed minimum are restricted. For the upper bound take just $k=m$. For each fixed $m$, as $N\to\infty$ the allowed lengths $D_{2h}$ go to infinity, so the smallest relative frequency at that height decreases to $a_m$. This gives the upper bound after $m\to\infty$. Leave half the error tolerance in each of these convergence arguments.

For the actual transfer, remove marks within $D_{2h}$ of either boundary of the full $N$-tile. Their canonical mass is at most $2D_{2h}(2/3)^N=o(1)$. The remaining two-sided neighborhood used above is determined by the marked $N$-address. Any event of that address has actual probability at most $\Pr_x\{n_N>M\}+M\rho(E)$, including the event of a removed mark. Prefix-end strips on the physical word itself cost at most $2D_{2h}/D_N$. First choose $M$ large by tightness and then take the two limits of the canonical estimates. This proves the assertion.

In particular, under (G), canonical ergodicity is equivalent to the existence of some deterministic sequence $m(N)\to\infty$ with $R_{N,m(N)}\to0$ in probability. For the forward direction take a sufficiently slow diagonal in the displayed limit. For the reverse direction use the lower bound for every fixed $m$, since restricting the range of heights increases the minimum. If the tested prefix parameters have bounded gaps this also gives every canonical frequency on the classical word. The implication from canonical ergodicity to local smallness here uses a choice of interval length independent of $k$. It does not give the fixed-block half-depth count (L).

