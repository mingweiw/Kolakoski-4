# Restarting the length estimate and counting earlier deviations

This note gives variants of the [finite energy argument](length_credit.md). The cap at one height can ignore the initial part of each expansion. The reference calculations in this note do not use finite search certificates.

## A common allocation rule

Use $D_h=2\cdot 3^h$ and $f(w)=(2w-3)/3$. On a single expansion list weighted by $Q$, let $B_t$ be the mean of $f$ in the word after $t$ integrations and $M_t$ be its length divided by $(3/2)^t$. Consider any nonnegative $\omega_t$ determined by the first $t$ bits of this list, counting the seed first. At a physical site, use the top list of its containing $t$-tile to evaluate $\omega_t$. The top is reset at each height.

At a dyadic test height $h=2^i$ use a cap
$$
 R_h(z)=g_i \sum_{h/2\le t<h}\omega_t(z),\qquad g_i\ge1,
$$
and let $C_h$ denote the corresponding block credit fraction. Write $b_h$ for the block mean of $f$. In a prefix of $D_N$ sites with $n=\lfloor\log_2(N/2)\rfloor$,
$$
 \sum_{i=1}^n E[C_{2^i}b_{2^i}^2]
 \le C+2\sum_{i=1}^n g_i
      \sum_{2^{i-1}\le t<2^i}E_Q[B_t^2\omega_t]. \tag{1}
$$
This is the unweighted version of the allocation proof for (8) in the main note. The mark on a shorter tile has the uniform address marginal when counting addresses. The errors of replacing tile means by block means cost a constant via Doob's inequality, independently of all caps. Consequently a right side $o(n)$ and positive average credit on most sites suffice for ordinary half-density. The same conclusion allows an added $o(h)$ allowance by the earlier sublinear argument.

## Reusing a length ratio

Divide the integers $i\ge1$ into groups $2^j\le i<2^{j+1}$ for $j\ge0$. Let $s_j=2^{2^j-1}$, the first possible expansion time in group $j$. For each $j$ choose a nonnegative function $X_j$ of the initial $s_j$ bits, with $E_P X_j\le1$ under fair sampling. It can be the likelihood $M_{s_j}$, a convex mixture of earlier likelihoods, or the likelihood at a stopping time at most $s_j$. Use
$$
 \omega_t=\sqrt{X_j/M_t}
$$
in that group. Importantly $X_j$ is evaluated from the top of the chosen $t$-tile. The fair conditional square-root estimate yields
$$
 \sum_{t=s_j}^{s_{j+1}-1} E_Q[B_t^2\sqrt{X_j/M_t}]
 \le8E_P\sqrt{X_jM_{s_j}}\le8 .
$$
Indeed $\sqrt{X_j}$ is fixed before the first tested sign in this sum. Multiply the original conditional inequality by this factor, telescope and use Cauchy–Schwarz. Therefore any $g_i=o(i)$ works in (1), since the sum of the suprema of $g_i$ on these geometric groups through $n$ is $o(n)$.

With $X_j=M_{s_j}$, a fixed positive fraction of the shorter heights having $M_t/M_{s_j}\le K$ suffices for an allowance of order $h g_i$. This can be as close as $h\log h/\ell(h)$ for an arbitrarily slowly increasing $\ell(h)\to\infty$. No size restriction is imposed on $M_{s_j}$ itself.

## A deterministic alternative using the earlier means

Fix $0<\alpha<1$ and $\epsilon>0$. On the expansion of a single seed define
$$
 E_t=\sum_{\lceil t^\alpha\rceil\le r<t}B_r^2,\qquad
 \omega_t=(1+E_t)^{-1-\epsilon}.
$$
These use only the first $t$ bits. For any $1<a<1/\alpha$ split the times into groups $\exp(a^j)\le t<\exp(a^{j+1})$, ignoring finitely many initial times. Within one group, $E_t$ includes all earlier squared means in that group. Write $x_t=B_t^2\le1$ and $S_t$ for their cumulative total strictly before $t$ in the group. Then on **every list**
$$
 \sum_{\rm group} x_t(1+E_t)^{-1-\epsilon}
 \le\sum_{\rm group} x_t(1+S_t)^{-1-\epsilon}
 \le2^{1+\epsilon}\int_0^\infty(1+s)^{-1-\epsilon}ds .
$$
The last inequality follows by integrating over $[S_t,S_t+x_t]$. The same geometric summation now allows $g_i=o(i)$ in (1) because the corresponding $i$ are of order $a^j$. This gives nearly $h\log h$ allowance when a fixed positive fraction of the shorter expansions have bounded earlier energy over the indicated window. It can cover lists with very large absolute lengths.

If the entire history $\sum_{0\le r<t} B_r^2$ is used in place of $E_t$, the integral bounds the full series. One can then take $g_i=i$ by the truncation argument in (9) of the main note. The same reasoning permits a sum of any fixed number of these allowances by subadditivity of the clipping function.

These rules give count tests on the original word. They do not prove the required positive credit or exclude histories with both large growth and high repetition.
