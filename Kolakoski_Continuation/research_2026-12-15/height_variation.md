# A variational formula using only ordinary stopping prefixes

17 December 2026 · Proposed proof for review

Work in the full smooth space or the classical language. Read digits, stopping at the first prefix \(V_n\) whose trimmed derivative height is \(n\), \(n\ge1\). Let \(\mathcal V_n\) be the set of such words, with each distinct word counted once. For the classical set include all starting positions of \(W\). Use the [exponential rate of the tile sums](law_moments.md) \(P(t)\), with seed 2 for \(t\le0\) and both seeds for \(t\ge1\).

**Theorem 1.** Take any \(t\le0\) or \(t\ge1\). Then
\[
    \boxed{\quad\lim_n\frac1n\log
                   \sum_{v\in\mathcal V_n}|v|^{t-1}=P(t).\quad}      \tag{1}
\]
The power here is one higher than in the [count over all words of height \(n\)](classical_heights.md). For instance the number of shortest prefixes in the full language is exactly \(4\cdot3^{n-1}\), by the first bit, \(n-1\) completed ternary choices and the next skew decision in [the sequential code](sequential.md#1-a-bit-followed-by-ternary-choices).

For a horizontally stationary probability \(\xi\) on the corresponding bilateral space put
\[
           R_n(\xi)=\left(E_\xi\frac1{|V_n|}\right)^{-1}.
\]
This harmonic mean uses the same observed words as the Rényi entropy \(H_p(V_n)\). In particular \(H_\infty(V_n)\) is minus the log probability of the most frequent stopping prefix.

**Theorem 2.** For \(t\ge1\) use any \(1\le p\le\infty\). For \(t<0\) use \(1+1/|t|\le p\le\infty\). For \(t=0\) take \(p=\infty\). In these ranges,
\[
 \boxed{\quad P(t)=\max_{\xi}\liminf_n
       \frac{H_{p,\xi}(V_n)+(t-1)\log R_n(\xi)}n .\quad}             \tag{2}
\]
One may use limsup instead. At a given \(t\) one stationary law works for all the displayed orders and has actual limits. Equivalently one can observe the depth-\(n\) address \(U_n\) and replace \(R_n\) by the harmonic mean of the containing tile length.

**Corollary.** For the ordinary word-count exponent and Hausdorff dimension \(1+d_X\) we obtain
\[
             \boxed{\quad 1+d_X=\max_\xi\limsup_n
                    \frac{H_{\infty,\xi}(V_n)}{\log R_n(\xi)} .\quad} \tag{3}
\]
One can again use liminf. For \(d_X>0\) this holds also with \(H_p\) for \(p\ge1+1/d_X\). In the full language \(p=\log3/\log2\) is admissible since \(d_X\ge\log2/\log(3/2)\). This formula concerns *one* stationary probability used for every finite height. The expression in (3) does not require recovering run-boundary positions or a probability on row laws.

## 1. Comparing the harmonic means

Fix \(\xi\) and let \(G_n\) be the reciprocal intensity of \(n\)-cuts. The mean tile length at a cut is \(G_n\), and at a uniform site its harmonic mean is \(G_n\). Moreover
\[
        \frac{G_n}{C(n+1)}\le R_n\le C(n+1)G_n .                    \tag{4}
\]
No uniform ratio for neighboring tile lengths is needed.

For one side, a word contained in one \((n-1)\)-tile has height at most \(n-1\), by derivative containment. Thus
\(\Pr_\xi(|V_n|\le N)\le N/G_{n-1}\le2N/G_n\) with \(G_0=1\). Each higher cut groups at most two tiles. Summing the reciprocal length over dyadic classes through \(|V_n|\le3\cdot2^n\) gives \(1/R_n\le C(n+1)/G_n\).

For the other side take a typical \(n\)-cut and write \(L_i\), \(i\ge0\), for the lengths of successive tiles from it. The list is stationary in tile number. Starting anywhere in tile 0, reading to the end of tile 7 suffices to reach height \(n\), by the [seven-tile bound](word_entropy.md#the-window-estimate). Consequently
\[
            E_\xi(1/|V_n|)
              \ \ge\ \frac1{G_n}\,E_{\rm cut}
                             \frac{L_0}{L_0+\cdots+L_7}.
\]
Every block of \(7n+1\) tile starts includes an \(i\) with \(\sum_{j=0}^7 L_{i+j}\le15L_i\). Otherwise start at the first and repeatedly advance by at most seven places to a length strictly greater than twice the current length. This permits \(n+1\) doublings, impossible in \([1,2^n]\). Stationarity bounds the expectation below by \(1/(15(7n+1))\). This proves (4). Finally \(\log G_n\asymp n\), since the successive mean factors lie between \(4/3\) and \(5/3\) by the absence of triples in every derivative law.

## 2. Counting an antichain of words

Write \(Z_j(t)\) for the finite sum defining \(P(t)\). For \(n>3\) put \(j=n-3\). Use the [assignment in the classical counting proof](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor). A shortest prefix with \(N\le |v|<2N\) has an interior seed-2 tile of height \(j\) of length at most \(2N\), and a tile in its enlarged context of length at least \(N/28\). For \(t\le0\) use the first, for \(t\ge1\) the second.

The number of possible words in this **whole length band** served by one key is at most \(CN\). Indeed record the bounded top context, the chosen letter in it, and the distance of the start from the literal left cut of the retained \(j\)-th derivative. There are \(O(N)\) choices. The key and the context determine a common integrated neighborhood, by transport of the colors to its beginning. All the words with that information and start are prefixes of the same finite word. Two different ones cannot both be first to attain height \(n\). At the origin one uses the clipped context as in the assignment proof.

The number in the band is therefore at most \(C_t N^{1-t}Z_j(t)\). Multiplying by at most \(C_t N^{t-1}\) per word and summing over the \(O(n)\) dyadic bands gives
\[
           Q_n(t):=\sum_{v\in\mathcal V_n}|v|^{t-1}
                           \le C'_t(n+1)Z_{n-3}(t).                 \tag{5}
\]
For the full language a two-sided smooth extension supplies the bounded context. For the classical language the bound also includes initial words never seen in any bilateral limit. Every stationary law in (2) uses only words in the counted language.

## 3. The entropy inequality at one depth

Suppose a finite observation has probabilities \(q_i\) and positive lengths \(l_i\). Include cells of zero probability in the length sum if desired. Write \(R=(\sum q_i/l_i)^{-1}\). For \(p>1\) finite set \(d=(t-1)(1-1/p)\). Hölder gives
\[
      E l^d\le \Big(\sum q_i^p\Big)^{1/p}
                      \Big(\sum l_i^{t-1}\Big)^{1-1/p}.
\]
In the asserted ranges \(d\ge0\) or \(d\le-1\). Jensen applied to \(y\mapsto y^{-d}\) at \(y=1/l\) gives \(E l^d\ge R^d\). Consequently
\[
               H_p+(t-1)\log R\le \log\sum l_i^{t-1}.             \tag{6}
\]
At \(p=\infty\) use \(E l^{t-1}\le(\max q_i)\sum l_i^{t-1}\). At \(p=1,\ t\ge1\) the entropy inequality relative to probabilities proportional to \(l_i^{t-1}\) and \(E\log l\ge\log R\) give (6).

For \(V_n\) this proves the upper bound in (2) by (5). For addresses take \(l_i\) to be the length of the specified tile, counted once per offset. At \(t\ge1\) the resulting sum is \(Z_n(t)\). At \(t\le0\) retain only addresses with top digit 2 on the left of Hölder or the max-probability bound. Use \(y={\bf1}_{\mathrm{seed}=2}/l\). Then \(E y\ge1/(3G_n)\) since at least a third of the tiles by number have seed 2. Now \(-d\ge1\), using \(d=t-1\) at infinity. The same calculation gives
\[
           H_{p,\xi}(U_n)+(t-1)\log G_n\le\log Z_n(t)+(1-t)\log3.
\]

## 4. Attainment

Choose the stationary \(\nu\) of [the sharp entropy argument](law_moments.md) at an endpoint slope \(x\) for \(t\), using the inward one-sided slope at 0 or 1. Put \(a=P(t)+(1-t)x\). The [uniform construction](law_uniform.md) gives \(\log G_n=nx+o(n)\), and (4) gives \(\log R_n=nx+o(n)\). For either observation its min-entropy is at least \(na-o(n)\). Hence all the orders in the theorem give a lower limit at least \(a+(t-1)x=P(t)\). This proves (2) and also the missing lower bound for (1) by (6). In particular the Shannon conclusion in the fast range needs no separate uniform integrability argument.

For (3) take \(t=-d_X\) and use \(P(-d_X)=0\). Divide the upper estimate by \(\log R_n\asymp n\) and use the attaining law for equality. The identification of \(1+d_X\) with the Hausdorff dimension is the [raw dimension theorem](raw_dimension.md). The argument for (3) does not claim that every optimizing measure has that pointwise dimension.

## 5. A variant for every order above one

At \(t\le0\), for \(1<p<\infty\) without the restriction on \(p\), replace the numerator in (2) by
\[
                H_{p,\xi}(V_n)+\frac{p}{p-1}\log E_\xi |V_n|^d.
\]
The maximum of the lower or upper rate is still \(P(t)\). Hölder alone gives the upper bound. For the same attaining law, by [the ordinary height estimate](law_moments.md#1-many-sites-on-the-logarithmic-scale), the chance of reaching height \(n\) by \(\lceil e^{(x+\epsilon)n}\rceil\) letters is at least \(e^{-o(n)}\). Thus for \(d<0\) the lower log rate of the moment is at least \(d(x+\epsilon)\). Send \(\epsilon\) down to zero. This variant avoids any conclusion from a negative fractional moment to the harmonic mean.
