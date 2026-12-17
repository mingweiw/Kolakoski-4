# The information in a string of initial singletons

17 December 2026 · Proposed proof for review

One can read a variational principle for the growth of the language by looking only at what happens after a **rare event in the ordinary letters**. The event is nested in the observation depth. It requires no information about the past to recognize it.

For a ray, take its run lengths and omit the first run if it is a singleton. Call this operation \(D^+\). Use the event
\[
   E_n=\{\text{the first two digits of }(D^+)^j y
                       \text{ differ for }j=0,\ldots,n-1\}.
\]
Thus in the [one-pass code](sequential.md) each of the first \(n\) skew decisions took the more probable branch. Let \(C_n\) be the shortest prefix reaching derivative height \(n\) with terminal length one. It sees the outcomes of \(n\) complete ternary decisions, and in particular sees \(E_n\). Write \(\mathcal E_n\) for the set of such prefixes on \(E_n\). Take the full smooth language or all starting positions of \(W\).

For any horizontally stationary probability \(\xi\) on the corresponding bilateral space write
\[
       u_n(\xi)=-\log\xi(E_n),\qquad
       h_{p,n}(\xi)=H_{p,\xi}(C_n\mid E_n).
\]
The entropy means the ordinary Rényi entropy of a probability vector, the one conditioned on this **single event**. At \(p=1\) use Shannon entropy. In the full language the canonical law makes \(E_n\) have probability \((2/3)^n\), with \(2^{n+1}\) equally likely words upon conditioning. The initial digit and the \(n\) fair choices following the singletons specify them.

**Theorem.** For \(t\le0\) let \(b(t)\) be the [negative pressure](law_pressure.md), the exponential log rate of the sum of \(t\)-th powers of literal tile lengths with seed 2 and both orientations. For every \(1\le p\le\infty\),
\[
 \boxed{\quad b(t)=\lim_n\frac1n\log\sum_{w\in\mathcal E_n}|w|^t
       =\max_\xi\liminf_n\frac{h_{p,n}(\xi)+t u_n(\xi)}{n} .\quad}    \tag{1}
\]
One may take limsup. For a given \(t\) a single horizontally stationary probability realizes all orders, with actual limits. In particular with the ordinary inverse common-prefix metric,
\[
    \boxed{\quad \dim_H X=1+\max_\xi\liminf_n
                                 \frac{h_{p,n}(\xi)}{u_n(\xi)} .\quad} \tag{2}
\]
The same holds with limsup. The conditional Shannon formula here works also at strictly negative orders. The [unconditioned formula](height_variation.md) uses a different entropy and a different length statistic.

## 1. The probability of the event and the lengths of its words

Fix \(n\) and use the [shifted cuts](height_address.md). For a top letter at \(i\), the shifted start is \(P^n(i)\), using \(P(j)=S(j)-1\) at each step. The shortest prefix \(C_n\) at this very start is
\[
                       [P^n(i),Q^n(i+1)),\qquad Q(j)=S(j-1)+2 .
\]
Every such start passes \(E_n\). Conversely if the first run is an exposed singleton, the initial mark is one place before the first retained run. Repeating \(n\) times gives precisely the shifted start. Thus \(\mathcal E_n\) is the set of the words of (2) in [the stopping test](stopping_test.md#1-the-earlier-stopping-rule) with shifted offset zero. Each determines and is determined by the top key, including all \(n\) colors at the ordinary cut.

If \(G_n\) is the reciprocal intensity of ordinary \(n\)-cuts under \(\xi\), and \(q_n\) the key law there, the [change of cut](height_address.md#3-probabilities) gives the exact identities
\[
                  \xi(E_n)=1/G_n,\qquad
                  \mathcal L_\xi(C_n\mid E_n)=q_n                    \tag{3}
\]
under the word-key correspondence. In particular \(n\log(4/3)\le u_n\le n\log(5/3)\), since the successive derivative laws have no triples.

At a typical cut the lengths of neighboring tiles have the same expectation \(G_n\) by stationarity in tile number. Each word in (3) covers its entire ordinary tile. It is contained in the union of that tile and three on either side, by \(P^n(i)\ge S^n(i-3)\) and its reflected version \(Q^n(i+1)\le S^n(i+4)\). For the latter inequality a one-step gap of four letters has sum at least five. Consequently
\[
             G_n\le E_\xi(|C_n|\mid E_n)\le 7G_n .                  \tag{4}
\]

## 2. Two inequalities and equality of the rates

For \(t\le0\), \(n\ge1\), let \(Z_{n-1}^2(t)\) be the defining tile sum. Then
\[
       h_{p,n}(\xi)+t\log(7G_n)
       \le\log\sum_{w\in\mathcal E_n}|w|^t
       \le\log(4 Z_{n-1}^2(t)).                                    \tag{5}
\]
For the first inequality use \(H_p\le H_1\), (4), Jensen and the relative entropy inequality with probabilities proportional to \(|w|^t\). For the second, lift the top digit **once** with the mandatory left guard and the minimum right guard. The resulting word contains both digits. Choose its first 2. The remaining \(n-1\) steps include the complete ordinary expansion of that 2. Hence the word's \(t\)-weight is at most that of the chosen key at depth \(n-1\). For a fixed initial digit and first color the chosen position is prescribed, and the successive colors at that position determine the colors for continuing the whole word by transport over the known left portion. There are at most four initial choices. In the classical case all selected 2s are actual digits of \(W\), since the starts in \(E_n\) have \(i\ge1\), with \(P^j(1)=1\).

For \(t<0\) take \(x\) either one-sided slope of \(b\) there, or at zero take \(x=b'_-(0)\). Put \(f=b(t)-tx\). By [the uniform height construction](law_uniform.md) there is one stationary \(\nu\) with \(\log G_n=xn+o(n)\) and every depth-\(n\) marked address of probability at most \(e^{-(f+x)n+o(n)}\). Each ordinary offset of a key \(k\) has probability \(q_n(k)/G_n\). It follows that
\[
               h_{\infty,n}(\nu)\ge nf-o(n).
\]
Insert this in (5) and use the defining pressure limit at the right. This proves (1) and \(h_{p,n}(\nu)/n\to f\) for every order in the theorem. For (2) set \(t=-d_X\), where \(b(-d_X)=0\), and divide by \(u_n\asymp n\). Use [the ordinary Hausdorff dimension](raw_dimension.md) \(1+d_X\).

## 3. Information and growth after conditioning

For the same \(\nu\), under the sequence of conditional probabilities \(\nu(\cdot\mid E_n)\),
\[
      \frac{\log|C_n|}{n}\ \longrightarrow x,\qquad
      \frac{-\log \nu([C_n]\mid E_n)}{n}\ \longrightarrow f           \tag{6}
\]
in probability and in \(L^1\). In fact the lower tail of either observation at fixed distance from the limit is exponentially small or empty eventually. The upper length tail is exponentially small by (4). For \(y<x\), choose \(s<0\) with \(b(s)-sy<f\), possible by using \(t\) itself or a left secant at zero. The number of words with \(|C_n|\le e^{ny}\) is at most \(e^{n(b(s)-sy)+o(n)}\) by (1). Multiply by the maximum conditional mass. The length assertion in \(L^1\) follows by boundedness after division by \(n\). The information is bounded below by \(nf-o(n)\) uniformly, and its mean is \(nf+o(n)\), giving both conclusions.

There is also an entropy comparison of the conditional law to the word weights,
\[
        {\rm KL}\!\left(\nu(C_n\in\cdot\mid E_n)\ \middle\Vert\
                    \frac{|w|^t}{\sum_{v\in\mathcal E_n}|v|^t}\right)
                       =o(n) .
\]
Expand the definition and use (1) and (6). No assertion of convergence in total variation follows from this rate. Since the sampling event changes with \(n\) and has exponentially small mass, (6) also leaves open the almost sure slow levels under ordinary unconditioned sampling.
