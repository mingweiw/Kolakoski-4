# Two competing scales in the information of a marked word

17 December 2026 · Proposed proof for review

Consider \(Z=Z_h(n)\) from the [marked probability theorem](marked_law.md) and let \(M_{h,s}(n)=\sum_Z p(Z)^s\). These are canonical cylinder probabilities on the full smooth language. Write \(S_s(n)=M_{0,s}(n)\), \(D_h=2\cdot3^h\), \(b=\log3\) and
\[
        P(t)=\log2+\Psi(t),\qquad P(t(s))=s b,\qquad
        \chi=P'_+(1)=\log(3/2)+J .
\]
Here \(\Psi\) is the [length pressure](complexity.md) with seed 2. In particular \(P(1)=b\) and \(S_s(n)=n^{1-t(s)+o(1)}\) by the [ordinary moment theorem](renyi.md). We let \(h\to\infty\) with \(\log n/h\to\lambda\in[0,\infty)\).

## 1. Shannon entropy and orders below one

**Theorem 1.** Under canonical sampling the following limits hold.
\[
 \boxed{\begin{aligned}
 \frac{-\log p(Z)}h &\longrightarrow b\max(1,\lambda/\chi)
                                   &&\text{almost surely and in mean},\\
 \frac{\log M_{h,s}(n)}h &\longrightarrow
            \max\{(1-s)b,\lambda(1-t(s))\} &&(s<1).
 \end{aligned}}                                                   \tag{1}
\]
For the first line keep the same origin throughout. In particular the Shannon entropy divided by \(h\) has the displayed limit. The second line includes negative powers.

Indeed the information differs by at most \(\log27\) from the larger of \(\log D_h\) and the ordinary word information. Use the [fixed-origin limit](threshold_paths.md), and the uniform \(O(\log(n+1))\) upper bound on the ordinary information from the deterministic height bound. This also covers subexponential lengths, even bounded ones. For the other line write \(w\) for the ordinary digit word. Then
\[
 M_{h,s}(n)=E_\rho[p(Z)^{s-1}],\qquad
 \max\{D_h^{1-s},S_s(n)\}\le M_{h,s}(n)
       \le 27^{1-s}\{D_h^{1-s}+S_s(n)\}.
\]
These are finite inequalities for every \(n,h\). They use (1) of the marked probability theorem followed by the maximum and sum bounds for the expectation of two nonnegative variables. At order zero, uniformly over both parameters,
\[
       \max(D_h,P_0(n))\le P_h(n)\le27(D_h+P_0(n)).
\]
The order-zero transition is at \(\lambda=b/(1-t(0))\), which may differ from the Shannon transition at \(\chi\).

## 2. Higher orders and the fast growth spectrum

Fix \(s>1\) and let \(T=t(s)>1\). Define
\[
 \begin{aligned}
 U(\lambda)&=\min_{1\le t\le T}
           \{P(t)-s b+(1-t)\lambda\},\\
 g(x)&=\inf_{t\ge1}(P(t)-t x),\\
 B(x,\lambda)&=\frac{\lambda}{x}(x+g(x)-b)
                    -(s-1)b\max(1,\lambda/x).
 \end{aligned}
\]
Let \(\mathcal X\) consist of \(\chi\), the left and right slopes of \(P\) at each \(t>1\), the limiting maximal speed, and any slope attained by an ergodic maximizing distribution as in [the stationary site theorem](law_sites.md).

**Theorem 2.** For all \(s>1\),
\[
 \sup_{x\in\mathcal X}B(x,\lambda)
     \le \liminf_h h^{-1}\log M_{h,s}(n)
     \le \limsup_h h^{-1}\log M_{h,s}(n)\le U(\lambda).            \tag{2}
\]
In particular the limit equals \(U(\lambda)\) except possibly when
\[
       P'_-(t)<\lambda<P'_+(t)
                    \quad\text{for some }1<t<T .
\]
It equals \(U(\lambda)\) also there if the intervening speed \(\lambda\) is in \(\mathcal X\). No differentiability throughout the pressure curve is assumed. In the two outside ranges the answers reduce to
\[
 \begin{array}{ll}
     (1-s)b & \lambda\le\chi,\\
     (1-T)\lambda & \lambda\ge P'_-(T).
 \end{array}
\]

For each \(1\le p\le s\), use the two projections to bound
\[
                 M_{h,s}(n)\le D_h^{p-s}S_p(n).
\]
Put \(p=P(t)/b\). This gives the upper bound in (2). For the lower bound suppose \(\lambda>0\). The [count at a prescribed speed](law_moments.md#2-counting-the-cells) gives at least \(n^{(x+g(x))/x-o(1)}\) ordinary words of length \(n\) with height \((\log n)/x+o(\log n)\). Their total canonical mass is at least \(n^{(x+g(x)-b)/x-o(1)}\). On each of these cylinders the lower bound in the marked probability theorem applies to **every** refinement. Thus \(p(Z)^{s-1}\) is at least \(\exp(-(s-1)b h\max(1,\lambda/x)+o(h))\) there. This proves the lower bound on taking expectations. If \(\lambda=0\), the uniform height bound gives the conclusion directly.

When the minimum in \(U\) occurs at 1, choose \(x=\chi\). For a minimum at \(T\) choose \(x=P'_-(T)\). At an interior minimum one has \(P'_-(t)\le\lambda\le P'_+(t)\). If \(x=\lambda\) is available, then \(g(x)=P(t)-tx\), so substitution gives equality. This proves the stated cases. There are at most countably many disjoint open intervals of exceptional slopes, since \(P\) is convex.

## 3. Exactly what is needed at a possible corner

For a fixed interior minimizer \(t\), including a corner, put \(p=P(t)/b\). Sample ordinary words with weights \(\rho[w]^p/S_p(n)\) and call the resulting law \(\nu_{n,p}\).

**Criterion.** Equality of the limit with \(U(\lambda)\) for this sequence of lengths holds if and only if, for every fixed \(\epsilon>0\),
\[
          \nu_{n,p}\{|H(w)-h|\le\epsilon h\}
                                      =\exp(-o(h)).                 \tag{3}
\]
In particular this asks only about the ordinary height histogram. To prove it divide \(M_{h,s}(n)\) by \(D_h^{p-s}S_p(n)\). Up to constants between \(27^{1-s}\) and 1 the result is
\[
 E_{\nu_{n,p}}\exp\left(-(p-1)(\log D_h-I)_+
                         -(s-p)(I-\log D_h)_+\right),
       \qquad I=-\log\rho[w].
\]
This follows by substituting \(\min(\rho[w],D_h^{-1})\) for \(p(Z)\) under the original expectation. Both coefficients are positive. Outside the band in (3) the integrand is exponentially small. Inside, its logarithm is at least \(-C\epsilon h-O(1)\). Taking \(\epsilon\) arbitrarily small proves both implications. A subexponential lower bound on the band is genuinely required by this argument. Convex interpolation of supporting lines by itself does not give that bound.

At the physical scale \(n\) proportional to \((3/2)^h\), [exact excesses and their limits](marked_scales.md) give information beyond the exponential rates.
