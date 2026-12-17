# The best linear fit fails in logarithmic mean square

17 December 2026 · Proposed proof for review

Let \(V=122112122\ldots\) or \(22112122\ldots\) be either convention for the Kolakoski word. Use
\[
       S(n)=\sum_{i=0}^{n-1}V_i,\quad a(n)=S(n)/n,\quad
       \langle u\rangle_{m,N}=
       \frac{\sum_{n=m}^N u(n)/n}{\sum_{n=m}^N 1/n},
       \qquad 1\le m<N .
\]
The number of twos in the prefix is \(S(n)-n\). Thus fitting that count and fitting \(S\) give the same errors.

**Theorem 1.** Uniformly as \(N/m\to\infty\),
\[
              \boxed{\qquad
             \inf_{r,c\in\mathbb R}
             \langle (S(n)-rn-c)^2\rangle_{m,N}
                              \ \longrightarrow\ \infty .\qquad}    \tag{1}
\]
One can change both parameters with the observed range. In fact the conclusion persists if the intercept is refitted separately on any partition into consecutive intervals whose boundaries carry vanishing logarithmic weight. For example, fit a separate intercept on each dyadic shell, keeping only the slope common to the shells.

There is also a version without a common slope. Fit a line of slope \(a(n)\), the actual mean up to \(n\), to the next \(R\) points, with any intercept. Define
\[
      J_R(n)=\min_{c\in\mathbb R}\frac1R
         \sum_{j=0}^{R-1}\big(S(n+j)-S(n)-a(n)j-c\big)^2 .
\]
**Theorem 2.** For every fixed \(0<\delta<1\),
\[
        \boxed{\qquad \langle J_R(n)\rangle_{m,N}\longrightarrow\infty
        \quad\text{if}\quad N/m\to\infty,\quad R\to\infty,\quad
                       R\le N^{1-\delta} .\qquad}                  \tag{2}
\]
The same statement holds with a common optimally fitted slope in place of \(a(n)\), allowing the intercept to depend on \(n\) as in (2). In particular the window can grow arbitrarily slowly. There is no assertion about a separate freely optimized slope **and** intercept in every short window.

These conclusions concern a mean over prefix lengths. They complement the [maximum-error estimate](best_line.md) and the [quantitative mean-square bound at the fixed slope \(3/2\)](log_spread.md). Neither (1) nor (2) gives a rate. Unbounded mean square does not exclude ordinary half-density, which asks for \(S(n)/n\to3/2\).

## 1. A limit of marked rows and residuals

Write \(x_n\) for the row marked at position \(n\) of \(V\). Pad to the left in any fashion using digits 1 and 2. All limiting rows below have a full smooth hierarchy, since logarithmic sampling gives vanishing mass to any fixed initial portion and both words are fixed by run integration with their respective starting colors. Use \(T\) for the one-site shift.

Suppose that along a sequence of logarithmic samples with \(N/m\to\infty\) we record also a slope \(r_n\) and a real residual \(u_n\), with the following properties.

* The slopes are either constant within each sample or \(r_n=a(n)\). In the constant case they remain bounded.
* The mean squares of the residuals are bounded and the joint law of \((x_n,r_n,u_n)\) has a weak limit invariant under
\[
            (x,r,u)\longmapsto (Tx,r,u+x_0-r).                     \tag{3}
\]

We show this is impossible. We need only the joint limit and its \((x,r)\)-marginal. In particular a residual may be sampled with additional randomness if the limiting marginal on \((x,r)\) stays the same.

Write \(\nu\) for this marginal and \(\lambda\) for its distribution of \(r\). The limiting residual has finite second moment by truncation. Conditional expectation on \((x,r)\) gives a real square-integrable function \(f\) with
\[
                  f(Tx,r)-f(x,r)=x_0-r .
\]
This uses invertibility of the shift on bilateral rows. Disintegrate \(\nu(dx,dr)=\mu_r(dx)\lambda(dr)\). Thus for almost every \(r\) the probability \(\mu_r\) is horizontally invariant and the digit has a square-integrable transfer about \(r\). In particular its mean is \(r\), with \(4/3\le r\le5/3\).

It remains to show that the derivative at run starts preserves **each conditional law**. This requires accounting for the factor \(1/n\) in the sampling. A horizontal invariant limit alone would not suffice.

## 2. Slopes under dilation

Let \(b_j=V_j-r_j\), using the same prescription for slopes beyond the sampled endpoints. For every fixed \(k\), weak convergence of the marked laws, and \(|a(n+i)-a(n)|\le i/n\) for \(i\ge0\), give
\[
 \lim \left\langle\left|\frac1k\sum_{j=0}^{k-1} b_{n+j}\right|
                         \right\rangle_{m,N}
           = \int\left|\frac1k\sum_{j=0}^{k-1}(x_j-r)\right|\,d\nu
           \le \frac{2\|f\|_2}k .                                 \tag{4}
\]
In the constant case one can pass to a subsequence where the fitted slope converges. In both cases \(b_j\) is bounded. Denote the absolute moving average on the left by \(g_k(n)\).

In the constant case
\[
             \left\langle |a(n)-r_n|\right\rangle_{m,N}\ \longrightarrow 0.
                                                                    \tag{5}
\]
Indeed split the prefix average of \(b_j\) into a moving average of its \(k\)-term averages, with error \(O(k/n)\) by the endpoints. After taking absolute values the upper bound is \(n^{-1}\sum_{1\le j\le n} g_k(j)+O(k/n)\). With weights \(1/n\), each \(j\ge m\) gets coefficient \(\sum_{n\ge j} n^{-2}\le 2/j\). All the terms \(j<m\) together contribute only \(O(1)\) before normalization. Apply (4) and then increase \(k\). For the moving slope (5) is automatic.

In the moving case we also need
\[
          \left\langle\max_{n\le l\le2n}|a(l)-a(n)|
                        \right\rangle_{m,N}\ \longrightarrow 0 .   \tag{6}
\]
We have \(a(j+1)-a(j)=b_j/(j+1)\). Replace \(b_j\) by its \(k\)-term forward mean in every partial sum from \(n\) to \(l-1\). The change is \(O(k/n)\) uniformly, by shifting the endpoints and using the monotonicity of \(1/(j+1)\). The remaining absolute value is at most \(n^{-1}\sum_{j=n}^{2n}g_k(j)\). After harmonic weighting each \(j\) gets coefficient \(O(1/j)\), with \(j>N\) contributing \(O(1)\) in total. Again apply (4) and then increase \(k\). In particular
\[
               \langle |r_{S(n)}-r_n|\rangle_{m,N}\to0             \tag{7}
\]
for either choice of slopes, since \(n\le S(n)\le2n\).

## 3. The correct law at the run starts

Let \(C\) be the event of a run start, and let \(\partial x\) be the run-length row read at that start. For a continuous test \(G\) of a row and the slope, first take a test using finitely many row coordinates. The starts in the prescribed word occur exactly at positions \(S(j)\). At such a position the run-length row is \(x_j\), up to the irrelevant padding at the extreme left. Consequently
\[
 \begin{split}
     \int \mathbf1_C(x)G(\partial x,r)\,d\nu
          &=\lim\frac1{\sum_{n=m}^N 1/n}
                      \sum_{j=m}^N \frac{G(x_j,r_{S(j)})}{S(j)}\\
          &=\int \frac{G(x,r)}{r}\,d\nu .
 \end{split}                                                       \tag{8}
\]
For the first equality the condition \(m\le S(j)\le N\) can be replaced by \(m\le j\le N\) at bounded unnormalized cost. Only two multiplicative end ranges of ratio at most two are changed. For the second use (5), (7) and \(1/S(j)=(1/j)/a(j)\). The limits of the slopes lie away from zero, and in the constant case the slopes themselves do also eventually. Uniform approximation extends (8) to all continuous tests.

Use products of tests of \(r\) and of the row, then a countable family of cylinders. Equation (8) gives \(A\mu_r=\mu_r/r\) for almost every \(r\), where \(A\) is the [unnormalized run derivative](eigenlaws.md). Thus \(D\mu_r=\mu_r\). This contradicts [the square-integrable transfer obstruction](square_transfer.md) in each such law.

## 4. Applying the obstruction

If (1) fails, take a sequence with bounded mean square and the proposed common slope \(r\) and intercepts \(c(n)\). Set \(u_n=S(n)-rn-c(n)\). Assume that the set of \(n\) where the intercept changes at the next step has logarithmic probability tending to zero. A constant intercept is included. The fitted slopes remain bounded. Indeed with probability bounded away from zero both \(u_n,u_{n+1}\) are bounded and the intercept does not change. This follows by Markov's inequality and the vanishing total variation change of the weights on moving one site. There \(u_{n+1}-u_n=V_n-r\). Now take a weak limit by tightness. The same shift of the weights and the identity away from intercept changes give (3) for all bounded continuous tests. This is impossible by §3. Separate intercepts on dyadic shells are permitted because the sum of reciprocal boundary positions is bounded.

If (2) fails, one can first restrict to
\[
             n\ge m'=\max(m,\lceil N^{1-\delta/2}\rceil).
\]
The remaining logarithmic fraction is bounded below by a positive constant depending on \(\delta\), its logarithmic length tends to infinity, and \(R/m'\to0\). Use this restricted sample. Choose \(j\) uniformly in \(0,\ldots,R-1\), and record
\[
          (x_{n+j},r_n,S(n+j)-S(n)-r_n j-c(n))
\]
with \(c(n)\) the minimizing intercept. The residuals have bounded second moments. In the constant-slope version the slope stays bounded, since the increments before subtracting \(r_n\) are 1 or 2 and the mean squares are bounded. For either choice the limiting \((x,r)\)-law is unchanged from sampling \(x_n,r_n\). Shifting the harmonic weights by any \(j<R\) changes them by \(o(1)\) in total variation, and the moving slope changes by at most \(R/m'\). Finally advancing \(j\) by one gives (3) apart from two endpoint terms with combined mass at most \(2/R\). A weak limit again contradicts §3, proving both assertions.
