# A finite-sum criterion for reversing slow growth

17 December 2026 · Proposed proof for review

Use the two languages and notation of [the ancestor overlap theorem](law_overlap.md). For \(t<0\) and \(n\ge1\) put
\[
       R_n(t)=e^{-nb(t)}\sum_{k_n:\,\mathrm{seed}=2}L_n(k_n)^t .
\]
Each key retains the last color. This is a sequence of finite sums with known exponential rate zero for its logarithmic normalization, meaning \(\log R_n(t)=o(n)\).

**Theorem.** Suppose for some \(t<0\) and \(C<\infty\)
\[
         \limsup_N N^{-1}\#\{n\le N:R_n(t)\le C\}>0.                 \tag{1}
\]
Then for every ergodic maximizing distribution of laws \(\pi\) at \(t\), with \(x=\chi(\pi)\), the entire horizontal barycenter \(\mu=\int e\,d\pi(e)\) satisfies almost surely
\[
 \lim_{k\to\infty}\frac{H(y[0:k])}{\log k}=\frac1x,\qquad
 \lim_{k\to\infty}\frac{-\log\mu[y[0:k]]}{\log k}
                     =1+\frac{b(t)-tx}{x}.                         \tag{2}
\]
The latter number is both the Hausdorff and the packing dimension of the corresponding ordinary level. It applies to both endpoint slopes of a corner at \(t\).

At a strictly negative zero \(t=-d_X\), (1) thus gives a horizontally stationary probability of full Hausdorff dimension \(1+d_X\) carried by a single height level. The [dimension of the whole space](raw_dimension.md) uses no such condition. In particular (1) is a possible way to obtain a stronger measure statement. We do not know this boundedness in positive upper density in general.

## 1. A uniform estimate on the negative log length

Use the cut sample \(\zeta\) with random law labels and \(M_n=L_n/G_n\). Write \(\zeta^2\) for the version conditioned to have a top 2 **within each law**. Its density relative to \(\zeta\) on that event is between \(3/2\) and 3. In particular \(E_{\zeta^2} M_n\le3\). The [cut entropy identity](law_information.md#4-reading-from-a-seed-2-at-a-cut), with \(h_\pm(\pi)+tx=b(t)\), gives
\[
       |t|\left(\log3-E_{\zeta^2}\log M_n\right)
                         \le \log R_n(t)+|t|\log3 .
\]
Since \((\log M_n)_+\le M_n\), this yields
\[
       E_{\zeta^2}(-\log M_n)_+\le 3+\log R_n(t)/|t|.                \tag{3}
\]
For example, Jensen gives the explicit overlap estimate
\[
       E_\zeta\min(1,M_n)\ge \tfrac13 e^{-3}R_n(t)^{-1/|t|}.
\]
More importantly, for every event \(F\) contained in the seed-2 event with \(\zeta(F)=p>0\),
\[
       \int_F\min(1,M_n)\,d\zeta\ \ge\
                  p\exp\left(-\frac{3+\log R_n(t)/|t|}{p}\right).    \tag{4}
\]
Indeed the \(\zeta\) integral of the negative part of the log on \(F\) is no greater than the right side of (3). Apply Jensen on \(F\).

## 2. From positive density to the whole barycenter

Take a subsequence of \(N\)'s on which the fraction in (1) stays above some \(a>0\). Dropping the final term costs at most \(1/N\). With \(A_N=N^{-1}\sum_{n<N}M_n\), concavity of \(v\mapsto\min(1,v)\) and (4) show that
\[
        \liminf\int_F\min(1,A_N)\,d\zeta>0
\]
on this same subsequence for **every** such \(F\). In particular (1) of [the overlap proof](law_overlap.md#2-the-meaning-of-the-test) holds. Take its weak limits on a further subsequence. Integration against each indicator of \(F\) passes to the limit. Thus \(g_1>0\) almost everywhere on the seed-2 event, by applying the assertion to its own zero set there. The invariant probability \(m\) constructed in that proof therefore has strictly positive density on the entire seed-2 event up to null sets.

We have \(j^{-1}\log B_j\to x\) for \(m\)-almost every hierarchy, where \(B_j\) is the length of its enclosing \(j\)-tile. It follows that the assertion holds \(\zeta\)-almost surely on the seed-2 event. **The event of convergence is unchanged by taking one parent.** Indeed the \(j\)-tile at the parent expands by one integration to give the \((j+1)\)-tile at the original mark, changing length by a factor between one and two. Hence the event holds also when some ancestor has seed 2, using nonsingularity of \(P\) at each fixed time. Almost surely such an ancestor exists, since remaining in singletons through \(j\) levels makes the current site a \(j\)-cut, of probability at most \((3/4)^j\).

Consequently the event \(A\) of [the backward estimate](law_overlap.md#3-reading-the-past-from-forward-estimates) has full \(\mu\)-measure. Apply the ordinary word argument there with \(\mu'=\mu\), obtaining (2) and the dimension formula.

## 3. A necessary obstruction if the site conclusions fail

The argument works also with a direct upper bound in (3) on a set of positive upper density. Thus if (2) fails on positive \(\mu\)-measure at any such maximizing law, then
\[
       E_{\zeta^2}(-\log M_n)_+\longrightarrow+\infty
           \quad\text{in natural density},\qquad
       R_n(t)\longrightarrow+\infty\quad\text{in natural density}.
\]
Here for every finite bound the indices below that bound have density zero. The first divergence still has order \(o(n)\) by (3). Mere subexponential control of the sums, which follows from the pressure theorem, would allow both divergences.
