# Testing independent sampling at a split

17 December 2026 · Finite bounds and proposed proof for review

At depth 28 in the [forward string census](stopping_counts.md) the gain from fitting the next binary choice is about \(0.405609889\) nats per site. The expectation for independent sampling is about \(0.405588522\). Despite agreement to four decimal places, the independent model gives probability **less than \(10^{-22852}\)** for a gain as high as the observed one. We give the one-sided calculation below.

This is a comparison with independent samples at the same size. It gives no probability for the Kolakoski word itself, which is deterministic. In particular the canonical probabilities of single words do not imply independence between overlapping starts. The discrepancy in this experiment leaves the limiting frequencies unresolved.

## 1. Observations and scores

Put \(T=2\cdot3^h\). At each of the first \(T\) starts in \(W=221121\ldots\), read the first digit and \(h\) complete ternary choices, giving the word \(C_h\) of the [stopping test](stopping_test.md). There are \(T\) possible words of this type. Each has two continuations to \(V_{h+1}\), according as the next letter at the top agrees with the current one or differs from it. The canonical probabilities are \(1/(3T)\) for each agreeing continuation and \(2/(3T)\) for each differing one.

Within a given word's cell let \(a,b\) count the two outcomes and \(k=a+b\). Define \(f(0)=0,\ f(k)=k\log k\) for \(k>0\), and
\[
 g(a,b)=f(a)+f(b)-f(k)+k\log3-b\log2
       =a\log\frac{3a}{k}+b\log\frac{3b}{2k}.
\]
Zero terms are omitted. We study
\[
         U=T^{-1}\sum f(k),\qquad Z=T^{-1}\sum g(a,b).
\]
The first is the relative entropy of the empirical \(C_h\) distribution from uniform. The second is the reduction in mean log loss when the next binary choice is fitted separately in each cell, starting from reference probabilities \(1/3,2/3\). The relative entropy for \(V_{h+1}\) is \(U+Z\). Both sums are determined exactly by the three [multiplicity histograms](data/stopping_counts.csv). The data weight **sites**, whereas [the normalized phase test](skew_relative.md) uses counts at cuts.

One use of \(U\) in the density problem is that boundedness over all \(h\) would imply the global tightness needed in the stopping test. Indeed \(U\) is the mean of \(\log k\) at a uniform site, and \(k\ge1\) there. The same argument works for \(U+Z\), since \(Z\ge0\). A bound on \(Z\) alone supplies no such control. It is always at most \(\log3\).

## 2. How small is the difference?

In the comparison experiment make \(T\) independent draws with the above canonical probabilities. For each of \(U,Z\), consider the lower tail through the observed value if below the Poisson mean, or the upper tail from that value if above. The signs indicate the directions, and the integer \(l\) gives an upper bound of \(10^{-l}\) for that particular one-sided probability. The scores are rounded only for display.

| \(h\) | \(U\) | Tail | \(l\) | \(Z\) | Tail | \(l\) |
|---:|---:|:---:|---:|---:|:---:|---:|
| 23 | 0.573197944 | − | 5058 | 0.405355511 | − | 11184 |
| 24 | 0.573213673 | − | 12942 | 0.405523295 | − | 2624 |
| 25 | 0.573418174 | + | 249 | 0.405595454 | + | 82 |
| 26 | 0.573404537 | + | 2 | 0.405584924 | − | 65 |
| 27 | 0.573459003 | + | 30849 | 0.405627562 | + | 25430 |
| 28 | 0.573333869 | − | 139332 | 0.405609889 | + | 22852 |

The [full table](data/split_information.csv) begins at height 17, with score 0 for \(U\) and 1 for \(Z\). The bounds are separate. We do not multiply probabilities across heights or scores.

For independent \(A,B\) of Poisson means \(1/3,2/3\), the means of \(f(A+B),g(A,B)\) are respectively
\[
                 0.573402809122620\ldots,\qquad
                 0.405588522340772\ldots .
\]
These differ from the expectations under the fixed number of draws by at most \(2/T,4/T\), respectively. In fact at a typical draw the count of its own cell of probability \(\lambda/T\) is \(1+\operatorname{Bin}(T-1,\lambda/T)\). In the Poisson sum the analogous count after weighting by multiplicity is \(1+\operatorname{Pois}(\lambda)\), by shifting the factorial. Couple each Bernoulli variable of parameter \(p=\lambda/T\) to a Poisson variable of mean \(p\) by taking the indicator of a positive count and adding the missing probability on zero. The mean absolute difference is \(2(p-1+e^{-p})\le p^2\). Supply an extra independent Poisson of mean \(p\). The total price in the expectation of the log of one plus the count is at most \((\lambda^2+\lambda)/T\), since this logarithm is 1-Lipschitz. Apply this to \(\lambda=1\) for \(U\) and to \(1/3,2/3\) with the corresponding weights for \(U+Z\). The tail calculation next conditions on the exact sample size.

## 3. A bound without a normal approximation

Take \(T\) independent copies of the pair \((A,B)\) above. Conditional on a total count of \(T\), their joint distribution is the required multinomial law. Write \(Y=f(A+B)\) or \(g(A,B)\), and \(K=A+B\). We may subtract \(c(K-1)\) before forming the exponential moment since the correction sums to zero on the conditioning event. For a fixed centering \(b_0\) put
\[
 M(\theta)=E\exp\{\theta(Y-c(K-1)-b_0)\}.
\]
Use the sign of \(\theta\) matching the desired direction of the tail from \(y\), the empirical value of \(U\) or \(Z\). Its probability after conditioning is at most
\[
       \exp\left\{1+\tfrac12\log T
                   -T\,[\theta(y-b_0)-(M(\theta)-1)]\right\}.     \tag{1}
\]
Indeed the conditioning event has probability \(e^{-T}T^T/T!\ge e^{-1}/\sqrt T\), since the trapezoidal sum below the integral of \(\log x\) from 1 to \(T\) gives \(\log T!\le T\log T-T+1+\frac12\log T\). Apply the exponential Markov inequality and \(\log M\le M-1\).

The [integer checker](verify_split_information.py) uses \((c,b_0)=(1.05,0.5734)\) for \(U\), \((0.236,0.4056)\) for \(Z\). These choices reduce rounding and the slack in the exponential bound. The table specifies each signed \(\theta\) in units of \(10^{-12}\). They need only have the indicated sign and magnitude at most \(1/100\).

For clarity, every computed bound in (1) uses outward rounding with unit \(10^{-40}\). Logarithms are reduced to the ratio \((1+x)/(1-x)\) with \(0\le x\le1/3\), and evaluated with 50 terms of the series in odd powers. The omitted tail is at most \(2x^{101}/(101(1-x^2))\). Incorporating \(e^{-1}\) from the Poisson probability in each exponential, the absolute arguments for \(K<48\) are below 4. Taylor expansion through degree 64 then has error at most \(81\cdot4^{65}/65!\). Both truncation errors are below one unit.

For \(k\ge48\), \(0\le Y\le k\log k\) and \(|Y-c(k-1)-b_0|\le k\log k\). Its total exponential contribution at \(K=k\) is bounded by
\[
               k^{k/100}/k!\le(e k^{-99/100})^k<12^{-k}.
\]
The sum from 48 is less than one unit. The omitted contribution to the means is bounded by \(2\cdot48^2/48!\), also below one unit. This yields the stated finite bounds by integer comparison with multiples of \(\log10\).
