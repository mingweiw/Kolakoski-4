# How fast does mass grow around a walk endpoint?

17 December 2026 · Proposed proof for review

For any fixed smooth integration column, walk by independent fair choices of \(P(i)=S(i)-1\) and \(S(i)\), where \(S(i)\) is the start of the run made from site \(i\). Let \(\eta\) be **any** limit of laws of endpoint rays as the duration tends to infinity. Allow mixtures of starting columns, initial rows and sites. This includes the laws from the prescribed word \(W\). Use \(T\) for translation one site to the right in the almost surely determined bilateral row.

The [common shift rule](walk_fixed.md) gives positive ratios \(D_j\) such that \(\eta(T^j B)=\int_B D_j\,d\eta\). Set
\[
               G_\pm(r,x)=\sum_{j=0}^r D_{\pm j}(x).
\]
These sums measure the total relative weight of neighboring sites, counting the mark once. Put \(z_-=1.499984389662743\), \(z_+=1.500015600271525\), and use the integer bounds \(L,U\) in the [information theorem](walk_limits.md).

**Theorem 1.** For \(\eta\)-almost every ray \(x\) and both signs,
\[
 \begin{aligned}
    0.9133 < \frac{L}{\log_2 z_+}
       &\le\liminf_{r\to\infty}\frac{\log G_\pm(r,x)}{\log r}\\
       &\le\limsup_{r\to\infty}\frac{\log G_\pm(r,x)}{\log r}
          \le\frac{U}{\log_2 z_-}<0.9149 .                           \tag{1}
 \end{aligned}
\]
The same inequalities hold for the sum over the whole interval \([-r,r]\). We give the measure comparison since conditioning on the part of the hierarchy above a tile could in principle change its relative weights considerably.

## 1. A reference weight for each address

The [shifted address](walk_entrance.md) \(A_n\) consists of the digit and \(n\) nearest greedy trits. Equivalently, specify the top digit and colors of the containing tile \([P^n(p),P^n(p+1))\), and the offset \(O_n\) of the mark in it. For each offset \(o\) in that tile put
\[
                  q_n(o)=2^n\nu[A_n(o)]
\]
using the [six-state probability](walk_law.md) \(\nu\). These weights add to at most \(3/2\) in any one tile by the [key estimate](walk_information.md#3-extreme-probabilities-and-the-cost-of-specifying-a-tile).

From a specified site in a fixed column let \(\pi\) be the distribution after \(n\) steps. Write \(X\) for the sampled endpoint. It lies in at most three possible \(n\)-tiles, and by (4) of the [fixed-column calculation](walk_fixed.md),
\[
           \pi(X)\le 8 q_n(O_n),\qquad
           E_\pi[q_n(O_n)/\pi(X)]\le 9/2 .                          \tag{2}
\]
Apply this after conditioning at the start of the last \(n\) steps of any longer walk. The initial state of that block can be arbitrary. By the information theorem and Markov's inequality, for every \(\epsilon>0\) the probability of
\[
              -n^{-1}\log_2 q_n(O_n)\notin[L-\epsilon,U+\epsilon]
\]
is exponentially small uniformly in the longer walk. This finite address assertion passes to the limit \(\eta\).

## 2. Observing the entire upper tail

Condition under \(\eta\) on the key of the \(n\)-tile and all trits above it. Write \(w_n(o)\) for the resulting probability of offset \(o\). For \(B>0\),
\[
 \begin{aligned}
   \Pr_\eta\{q_n(O_n)>B w_n(O_n)\}&\le 3/(2B),\\
   \Pr_\eta\{w_n(O_n)>B q_n(O_n)\}&\le 24/B .                       \tag{3}
 \end{aligned}
\]
The first bound follows by conditioning and summing \(q_n\). For the second, consider **any** rule selecting offsets of total \(q_n\)-weight at most \(1/B\) in each tile, using its key and finitely many higher trits. Given the start and column of the last \(n\) moves, the rule is fixed within each of the at most three tiles. The first part of (2) gives \(24/B\). Pass to the endpoint law. In particular this holds for the offsets whose conditional weights given that finite information exceed \(B q_n\). As the finite upper tails increase, these conditional weights converge almost surely to \(w_n\) by martingale convergence. A strict inequality in the limit holds eventually, proving (3).

It follows by Borel–Cantelli that the lower and upper rates of \(-\log_2 w_n(O_n)\) per level are in \([L,U]\). More generally these rates agree with the respective rates of \(-\log_2\nu[A_n]-n\), even if a limit fails to exist.

## 3. Passing from tiles to distances

Given the key and upper tail, ratios of the conditional weights within the tile are exactly the horizontal translation ratios. This follows from the [offset substitution proof](walk_entrance.md#4-sufficiency-of-the-horizontal-rule). Thus the sum of ratios from the mark to either tile edge, including the mark, equals the corresponding cumulative probability divided by \(w_n(O_n)\). Given the conditioning data, the probability that either cumulative probability is less than \(\delta\) is at most \(2\delta\), by taking the initial and final sets of offsets in order. These numerators cost \(o(n)\) in the logarithm almost surely.

By the [ordinary tile growth bounds](growth.md), every shifted \(n\)-tile has length at most \(Cz_+^n\), and any six consecutive shifted \(n\)-tiles have total length at least \(c z_-^n\). Indeed
\[
                     S^n(p-3)\le P^n(p)\le S^n(p).
\]
The first upper bound uses at most four ordinary tiles, with a singleton seed dominated by seed 2 in the same colors. For the lower bound the interval contains at least three ordinary tiles, one with seed 2.

Fix \(0<\delta<1\) and put \(m=\lfloor(1-\delta)n\rfloor\). At height \(m\), the greedy ancestor lies in the shifted \((n-m)\)-tile indexing the containing \(n\)-tile. Except with summable probability, there are at least six sites of that tile on each side of this ancestor. In fact, otherwise the actual site visited at that height is within eight places of some tile edge, by separation. For the preceding \(n-m\) moves the chance of landing in the first or last eight sites of any of the at most three reached tiles is bounded by
\[
                  48 F_{n-m+1}/2^{n-m}
\]
using the [Fibonacci path bound](walk_words.md). The assertion about the greedy ancestor uses only finite address data and passes to \(\eta\). Hence each arm of the \(n\)-tile eventually extends at least \(c z_-^m\) sites, by taking the six complete shifted \(m\)-tiles on that side.

For a given large \(r\), an \(n\) with \(C z_+^n\le r\) includes the whole corresponding arm in the sum. Taking the largest such \(n\) gives the lower bound in (1). Taking the least \(n\) with \(c z_-^{\lfloor(1-\delta)n\rfloor}>r\) bounds the sum from above by that arm. Send \(\delta\) to zero through a countable sequence. The two-sided sum is between the larger of the two sums and twice that larger sum. This finishes the proof.

These exponents describe horizontal growth for the sampling probabilities of the boundary walk. Each possible limiting law is singular to ordinary horizontal sampling by the [forward digit test](walk_words.md). The result does not presume a typical starting site for the classical sequence.
