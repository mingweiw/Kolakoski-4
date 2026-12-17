# Canonical frequencies from sparse blocks with many distinct addresses

15 December 2026

Here is a one-statistic alternative to the [two count tests](../entropy/Half_Depth.md). It uses repeated observations at widely separated heights inside each prefix. The observations can be extremely sparse and chosen separately at every site. The argument works simultaneously for the goal of **all canonical finite word frequencies**. The required asymptotic lower bound remains open.

Let \(D_h=2\cdot3^h\). In any smooth hierarchy, on a block \(B\) of length \(D_h\), count

\[
 c(B)=\frac{\#\{z_h(y):y\in B\}}{D_h}.
\]

Here \(z_h\) is the digit and the first \(h\) ancestral trits. If \(B\) is one of the aligned \(D_h\)-blocks of a prefix of size \(D_N\), write \(B_h(x)\) for the one containing \(x\). A chain at \(x\) consists of heights \(H_1>\cdots>H_t\ge1\) with \(H_j\ge3H_{j+1}\). Say it passes at level \(\delta\) if \(c(B_{H_j}(x))\ge\delta\) for every member. Write \(L_\delta(x)\) for the maximum length of a passing chain with \(H_1\le N\).

**Sufficient observation on the classical word.** For every \(\eta>0\) there exists a fixed \(\delta>0\) such that for every fixed integer \(t\),

\[
 \limsup_{N\to\infty}
    \Pr_{x<D_N}\{L_\delta(x)<t\}\le\eta . \tag{1}
\]

Then the two-start word \(221121\ldots\) has every canonical word frequency. In particular its digit 2 has ordinary frequency \(1/2\). The same is true after restoring the initial 1.

Thus an unbounded number of passes in probability at any fixed \(\delta>0\) suffices. There is no required growth rate of the chain length or upper bound on gaps. A constant proportion of distinct addresses permits the other sites to have arbitrarily high multiplicities. The test uses neither a tightness condition at the very top nor a prescribed list of sampling heights. The earlier [sparse credit estimate](../sparse_credit.md) controls the digit observable on a predetermined lacunary list. The result here uses a qualitative cutoff depending on the observable and tolerance.

## The uniform estimate behind the test

Fix a word \(w\), let \(f_w\) indicate that \(w\) starts at a site, and put

\[
 a(B)=\left||B|^{-1}\sum_{y\in B} f_w(y)-\rho[w]\right|,
\]

reading the actual continuation of the row. For every \(\delta,\epsilon>0\), \(0<\delta\le1\), there exists \(K\) such that for **every** smooth hierarchy, every interval of length \(D_N\) partitioned from its own left endpoint, and every \(t\ge1\),

\[
 \boxed{\quad
 \Pr\{\exists\text{ a chain of }t\text{ heights}\ \ge K
       \text{ at }x\text{ with }c(B)\ge\delta,\ a(B)\ge\epsilon
       \text{ throughout}\}
 \ \le (1-\delta/2)^{t-1} .\quad} \tag{2}
\]

There is no dependence on \(N\) or on the row in the cutoff. It is an existence result. The proof does not supply an effective value of \(K\).

In fact, if \(\rho\) is nonergodic, (2) holds **even with the condition on \(a(B)\) deleted**. In that case the length of a passing chain is uniformly tight on every interval and every hierarchy.

## What a canonical mark sees

Under \(\rho\), an \(h\)-address is uniform among \(D_h\) possibilities. It uniquely specifies the full oriented \(h\)-tile and its offset. At a canonical mark, the supremum over all \(h\ge K\) and all containing intervals \(B\) of size \(D_h\) of

\[
 \mathbf1_{\{c(B)\ge\delta,\ a(B)\ge\epsilon\}}
 \tag{3}
\]

tends to zero almost surely as \(K\to\infty\). This uses the following dichotomy.

* If \(\rho\) is ergodic, the two-sided ergodic theorem gives \(a(B)\to0\) along every such sequence of intervals. Combine the forward and backward averages, with a bounded arm contributing a vanishing proportion.
* Otherwise the ergodic decomposition of \(\rho\) is nonatomic. Indeed its distribution \(\sigma\) is equivalent to the distribution \(\tau\) after weighting the marked law by the digit divided by \(3/2\). On \(\tau\) the component parent map is a factor of the independent ternary shift and hence mixing. To see the factor, the tilted digit has law \((1/3,2/3)\) and can be read off one extra independent trit. Marked differentiation drops that trit. A generic row for a horizontal component differentiates to a generic row for its run parent by counting successive run starts, and weighting the mark preserves this almost sure statement. A mixing probability with an atom is a point mass, since the atom's forward orbit eventually cycles by stationarity and a nonconstant finite cycle contradicts mixing. A single component would give ergodicity. See also [the vertical factor proof](../background/985.md).

In the second case the component \(e\) of almost every mark is singular to \(\rho\). The set of rows generic for \(e\) on a countable cylinder family has \(e\)-mass one and \(\rho\)-mass zero by nonatomicity. Write \(e_l\) for its \(l\)-address law and \(U_l\) for uniform addresses. Then

\[
 \sum_z\min(e_l(z),U_l(z))\ \downarrow\ 0 . \tag{4}
\]

Indeed the increasing address partitions generate the whole row modulo both measures, since the containing tiles exhaust both sides almost surely under \(\rho\) and thus under almost every \(e\). Approximate a separating set by finite address unions under \((e+\rho)/2\), or use bounded martingale convergence for the densities against this common measure.

For fixed \(l\le h\), writing \(p_{B,l}\) for the empirical \(l\)-address distribution,

\[
 c(B)=\sum_z\min(p_{B,h}(z),U_h(z))
       \le\sum_z\min(p_{B,l}(z),U_l(z)). \tag{5}
\]

The inequality is aggregation under truncation. On a single conull set all fixed-depth empirical distributions on intervals containing the mark tend to \(e_l\) as interval size grows. First keep \(l\) fixed in (5), then let it grow in (4). Thus \(c(B)\to0\) in this case, uniformly over containing intervals. This proves the assertion about (3), including the stronger nonergodic version.

## From the canonical statement to one physical block

Call a block active if it passes both conditions in (3), using just the credit condition in the nonergodic variant. Fix any active \(D_H\)-block \(A\). Assign each site in it weight \(1/n(z_H)\), where \(n\) counts occurrences in \(A\). The total weight is \(c(A)|A|\ge\delta |A|\) and every site weight is at most one. For every event readable from the full \(H\)-address, the weighted fraction relative to \(|A|\) is at most its canonical probability, since each address supplies at most unit weight.

Discard sites within \(D_{\lfloor H/3\rfloor}+|w|\) of either end of their containing \(H\)-tile. Their weighted fraction is at most
\(2(D_{\lfloor H/3\rfloor}+|w|)(2/3)^H\), by counting offsets. This tends to zero since \(3^{1/3}<3/2\). For every remaining site, an active block of height \(K\le h\le H/3\) containing the site, if present, can be seen inside the tile, including the continuation needed by \(w\). All \(h\)-addresses inside it are available by expanding that tile. Searching for **any** such interval inside the tile removes any need to recover the original physical grid.

Consequently, on taking \(K\) large enough, all the sites of \(A\) admitting such a smaller active block have combined weight at most \(\delta|A|/2\). This follows from (3) by bounded convergence and the margin estimate, uniformly for \(H\ge3K\). For \(H<3K\) there is no smaller eligible height. Thus **at least a fraction \(\delta/2\)** of the sites of any active block see no eligible smaller active block at all.

## Recursing and transferring to every prefix

Scan heights downward, retaining the largest active height encountered at a site and then the largest active height at most a third of the last retained one, stopping below \(K\). Greedy choice attains the maximum chain length, since replacing an initial choice by a larger one only enlarges the available range below it. Among the sites having a \(j\)-th retained block, these blocks form a disjoint partition. Indeed the grid is nested and all decisions through this height are constant within each such block. In each block at most fraction \(1-\delta/2\) can continue. Iteration proves (2).

Assume (1), fix \(w,\epsilon,\eta\) and choose \(\delta,K\) as above. Dropping heights below \(K\) and above \(N/2\) costs only a bounded number of chain members. If a site has no block with \(a(B)<\epsilon\) in \([K,N/2]\), every passing chain there is active. For every fixed \(t\), the upper limiting fraction of such sites is at most \(\eta+(1-\delta/2)^{t-1}\). Send \(t\) to infinity.

Take maximal aligned blocks with \(a(B)<\epsilon\) in that range. They are disjoint and cover all but upper limiting fraction \(\eta\) of the prefix. For any initial segment of length \(M\in[D_N/3,D_N]\), at most one stopped block is clipped at the right endpoint. Its size is at most \(D_{\lfloor N/2\rfloor}=o(D_N)\). The upper limiting absolute error in the word frequency is at most \(\epsilon+3\eta\). Let both parameters decrease to zero. This works for every fixed word.

## An iterated-limit version using just one height at a time

A sufficient condition for (1) is that for every \(\eta>0\) some \(\delta>0\) satisfy

\[
 \liminf_{h\to\infty}\ \limsup_{N\to\infty}
 \Pr_{x<D_N}\{c(B_h(x))<\delta\}<\eta. \tag{6}
\]

Apply this with \(\eta/4\), choose any \(2t\) qualifying heights separated by factors of three, and use Markov's inequality for the number of failures at these fixed heights as \(N\to\infty\). If fewer than \(t\) pass, more than \(t\) have failed. This proves (1). No uniformity in \(N\) as a function of \(h\) is needed for (6).

There is also a one-sided consequence for **canonical ergodicity alone**. If \(\rho\) is nonergodic, (5) and the ergodic theorem show that at a typical mark under *any* stationary smooth law, \(c(B)\to0\) for all containing intervals of the indicated lengths. Every ergodic law is then singular to \(\rho\). It follows in particular that for each fixed stationary law the expected scores go to zero. This last pointwise statement about laws gives no uniform rate over a sequence of changing laws.
