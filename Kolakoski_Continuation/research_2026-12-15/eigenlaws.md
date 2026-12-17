# Growth rates as means of stationary laws under differentiation

15 December 2026

There are two results. For the full smooth language, both extreme rates in [the variational formula](variational.md) are realized by probabilities satisfying a linear equation for the run derivative. For the **prescribed word** the complete interval of its long-chain speeds is exactly the set of means of such probabilities in a specified closed convex hull. This gives a restriction on possible counterexamples and separates ordinary convergence from convergence of speeds.

## 1. A linear run derivative

Let \(X\) consist of all bilateral smooth rows, and let \(\mathcal M\) be the compact convex set of Borel probabilities on \(X\) invariant under the horizontal shift. Use weak convergence throughout. Write \(\|\nu\|\) for the mass of a positive finite measure and \(\lambda(\nu)=\int x_0\,d\nu\) for the mean digit of a probability. On horizontally invariant measures define
\[
       A\nu(E)=\nu\{x:x_{-1}\ne x_0,\ D_*x\in E\}.
\]
Here \(D_*x\) reads the entire row of run lengths at a run start, taking the run starting at zero as number zero. There is **no normalization** in \(A\). This operator is positive, linear and weakly continuous. A finite window of run lengths requires a finite window of the original row since all runs have length one or two. The output measure is shift invariant by moving from one start to the next. More explicitly, partition starts by the distance 1 or 2 to their successor and translate the pieces. They partition the starts by distance to the predecessor. Counting every site of each such run gives
\[
      \int x_0\,d(A\nu)=\|\nu\|,\qquad
         \tfrac12\|\nu\|\le\|A\nu\|\le\|\nu\|.                      \tag{1}
\]
For a probability we call \(A\nu=\nu/r\) the **eigenmeasure equation** at \(r\). Equation (1) forces \(\lambda(\nu)=r\).

There is a positive right inverse \(B\). Integrate the parent with a fair starting color at run zero. Sum unit masses at all sites of the resulting zeroth run, shifting each site to the mark, and average over the parent and starting color. The summed measure is stationary by cancellation at neighboring runs, since flipping the fair color preserves the joint law with a shifted parent. Thus
\[
     AB\nu=\nu,\qquad BA\nu=\tfrac12(\nu+C\nu),\qquad
     \|B\nu\|=\int x_0\,d\nu,                                      \tag{2}
\]
where \(C\) complements a row. For the middle identity, at a start the two possible lifts of the observed derivative are the original row and its complement. Counting every site of the run and using stationarity proves the formula. The normalized fair lift \(B\nu/\lambda(\nu)\) of a probability always has mean \(q=3/2\). In particular the canonical stationary law \(\rho\), which is invariant under normalized fair lifting, satisfies \(A\rho=\rho/q\). Existence of a central solution also follows by averaging successive normalized fair lifts after the first, where the normalization is always \(q\).

## 2. Extreme eigenmeans of the full smooth language

Let \(l_h,u_h\) be the minimum and maximum lengths from seed 2 at height \(h\), and \(r_-,r_+\) their limiting \(h\)-th roots. For every \(\nu\in\mathcal M\),
\[
                  \frac1{u_h}\le\|A^h\nu\|\le\frac3{l_h}.           \tag{3}
\]
Indeed \(A^h\) reads the top row at starts of \(h\)-tiles with its actual intensity. This follows successively by restricting to the next set of starts. Since the tiles partition the row, integrating their lengths over these starts counts all sites once. The maximum length for either seed is at most \(u_h\) by prefix inclusion. At least one third of the top letters are 2 in the normalized start measure, by shift invariance and absence of triples. This proves both inequalities.

**Theorem 1.** Every eigenmean lies in \([r_-,r_+]\). The minimum \(r_-\), the maximum \(r_+\), and every \(r\) in \([q,r_+]\) occur. The [fair growth theorem](fair_speed.md) extends the interval down to \(\exp(\Psi'_-(0))\).

The first assertion follows from (3) by taking roots. For the two extremes take an allowed law attaining the corresponding speed in (5) of [the variational proof](variational.md). Run its stationary Markov construction on a two-sided time axis and let \(\nu_j\) be the horizontal root law at time \(j\in\mathbb Z\). Then
\[
          A\nu_{j+1}=\nu_j/\lambda_j,\qquad
          \lambda_j=\lambda(\nu_j).                              \tag{4}
\]
For finite words \(v\to I_i v\), the list of run lengths is exactly \(v\) except for endpoint effects when the output is repeated periodically. More precisely on each fixed test cylinder there are \(O(1)\) affected starts, and \(|I_i v|/|v|=\lambda(\nu_v)\). The limiting rows have no boundary effect. This proves (4) for every allowed transition. Equivalently one can compare windows strictly inside the finite words before taking limits.

By (3) and (4), the average of \(\log\lambda_j\) on any \(h\) consecutive times is between \(h^{-1}\log(l_h/3)\) and \(h^{-1}\log u_h\). The forward and backward Birkhoff averages therefore both lie in \([\log r_-,\log r_+]\) almost surely, and their expectations equal the chosen endpoint. Both must equal it almost surely. Fix one such path and write \(r\) for that endpoint.

For any two-sided path satisfying (4) with common forward and backward average \(\log r\), set
\[
       w_0=1,\qquad w_{j+1}=w_j\lambda_j/r .
\]
Then \(\log w_j=o(|j|)\) in both directions. For \(\eta>0\) normalize the finite positive sum
\[
              \sum_{j\in\mathbb Z}e^{-\eta|j|}w_j\nu_j
\]
to a probability \(\xi_\eta\). Shifting the index in (4) gives
\[
       \|A\xi_\eta-\xi_\eta/r\|_{\rm TV}
                                 \le(e^\eta-1)/r,                 \tag{5}
\]
using total variation norm for a signed measure. Indeed successive damping factors have ratio between \(e^{-\eta}\) and \(e^\eta\). By compactness every weak cluster point as \(\eta\downarrow0\) solves the eigenmeasure equation. This proves the endpoint assertions.

For \(q<r<r_+\), use the path for \(r_+\) up to and including time zero. Continue by the normalized fair lift in (2). Equation (4) holds throughout and the future means are all \(q\) after time zero. Now \(w_j\) decays exponentially at both ends, so the undamped sum converges and gives an exact solution upon normalization. Together with the central solution this proves Theorem 1. Whether all rates strictly between \(r_-\) and \(\exp(\Psi'_-(0))\) occur is left open.

By [the bounds on the extreme slopes](variational.md), a complexity exponent strictly above \(\gamma=\log3/\log q\) forces an eigenmean
\[
                       r_-\le 2^{1/d}<q.
\]
A positive canonical excess speed \(J\) forces an eigenmean \(r_+\ge q e^J>q\). In particular absence of **all** noncentral eigenmeans gives \(d=d_0\) and \(J=0\). In that case every seed-2 length lies between \(q^{h-o(h)}\) and \(q^{h+o(h)}\) uniformly, so \(\Psi(t)=t\log q\) for every \(t\).

## 3. The exact interval for the classical word

Let \(W=221121\ldots\), \(S(n)=\sum_{i<n}W_i\) and
\[
    x_0=1,\qquad x_{j+1}=S(x_j).
\]
Here \(x_j\) denotes an integer endpoint, separate from the notation for a digit in (1). The sequence increases strictly and \(x_{j+1}\le2x_j\). Let \(\mathcal C_W\) be the closed convex hull of all weak subsequential limits of empirical row laws of \(W[0:n]\), \(n\to\infty\). The analogous hull restricted to \(n=x_j\) is \(\mathcal C_*\subseteq\mathcal C_W\). Both are compact subsets of \(\mathcal M\). As before one may periodically repeat each finite word, since the boundary errors disappear.

For \(h\ge1\) set
\[
   a_h=\liminf_{n\to\infty}\frac{S^h(n)}n,\qquad
   b_h=\limsup_{n\to\infty}\frac{S^h(n)}n,\qquad
   R_-=\sup_h a_h^{1/h},\qquad R_+=\inf_h b_h^{1/h}.
\]
The ratios at successive lengths multiply, so \(a_h\) is supermultiplicative and \(b_h\) is submultiplicative. Hence the roots converge to \(R_-,R_+\), respectively, and \(R_-\le R_+\).

**Theorem 2.** The two hulls give the same interval of eigenmeans,
\[
 \boxed{\qquad
   \{r:A\nu=\nu/r,\ \nu\in\mathcal C_*\}
    =\{r:A\nu=\nu/r,\ \nu\in\mathcal C_W\}
    =[R_-,R_+]\subseteq[r_-,r_+].
 \qquad}                                                         \tag{6}
\]
Moreover \(R_-\) and \(R_+\) are the limiting infimum and supremum of \((S^h(n)/n)^{1/h}\) over **all** positive starts \(n\) as \(h\to\infty\), even when the starts remain bounded.

**Every eigenmean is in the interval.** For fixed \(h\) let \(t\) be the largest integer with \(S^h(t)\le n\). The starts of complete \(h\)-tiles in \(W[0:n]\) have intensity \(t/n\), and there is at most one final incomplete tile of length at most \(2^h\). Passing to a prefix limit \(\nu\) gives
\[
                   1/b_h\le\|A^h\nu\|\le1/a_h.
\]
This uses only the local recognition of starts at fixed \(h\), hence also holds on the closed convex hull. For an eigenmeasure take \(h\)-th roots and let \(h\) tend to infinity. This proves the required inclusion.

**One orbit suffices.** If \(x_j\le n<x_{j+1}\), monotonicity gives
\[
    \frac12\frac{x_{j+h}}{x_j}
           \le\frac{S^h(n)}n\le2\frac{x_{j+h}}{x_j}.               \tag{7}
\]
In particular replacing all starts by the one orbit changes either extremum at a fixed depth by a factor at most two. Uniformly over all starts, the lower and upper long rates are \(R_-,R_+\). To see the uniformity, fix \(p\) and a tolerance. At all sufficiently large starts the \(p\)-step ratios are between \(a_p-\epsilon\) and \(b_p+\epsilon\). Split any \(h\)-step chain into blocks of length \(p\). Only boundedly many initial steps can fall below the threshold, since \(S(n)\ge n+1\), and fewer than \(p\) final steps remain. Let \(h\to\infty\), then \(\epsilon\downarrow0\) and \(p\to\infty\). The reverse bounds follow from the definitions using arbitrarily large starts.

**Interior means.** Fix \(R_-<r<R_+\). For some \(\delta>0\), arbitrarily long blocks of the single orbit have \(x_{j+h}/x_j\ge r^h e^{\delta h}\) at arbitrarily late starting times. There are also arbitrarily late blocks with the opposite inequality \(x_{j+h}/x_j\le r^h e^{-\delta h}\). In fact both kinds exist for each sufficiently large fixed \(h\), by (7), the definitions and the slack in \(\delta\). Choose a high block starting at \(a\ge h\), and **after it** a low block ending at \(b\). A gap of any size is allowed.

Translate the one-sided word to each site using an arbitrary fixed padding on the left and denote the empirical law at the first \(x_j\) sites by \(\nu_j\). Form the probability
\[
          \xi_h=\frac{\sum_{j=a}^b w_j\nu_j}{\sum_{j=a}^b w_j},
                    \qquad w_j=x_j/r^j .
\]
Both endpoint weights are at most \(e^{-\delta h}\) times the sum, by the first and last blocks. For every fixed cylinder, reading the runs of the longer prefix gives
\[
       A\nu_{j+1}=\frac{x_j}{x_{j+1}}\nu_j+O(1/x_{j+1})             \tag{8}
\]
on that cylinder, with the constant depending on its window. In (8) use the same local start test on padded rows, discarding windows meeting the padding. Its value on the smooth limiting rows is precisely \(A\). Upon multiplying by \(w_{j+1}\), the main term is \(w_j\nu_j/r\). Summing and normalizing leaves \(O(e^{-\delta h}+1/x_a)\) on every fixed cylinder. Every weak limit of these averages belongs to \(\mathcal C_*\), since \(a\to\infty\), and solves \(A\xi=\xi/r\). For membership, any continuous linear test on a tail of the orbit has eventual upper bound equal to its supremum over cluster points, so separation from their closed convex hull is impossible.

By compactness the endpoints follow if \(R_-<R_+\). If they coincide at \(r\), (7) and the uniform rates give \(\log(x_j/r^j)=o(j)\). A forward weight sum could nevertheless converge. Instead take a stationary limit of the empirical **lists** \((\nu_{i+j})_{j\in\mathbb Z}\) from a uniform \(i\) in \(0,\ldots,H-1\), padding the indices below zero arbitrarily. Every coordinate in the limit is an orbit cluster point almost surely. Equation (8) passes to (4), and for every fixed \(p\) the product of the next \(p\) means lies in \([a_p,b_p]\) at every integer time. The common exponential rate in both directions is therefore \(r\). Apply the two-sided construction (5) to a path in this limit. It produces an eigenmeasure in \(\mathcal C_*\). This completes (6).

## 4. What this says about ordinary density

If the ordinary digit mean exists and equals \(r\), then \(S(n)/n\to r\), so \(a_h=b_h=r^h\) at every fixed height. There must be an eigenmeasure at \(r\) even in \(\mathcal C_*\). In particular excluding noncentral eigenmeans in this smaller hull suffices to identify **any existing mean**.

More generally, excluding noncentral eigenmeans in the smaller hull is equivalent to
\[
       \lim_{h\to\infty}\sup_{n\ge1}
        \left|\frac1h\log\frac{S^h(n)}n-\log q\right|=0.             \tag{9}
\]
Equation (9) controls products of successive ratios. It does not by itself give a proof of ordinary convergence of the individual ratios \(S(n)/n\). A discrepancy on a sparse set of scales could be lost when taking log averages. The [test on marked lengths and signs](speed.md) and [direct tests on raw substrings](raw_matches.md) use additional observations on the actual word.

## 5. A consequence of positive overlap with the canonical law

The archive's [analysis of the canonical measure class](../background/942.md) supplies a useful refinement. Assume only that **every** cluster law along \(x_j\) has a nonzero part absolutely continuous with respect to \(\rho\). Then *every* \(r\in[R_-,R_+]\) is the mean of an eigenmeasure equivalent to \(\rho\), including both endpoints. In particular \(R_+\le q e^J\). If \(J=0\) then (9) holds. No ordinary mean assumption is needed in this refinement.

Here are the measure details. Each probability in \(\mathcal C_*\) is a barycenter of orbit cluster laws, by compactness of their set and of the probabilities on it. It cannot be singular to \(\rho\). Otherwise a single \(\rho\)-null set carrying the barycenter would also carry almost every law in the representation. This contradicts the assumed nonzero absolutely continuous part at each cluster law.

The absolutely continuous and singular parts of a horizontal stationary probability are horizontally stationary separately. The operator \(A\) preserves these two classes by run induction, as in the cited archive. For the singular part one can see this on the horizontal ergodic components. A null set of components for the canonical distribution has null parent image because almost surely **every** child on a parent fiber has positive conditional probability, and the parent distribution is equivalent to the original component distribution. The map to parents has at most two children over each parent. Absolute continuity follows directly from \(A\rho=\rho/q\). Consequently the nonzero absolutely continuous part of each eigenmeasure given by (6) also satisfies its linear equation. Normalize it. The positivity and exactness argument of the archive makes the resulting law equivalent to \(\rho\), and its entropy bound gives the claimed upper endpoint. At \(J=0\) the only such law is \(\rho\).

For a sufficient observation entirely on the orbit, let \(p_j\) count the full \(h_j\)-addresses at a uniform site of the prefix \([0,x_j)\), as probabilities. If \(h_j\to\infty\) and
\[
     \liminf_{j\to\infty}
       \sum_z\min\{p_j(z),1/(2\cdot3^{h_j})\}>0,
\]
then every cluster law along \(x_j\) has the required positive overlap. Projection to any fixed shorter address only increases the overlap. Pass to a prefix limit, then increase the fixed depth. The finite addresses generate the entire row almost surely for stationary laws by the boundary estimate in [the speed proof](speed.md). Total variation on the increasing finite partitions tends to total variation on the generated field by martingale convergence. This proves the assertion. Uniform upper-tail tightness of the likelihood ratios is unnecessary for this particular consequence.
