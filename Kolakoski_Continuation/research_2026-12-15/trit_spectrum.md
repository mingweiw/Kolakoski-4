# The dimension of position paths with prescribed growth oscillations

16 December 2026 · Proposed proof for review

Use [the ternary position coding](trit_pressure.md). Each infinite trit list \(\xi\) determines one history of seed and colors. Let \(L_n(\xi)\) count **all** possible positions after \(n\) integrations with that history. Define
\[
 E(a,b)=\left\{\xi:\ \liminf_n \frac{\log L_n(\xi)}n=a,\quad
                       \limsup_n\frac{\log L_n(\xi)}n=b\right\}.
\]
The accumulation set is then \([a,b]\), since consecutive normalized values differ by \(O(1/n)\).

As in [the pressure theorem](trit_pressure.md), put
\[
 P_n(t)=n^{-1}\log\sum_{|z|=n}L_n(z)^t,\quad
 P(t)=\lim_n P_n(t)=\log 2+\Psi(t),\qquad t\ge0 .
\]
Here the sum is over binary histories. Write
\[
 u=\Psi'_-(0),\quad u_0=\Psi'_+(0),\quad
 w_1=\Psi'_-(1),\quad w=\Psi'_+(1).
\]
The negative derivative uses the pressure from seed 2. The fair and size-weighted speeds are \(u,w\), respectively. For \(u\le v\le w\) set
\[
 F(v)=\min_{0\le t\le1}\{P(t)+(1-t)v\}=H(v)+v .
\]
The function \(F\) is continuous and nondecreasing, with \(F(u)=\log2+u\) and \(F(w)=\log3\). The actual values of the four speeds may coincide.

**Theorem.** Suppose \(a\le b\) and both belong to \(\{u,w\}\cup[u_0,w_1]\). In the metric of ternary cylinders,
\[
       \boxed{\quad \dim_{\rm H} E(a,b)=F(a)/\log3,\qquad
                     \dim_{\rm P} E(a,b)=F(b)/\log3 .\quad}           \tag{1}
\]
In particular if \(u<w\), the paths with the **entire typical interval** \([u,w]\) as accumulation set have full packing dimension and Hausdorff dimension \((\log2+u)/\log3\). The corresponding dimensions for the [color histories](speed_intervals.md) have their endpoints in the other order. Formula (1) counts every possible path, even when many paths induce the same colors. It does not address a prescribed endpoint strictly inside a possible gap \((u,u_0)\) or \((w_1,w)\).

## 1. A block identity

Partition the first \(n\) trits into consecutive blocks. For each block \(i\) count its possible positions \(X_i\) by applying the history map to the block alone, and write \(B=\prod_i X_i\). In general \(B\) need not equal \(L=L_n\). For any fixed binary history \(z\) of length \(n\),
\[
                    \sum_{\xi:\pi_n(\xi)=z}1/B(\xi)=1 .             \tag{2}
\]
The sum is over trit prefixes. Given \(z\), start at the root and at each block choose uniformly among the descendants of the currently marked site at the block end. Its local history is determined by \(z\) and the previous trits, by the bit equivalence in [§2](trit_pressure.md#2-entropy-of-the-bits-and-of-the-positions). Every admissible prefix therefore has probability \(1/B\).

For \(0\le t\le1\), on that same fiber,
\[
                       \sum B^{t-1}\le L^t .                        \tag{3}
\]
Moreover the sum restricted to \(\log L-\log B>\epsilon n\) is at most \(L^t e^{-t\epsilon n}\). The sum on \(\log B-\log L>\epsilon n\) is at most \(L^t e^{-(1-t)\epsilon n}\). Indeed the first event has at most \(Le^{-\epsilon n}\) words by (2), and the second has total \(1/B\) mass at most \(e^{-\epsilon n}\). Use Hölder on the count and the mass. These estimates control the error in treating local counts as if they multiplied.

For the dimension upper bounds, the number of trit prefixes with \(n^{-1}\log L_n\le y\) is at most
\[
                         e^{n[P_n(t)+(1-t)y]} .
\]
Use \(y=a+\epsilon\) and sum Hausdorff costs over all sufficiently large depths, since the event occurs infinitely often. For packing use \(y=b+\epsilon\) and take the countable union over depths beyond which the event holds always. Upper box dimension on each of these sets gives the required packing bound. Optimize and send \(\epsilon\downarrow0\).

## 2. Producing blocks with given local speeds

The compact nondecreasing curve
\[
 {\cal C}=\{(t,v):0\le t\le1,\ u_0\le v\le w_1,\ 
                        P(p)\ge P(t)+(p-t)v\quad(0\le p\le1)\}
\]
has one endpoint \((0,u_0)\) and the other \((1,w_1)\). Its vertical segments are included. It is parametrized by \(t+v\). Indeed for each real \(s\) between the endpoint sums minimize the strictly convex \(P(t)+(t-s)^2/2\) on \([0,1]\). The unique minimizer gives \((t,s-t)\) on the curve. Both coordinates are nondecreasing and 1-Lipschitz in \(s\).

For every target \((t,v)\in{\cal C}\), an independent block of \(i\) trits can be drawn from the distribution
\[
        b_{i,p}(\xi)=e^{-iP_i(p)}X_i(\xi)^{p-1}
\]
with \(0\le p\le1\) chosen so that
\[
                    |p-t|+|P'_i(p)-v|=o(1)                         \tag{4}
\]
uniformly on \({\cal C}\). Here \(P'_i(p)=E_{b_{i,p}}\log X_i/i\). For a fixed point of the curve take any small interval about \(t\) with endpoints in \([0,1]\), including the boundary itself if \(t=0\) or 1. By convexity and convergence of the pressures, the derivatives at its ends asymptotically straddle \(v\), allowing vanishing errors. At 0 and 1 use \(P'_i(0)\to u,\ P'_i(1)\to w\) by the two almost sure speed theorems and bounded convergence. Continuity of the finite derivative gives approximation inside the interval. The distance to the graph of \(P_i'\) is 1-Lipschitz in the point, so compactness gives the uniform assertion. All \(P_i\) converge uniformly on \([0,1]\) by the common Lipschitz bound \(\log2\).

Use successive block lengths \(i=1,2,\ldots\) and \(n_j=j(j+1)/2\). Allow the target to depend on earlier blocks. Consecutive target parameters \(t+v\) will differ by at most
\[
                            1/(i\log(i+2)).
\]
In particular the difference between the targets at \(j\) and any \(i\in[\delta j,j]\) tends uniformly to zero for each fixed \(\delta>0\). Within each block use a fixed choice in (4), except for two permitted endpoint rules. At \((0,u_0)\) we may use \(p=0\) if \(a=u\), and at \((1,w_1)\) we may use \(p=1\) if \(b=w\). These are special holds, specified in §4. The ordinary rule always means (4).

## 3. Comparing local growth, true growth and information

Let \(\beta\) denote the resulting probability on trits. At \(n=n_j\) write \(t=t_j\) for the last target parameter in the first coordinate and let \(B=B_n\) be the product in (2). Uniformly over prefixes in this procedure,
\[
         \log\beta([\xi]_n)=-nP_n(t)+(t-1)\log B+o(n).              \tag{5}
\]
Indeed each actual exponent \(p_i\) differs from \(t_i\) by \(o(1)\), also on special holds. The first \(\delta j\) blocks have total length \(O(\delta^2 n)\). On the rest replace the exponents by \(t\) and the pressures by \(P_n\) using the uniform bounds of §2. Take \(\delta\) arbitrarily small.

At these endpoints put \(r_n=n^{-1}\log L_n\) and \(d_n=n^{-1}\log B_n\). Almost surely, for every accumulation triple \((t,r,d)\) of \((t_j,r_n,d_n)\),
\[
 \begin{array}{c|c|c}
  &\text{possible }r&\text{comparison}\\ \hline
   t=0 &[u,u_0]&d\le r\\
   0<t<1 &[P'_-(t),P'_+(t)]&d=r\\
   t=1 &[w_1,w]&r\le d .
 \end{array}                                                       \tag{6}
\]

To see this, group prefixes according to \(t\) rounded to a mesh of \(1/n\), at bounded multiplicative cost in (5). On each group, the two restricted estimates after (3) exclude the indicated deviations of \(r_n-d_n\) with exponentially small probability whenever the multiplier \(t\) or \(1-t\) stays bounded below. For the speed itself, for a fixed \(p\) near \([0,1]\), (3) gives the upper expectation on this group
\[
       E_\beta\big[{\bf1}_{\rm group} e^{(p-t)n r_n}\big]
                       \le \exp\{n(P_n(p)-P_n(t))+o(n)\}.
\]
For a small negative \(p\) we use the same definition of \(P_n(p)\) by the finite sum. Its limit is \(\log2+\Psi(p)\) in a neighborhood of zero. Indeed delaying the first 2 by \(l\) steps has probability \(2^{-l-1}\) and the exponential rate of the resulting convolution for the moments is \(\max(-\log2,\Psi(p))\), as in [the fair speed proof](fair_speed.md). The seed-2 pressure is continuous at 0.

Take rational \(p\)'s in this enlarged interval, apply Markov's inequality with an arbitrary positive slack, sum over the mesh and then over \(j\). Borel–Cantelli and continuity give \((p-t)r\le P(p)-P(t)\) at every accumulation triple. This proves the interval bounds in (6). Only \(t\) in \([0,1]\) enters the fiber inequality, even when the comparison parameter \(p\) is outside it.

We also have almost surely
\[
               d_{n_j}=\frac1{n_j}\sum_{i\le j}i P'_i(p_i)+o(1).
                                                                    \tag{7}
\]
The centered log block sizes are martingale differences with ranges of length at most \(i\log2\), since the rule is chosen before drawing each block. The exponential bound at deviation \(\epsilon n_j\) is \(2e^{-c_\epsilon j}\). By the slow variation, for every subsequence on which \((t_j,v_j)\to(t,v)\), (7) gives \(d=v\) at a cluster point except possibly at 0 when \(a=u\), and at 1 when \(b=w\). In these cases \(d\in[u,u_0]\) and \(d\in[w_1,w]\) respectively. This uses the specified exceptions in §2 and \(P'_i(0)\to u,\ P'_i(1)\to w\). Without special holds near the relevant end the ordinary conclusion \(d=v\) applies there too.

## 4. Moving between the targets

First take both endpoints inside \([u_0,w_1]\), or a mixture of these endpoints and \(u,w\) with \(a<b\). Choose points on \({\cal C}\) in order with second coordinates
\[
                    \max(a,u_0),\qquad \min(b,w_1).
\]
When \(a=u\) choose \((0,u_0)\) at the lower end. When \(b=w\) choose \((1,w_1)\) at the upper end. For a single ordinary target one may just use that target forever, without special holds. If \(u=w\), uniform trits already give the only assertion.

For distinct endpoints move alternately along the curve between the chosen points, taking the maximum allowed step toward the next point or stopping there. The sum of the allowed steps diverges. At each arrival, say number \(l\), keep the target fixed for at least one block and until the following stopping criterion holds at a block end.

* At an ordinary endpoint \(x\), use (4) and require both \(r_n\) and \(d_n\) within \(1/l\) of \(x\). Were this hold permanent, (7) and (6) would force both rates to tend to \(x\), including the boundary cases \(u_0,w_1\).
* At a designated special endpoint \(u\) or \(w\), use \(p=0\) or \(p=1\) respectively and require \(r_n\) within \(1/l\) of that endpoint. With \(p=0\) the local history bits of each block are fresh fair bits, by (5) of [the pressure proof](trit_pressure.md#3-proof-of-1). The permutation at the current marked site makes the corresponding global continuation fair too. With \(p=1\) all further trits are uniform. Either continuation from any given prefix gives its announced speed almost surely. In the fair case a specified initial history has positive probability under the fair law. In the uniform case use the positive probability of the specified trit prefix. Couple to that continuation until the hold ends.

There are countably many possible starting prefixes for any hold. Thus almost surely every hold ends, even if the two points on the curve coincide. By (6) and (7) there are no cluster speeds outside \([a,b]\), and the stops realize both endpoints. Between block ends only \(O(\sqrt n)\) new trits are added and lengths increase by at most a factor 2 per step. This proves \(\beta(E(a,b))=1\).

At an ordinary accumulation point with \(d=r=v\), equation (5) gives the information rate \(P(t)+(1-t)v=F(v)\). In the exceptional case \(t=0\) the rate is \(\log2+d\in[F(u),F(u_0)]\). When \(t=1\) it is \(\log3=F(w_1)=F(w)\). At stops realizing the lower special endpoint \(u\) we must have \(d=u\) by \(u\le d\le r\). At the upper special endpoint \(w\) the rate is \(\log3\). Consequently the lower and upper information rates are exactly \(F(a),F(b)\). Monotonicity of cylinder information and the ratio of successive block endpoints tending to one give the same limits over all depths.

For a single target \(u\) use \(p=0\) throughout. Then the global bits are fair, (7) gives \(d\to u\), and (5) gives information rate \(F(u)\). For \(w\) use uniform trits throughout. This also covers the two singleton cases possibly outside \([u_0,w_1]\).

The lower information rate gives the Hausdorff lower bound by restriction to a positive-mass set with uniform upper cylinder masses. The upper information rate gives the packing lower bound. Indeed on any positive-mass Borel set, cylinders of mass at most \(e^{-n(F(b)-\epsilon)}\) capture at least \(n^{-2}\) mass of that set for infinitely many \(n\), by Borel–Cantelli. This forces the corresponding upper box bound from below on that set. In a countable cover one may take closures without changing the upper box dimensions, and one member has positive mass. This proves (1) by the countable-cover characterization of packing dimension.

The [finite test](verify_trit_pressure.py) sums the probabilities in (2) for every partition at short lengths and checks (3) and both of its restrictions. The sampling and dimension arguments above are asymptotic.
