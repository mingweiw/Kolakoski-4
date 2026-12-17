# Exact dimensions for intervals of integration speeds

15 December 2026

An infinite binary list tells us which initial color to use at each successive integration of the digit 2. Take the set of accumulation points of the sequence of normalized log lengths. We determine both dimensions of the set of lists giving any specified interval of accumulation points in a range that includes the typical speeds of two different sampling laws. An interval consisting of a single point is allowed. In particular the result fills the gaps between one-sided derivatives at **all interior corners** of the length pressure between orders zero and one.

We use no assumption that a corner or a nontrivial speed interval actually exists. These results describe sets of integration instructions. The list consisting entirely of 2's, which generates the prefixes of the prescribed word, is an individual path.

## 1. Notation and results

Use the [length tree](tree_dimension.md) from seed 2 with independent fair color law \(P\). Write \(L_n\) for the length after \(n\) integrations. All logarithms are natural. Use
\[
 G_n(t)=E_P L_n^t,\quad
 \Psi(t)=\lim_{n\to\infty}n^{-1}\log G_n(t),\quad
 u=\Psi'_-(0),\quad u_0=\Psi'_+(0),\quad
 w_1=\Psi'_-(1),\quad w=\Psi'_+(1).
\]
The real convex pressure exists by the [composition inequalities](complexity.md). For \(q=3/2\),
\[
 0<\log(4/3)\le u\le u_0\le\log q\le w_1\le w<\log 2,
 \qquad \Psi(0)=0,\quad \Psi(1)=\log q.
\]
The outer bounds follow from absence of triples in long integrations and uniform growth from 2. If two lists have common prefix of length \(j\) and then differ, their distance is \(2^{-j}\) in the bit metric and \(1/L_j\) in the length metric.

For \(u\le x\le w\) define the entropy function
\[
 H(x)=\log 2+\min_{0\le t\le1}\big(\Psi(t)-tx\big).
\]
A minimum is attained at a supporting slope, in the sense \(x\in\partial\Psi(t)=[\Psi'_-(t),\Psi'_+(t)]\). The minimum over all real \(t\) gives the same value. Thus \(H\) is continuous, nonincreasing, with \(H(u)=\log 2\) and \(H(w)=\log 3-w>0\).

Let \(E(a,b)\) be the lists for which the liminf and limsup of \((\log L_n)/n\) are \(a,b\). The entire accumulation set is then \([a,b]\) because the increments of the normalized quantity tend to zero.

**Theorem.** Suppose
\[
       u\le a\le b\le w,\qquad
       [a,b]\cap[u_0,w_1]\ne\varnothing .
\]
Then \(E(a,b)\) is nonempty and its Hausdorff and packing dimensions are
\[
 \boxed{\begin{array}{c|cc}
             &\dim_{\rm H} &\dim_{\rm P}\\ \hline
 {\rm bit}   &H(b)/\log 2&H(a)/\log 2\\
 {\rm length}&H(b)/b&H(a)/a
 \end{array}}.                                                    \tag{1}
\]

The formulas also hold for \(a=b=u\) or \(a=b=w\) by the two [pathwise speed results](fair_speed.md) and the cylinder and counting arguments below. We do not settle the entire spectrum inside a possible open gap \((u,u_0)\) or \((w_1,w)\) for a *single* limiting speed.

For example, if \(u<w\), the set with the full typical range \([u,w]\) has bit packing dimension one, bit Hausdorff dimension \((\log 3-w)/\log 2\), length packing dimension \(\log 2/u\) and length Hausdorff dimension \((\log3-w)/w\). Neither sampling law assigns positive probability to this set.

There is also a local exponential counting formula. For each \(v\in[u_0,w_1]\) and for \(v=u,w\), write \(p_n(\delta)=P\{|n^{-1}\log L_n-v|<\delta\}\). Then
\[
 \lim_{\delta\downarrow0}\liminf_n n^{-1}\log p_n(\delta)
 =\lim_{\delta\downarrow0}\limsup_n n^{-1}\log p_n(\delta)
 =H(v)-\log 2.                                                   \tag{2}
\]

## 2. Conditional moments in the useful direction

For the rest of the proof use
\[
          Y_n=\log(L_{n+1}/2),\qquad r_n=Y_n/n\quad(n\ge1).
\]
The initial value \(Y_0\) is zero. Its increments are in \([0,\log 2]\), and \(Y_n\) differs from \(\log L_n\) by at most \(\log 2\). The length of the next row is known before its orientation is chosen. Thus \(Y_n\) is measurable on the first \(n\) bits. The shift of index ensures **exact** consistency of the size weighting.

Given any prefix of \(j\) colors, for \(0\le p\le1\) we have
\[
 E_P\big[e^{p(Y_{j+k}-Y_j)}\mid\omega_1,\ldots,\omega_j\big]
       \ \ge\ \tfrac12 G_k(p),\qquad
 E_P\big[e^{Y_{j+k}-Y_j}\mid\omega_1,\ldots,\omega_j\big]=q^k.        \tag{3}
\]
Indeed \(e^{Y_{j+k}-Y_j}\) is the average of descendant lengths over letters in the row at stage \(j+1\). At each letter the starting digit is fair by complementation, and all subsequent entering colors are fair by the triangular permutation of phases. The other letters can be dependent. Use concavity on this average and keep the contribution of the seed 2. At \(p=1\) the mean from a fair seed is exactly \(q^k\).

The limit of \(k^{-1}\log G_k(p)\) is uniform on \([0,1]\) by the common Lipschitz bound \(\log 2\). In particular the left side of (3) has logarithm at least \(k\Psi(p)-o(k)\), with a uniform error. At \(p=1\) the conditional density relative to fair continuation is \(e^{Y_{j+k}-Y_j}/q^k\). This is the conditional law of the *same* probability \(Q\) at all block lengths, with density \(e^{Y_n}/q^n\) on \(n\) bits. The [almost sure limits](fair_speed.md) are \(u\) under \(P\) and \(w\) under \(Q\), even after conditioning on any fixed finite prefix since each has positive probability.

## 3. Steering the speed

Choose \(A=(t_a,a)\) and \(B=(t_b,b)\) on the graph \(v\in\partial\Psi(t)\), \(0\le t\le1\), ordered from lower to higher, choosing the same point if \(a=b\). The intervening graph is a compact arc parametrized by \(t+v\). Indeed the interval of one-sided derivatives fills every jump. Both coordinates are nondecreasing, so the inverse parametrization is 1-Lipschitz in the sum distance.

Use successive blocks of \(k=1,2,3,\ldots\) colors with \(j=k(k-1)/2\) previous choices. At a block start let \((t_j,v_j)\) be a target on the arc, chosen using only past choices. Change the arc parameter by at most
\[
                          1/(k\log(k+1))
\]
from block \(k\) to block \(k+1\). This sum diverges. On any interval of depths \([\delta n,n]\) with fixed \(\delta>0\), the possible total change is \(o(1)\), since the indices \(k\) there are within a fixed ratio of \(\sqrt n\).

Here is the rule for a target \(t,v\). Define
\[
 f_{t,v}(x)=\max(t-1,\min(t,x-v)),\qquad
 F_{t,v}(x)=\int_v^x f_{t,v}(s)\,ds .
\]
The function \(F\) is nonnegative and convex with 1-Lipschitz derivative \(f\). We have \(F(x)\le f(x)(x-v)\). Select the next \(k\) bits with probability proportional to
\[
        2^{-k}\exp\{p(Y_{j+k}-Y_j)\},\qquad
        p=t_j-f_{t_j,v_j}(r_j)\in[0,1],
\]
using \(r_0=0\). Denote this probability on infinite paths by \(\beta\). A high speed reduces the tilt and a low speed raises it. The rule uses neither a limiting derivative nor a stochastic independence assumption about neighboring letters.

For a length-\(n\) prefix let \((t,v)\) be the target at the start of its current block, using the new target at an exact block boundary. We claim the bound
\[
 \boxed{\quad
  \log\beta([\omega_1\ldots\omega_n])
   \le -n\big(\log 2+\Psi(t)-t r_n+F_{t,v}(r_n)\big)+o(n).
        \quad}                                                   \tag{4}
\]
The error is uniform over paths and over all the slow schedules above.

To prove this, write \(\Delta Y=Y_{j+k}-Y_j\). By (3) and the supporting inequality \(\Psi(p)\ge\Psi(t_j)+(p-t_j)v_j\), each complete block has log conditional probability at most
\[
     t_j\Delta Y-k(\log2+\Psi(t_j))
       - f_{t_j,v_j}(r_j)(\Delta Y-kv_j)+o(k).
\]
The sum of the errors is \(o(n)\). Replace all targets in this upper bound by the last target \((t,v)\). All functions in the display are uniformly Lipschitz in these coordinates after dividing by \(k\). The first \(\delta n\) steps cost \(O(\delta n+\sqrt n)\) in the replacement, and the rest \(o(n)\). Send \(\delta\) down to zero.

With targets frozen, the derivative bound gives, for \(j>0\),
\[
 \begin{aligned}
 (j+k)F(r_{j+k})-jF(r_j)
 &\le kF(r_j)+f(r_j)(\Delta Y-kr_j)+O(k^2/j)\\
 &\le f(r_j)(\Delta Y-kv)+O(k^2/j).
 \end{aligned}
\]
These errors total \(O(\sqrt n)\). Telescope, absorbing the first block at bounded cost. An unfinished block has conditional probability at most one, and changing the right side of (4) from the preceding endpoint to \(n\) costs \(O(\sqrt n)\). This proves (4).

## 4. Locating all the cluster points

Almost surely every accumulation point \((t,v,r)\) of the target and actual speed satisfies
\[
                     F_{t,v}(r)=0,\qquad r\in\partial\Psi(t).     \tag{5}
\]
In fact, away from this closed set there exists an \(s\in\mathbb R\) such that
\[
                    \Psi(s)-s r<\Psi(t)-t r+F_{t,v}(r).
\]
Use \(s=t\) if \(F\) is positive. The strict inequality holds with some slack on a neighborhood. For all prefixes with triples there, apply (4) and sum using
\(\sum_{|\omega|=n}\exp(sY_n)=\exp(n(\log2+\Psi(s))+o(n))\).
Their total \(\beta\)-probability is exponentially small. A finite subcover suffices on each compact set at positive distance from (5). Borel–Cantelli and a countable exhaustion give (5). The target may vary across the prefixes in this sum.

For \(0<t<1\), (5) forces \(r=v\). At \(t=0\) it permits just \(v\le r\le u_0\), and at \(t=1\) just \(w_1\le r\le v\). By the intersection hypothesis all such \(r\) are in \([a,b]\).

Move the target alternately between \(A\) and \(B\), using the full permitted change or stopping at the endpoint. On the \(m\)-th arrival hold that target until some block start has \(|r_j-v|\le1/m\), then move toward the other endpoint. If \(A=B\) just keep it there. For distinct endpoints each passage takes finitely many blocks, and almost surely no hold lasts forever. Indeed at an interior target this follows from (5). If an infinite hold took place at \(t=0\), (5) and the tolerance would force \(r_j>v\) at all sufficiently late block starts. Then \(p=0\) forever from some finite prefix. The probability of this event with \(r_j\) eventually bounded above \(v\) by the tolerance is zero since fair continuation has speed \(u\le v\). The analogous event at \(t=1\) would use \(p=1\) forever but have speed eventually below \(v\) by the tolerance, impossible under the size law with speed \(w\ge v\). More formally, after any specified finite prefix the procedure can be coupled to the indicated law until its first different choice of tilt. Take the countable union over the prefixes.

This proves \(\beta(E(a,b))=1\). In the constant-target case at an endpoint, the intersection hypothesis forces the permitted interval in (5) to be a singleton. On (5) one has \(\log2+\Psi(t)-tr=H(r)\), so (4) gives, almost surely,
\[
             -n^{-1}\log\beta([\omega_1\ldots\omega_n])
                    \ge H(r_n)-o(1),                             \tag{6}
\]
where the same minimum formula on \([0,1]\) extends \(H\) continuously beyond \([u,w]\) if needed. For the two additional singletons \(u,w\), (6) follows directly from the fair and size densities.

## 5. Dimensions and counts

A depth-\(n\) cylinder has diameter \(2^{-n}\) or \(1/L_n\). By (6) almost every path has lower local dimension at least \(H(b)/\log2\) or \(H(b)/b\). For a direct mass bound, choose any strictly smaller exponent and restrict to a set of positive measure on which all sufficiently deep cylinders obey the required bound by diameter to that exponent, with a common starting depth. Each nonsingleton set is contained in a cylinder with the same diameter by taking the common prefix. There are no atoms on the restricted set. This proves both Hausdorff lower bounds.

For the upper bounds take \(v=b\) and its supporting \(t_b\ge0\). The number of depth-\(n\) prefixes with \(r_n\ge b-\epsilon\) is at most
\[
               \exp\{n(H(b)+t_b\epsilon)+o(n)\}.                  \tag{7}
\]
This follows by summing \(e^{t_b Y_n}\). These cylinders have length diameter at most \(e^{-n(b-\epsilon)}\) since \(L_n\ge e^{Y_n}\). Every path in the set meets such a cylinder infinitely often. Summing the costs for all \(n\) beyond a cutoff, then letting the cutoff rise and \(\epsilon\) decrease, proves the upper Hausdorff bounds.

For packing dimension use the countable-cover characterization by upper box dimensions. Every path eventually satisfies \(r_n\ge a-\epsilon\). Cover by the sets with a common starting depth for that condition. On each set the estimate (7) with \(a\) in place of \(b\) gives the two upper box bounds, since successive scales \(e^{-n(a-\epsilon)}\) have fixed ratio. Send \(\epsilon\downarrow0\).

Conversely in any countable cover some member has positive \(\beta\)-outer mass. Almost every path meets infinitely many depths with \(|r_n-a|\le\epsilon\) and cylinder mass at most \(\exp\{-n(H(a)-2\epsilon)\}\), by (6) and the Lipschitz bound on \(H\). At infinitely many depths the outer mass of the intersection of these favorable cylinders with the chosen member must be at least \(1/n^2\), by countable subadditivity on tails. There are then at least \(\exp\{n(H(a)-2\epsilon)\}/n^2\) distinct cylinders meeting the member. Points in different ones are separated by \(2^{-n}\) in the bit metric and at least \(\tfrac12 e^{-n(a+\epsilon)}\) in the length metric. These scales give the matching lower bounds on the upper box dimension of the member, proving (1).

Finally use (6) with a single limiting speed \(v\). For each fixed small \(\epsilon>0\), at all large depths a set of \(\beta\)-mass at least \(1/2\) satisfies the desired speed tolerance and the cylinder bound \(\exp(-n(H(v)-\epsilon))\). Thus at least \(\tfrac12\exp(n(H(v)-\epsilon))\) prefixes meet the tolerance. The corresponding upper count comes from (7) and the bounded difference between \(Y_n\) and \(\log L_n\). Dividing counts by \(2^n\) proves (2).

[Integer and rational checks](speed_intervals.py) test the conditional identities, supporting estimates and telescoping calculation on short trees. The infinite-path conclusions use the proof above.

[Counting the possible trit sequences](trit_spectrum.md) instead of their color histories changes the dimension function to \((H(v)+v)/\log3\), with the low and high endpoints exchanging roles. See that theorem for the endpoint restrictions on this version.
