# Entropy at a prescribed height and moments at a prescribed length

17 December 2026 · Proposed proof for review

Use either the classical language or the full smooth language. For the sum of powers of tile lengths write \(P(t)\) for the exponential rate on the log scale, using seed 2 at \(t\le0\) and both seeds at \(t\ge1\). Keep all orientations. Use the slopes \(x\) in the [uniform height theorem](law_uniform.md) for orders \(t\le0\), or in the [stationary site theorem](law_sites.md) for orders \(t\ge1\), including the extremal speeds. Set
\[
    a=\inf_{s\in I}\{P(s)+(1-s)x\},\quad
           I=(-\infty,0]\ \text{or}\ [1,\infty)
\]
in the respective cases. Thus at a finite supporting order \(t\), \(a=P(t)+(1-t)x\).

We compare two partitions. The first uses the address \(U_k\) of a site at depth \(k\). The second reads ordinary letters until the shortest prefix \(V_k\) having trimmed derivative height \(k\). Appending a digit can only append at most one digit to the trimmed derivative, since a final singleton may become a full run or a newly internal run. Iteration shows that height increases by at most one. It tends to infinity since inverse derivatives can at most double length and add two at each step. Thus \(V_k\) exists for \(k\ge1\).

**Theorem 1.** One horizontally stationary probability \(\nu\) for each selected slope gives, for **both** \(Y_k=U_k\) and \(Y_k=V_k\),
\[
                \lim_{k\to\infty} H_p(Y_k)/k=a
                   \qquad(1<p\le\infty).                           \tag{1}
\]
Here \(H_p=(1-p)^{-1}\log\sum_i q_i^p\) for cell probabilities \(q_i\), and \(H_\infty=-\log\max_i q_i\). In particular the uniform bounds for individual words and addresses in the previous theorem have sharp exponential rate. No extra boundedness of normalized pressure sums is required.

**Theorem 2.** For that same probability at a finite supporting order \(t\in I\), and every fixed \(0\le p<\infty\),
\[
 \boxed{\quad
     \sum_{w\in\mathcal L_N} \nu[w]^p\,
               \exp\!\big((pa-P(t))\,H(w)\big)
                                 =N^{\,1-t+o(1)} .\quad}             \tag{2}
\]
At \(p=0\) count every word in the chosen language. In particular this gives the exponent for powers of the canonical probabilities of the words occurring in the classical language, including orders \(P(t)/\log3\) between 0 and \(P(0)/\log3\). Indeed the [canonical cylinder formula](renyi.md) has \(-\log\rho[w]=H(w)\log3+O(1)\).

At \(t=-d_X\), where the word-count exponent is \(1+d_X\), take an endpoint slope \(x\) there. We have \(P(t)=0\) and \(a=(1+d_X)x\). Hence the average, over **distinct** length-\(N\) words, of every fixed positive power of
\[
                        \nu[w] e^{(1+d_X)x H(w)}
\]
has log divided by \(\log N\) tending to zero. A single stationary probability provides these estimates at all word lengths.

## 1. Many sites on the logarithmic scale

Use the probability \(\nu\) of [the uniform theorem](law_uniform.md). For the fast orders apply the same change of weights to the maximizing distribution in [the fast theorem](law_sites.md). Its pointwise site conclusion survives because the new probability is equivalent to the old one. In both cases the bounds (1)–(2) of the uniform theorem hold. In particular
\[
 \nu\{|\log L_k/k-x|<\epsilon\}\ge e^{-o(k)},\qquad
                   \nu\{0\text{ is a }k\text{-cut}\}=e^{-xk+o(k)}.  \tag{3}
\]
Use \(H_N=H(y[0:N])\). For every \(0<\delta<1\),
\[
          \nu\left\{(1-\delta)\frac{\log N}{x}\le H_N
                        \le (1+\delta)\frac{\log N}{x}\right\}
                                      \ge N^{-o(1)}.                \tag{4}
\]
To prove it take \(j=\lfloor(1+\delta)\log N/x\rfloor\). Height greater than \(j\) requires crossing a \(j\)-cut, so has probability at most \(N e^{-jx+o(j)}=N^{-\delta+o(1)}\).

For \(k=\lfloor(1-\delta)\log N/x\rfloor\), if \(H_N\le k\) and \(L_k\le A<N/7\), one of the next six tiles has length at least \(N/7\), by the [seven-tile bound](word_entropy.md#the-window-estimate). At a typical cut each has mean the reciprocal cut intensity. A union bound, Markov's inequality and changing to a physical site at cost at most \(A\) times the cut intensity give
\[
                      \nu\{H_N\le k,\ L_k\le A\}\le42 A/N .
\]
Take \(A=N^{1-\delta/2}\). By (3) the event \(L_k\le A\) has probability at least \(N^{-o(1)}\). Subtracting the two polynomially small errors proves (4), with the strict lower inequality if desired.

## 2. Counting the cells

For each fixed \(s\in I\) let \(Z_j(s)\) denote the finite tile sum defining \(P(s)\). The [two assignments of a raw word](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor) show that for \(j=H(w)-3\) the number of length-\(N\) words of this height is at most
\[
                        C_s N^{1-s} Z_j(s).                         \tag{5}
\]
For \(s\le0\), assign an interior seed-2 tile of length at most \(N\). For \(s\ge1\), assign a tile of length at least \(N/28\). In either case at most \(CN\) words are assigned to a fixed key. The same argument works in the full space.

In (4) let \(\delta\) tend to zero sufficiently slowly, retaining the lower mass bound. At heights \(H_N=(\log N)/x+o(\log N)\), (5) gives at most
\[
                           N^{a/x+o(1)}                             \tag{6}
\]
words. Indeed there are \(O(\log N)\) heights, and we can take the infimum after the upper limit in \(N\). Each of these words has mass at most \(N^{-a/x+o(1)}\) by the uniform theorem. Together these bounds also give a lower bound of \(N^{a/x-o(1)}\) on the number needed for the mass in (4).

For \(V_k\), take \(N=\lceil e^{(x+\epsilon)k}\rceil\) and \(\delta\) so small that (4) ensures \(H_N\ge k\). Each such word specifies its own \(V_k\). Sending \(\epsilon,\delta\) slowly down to zero gives a family of at most \(e^{ak+o(k)}\) cells of \(V_k\) with total mass at least \(e^{-o(k)}\).

For \(U_k\) in the slow case keep the event in (3) with seed 2, as permitted by [the proof of (3) there](law_uniform.md#3-how-much-of-the-cut-estimate-survives-site-sampling). In the fast case use either seed. The number of addresses with the indicated length constraint is at most
\[
                   Z_k(s)\exp\{k((1-s)x+|1-s|\epsilon)\},
\]
by counting the \(L_k\) offsets of each key. Take the infimum in the rate as before. This gives a family of the same size and mass bounds for \(U_k\).

In both partitions each cell has probability at most \(e^{-ak+o(k)}\), using (1) of the uniform theorem and the fact that a shortest prefix of height \(k\) is a whole cylinder. The families just found give the reverse min-entropy bound by averaging. For finite \(p>1\) the sum of powers on a family of size \(M\) and mass \(r\) is at least \(r^p M^{1-p}\), whereas the sum on all cells is at most the maximum probability to power \(p-1\). This proves (1).

## 3. Mixed moments

For the upper bound in (2) use \(\nu[w]\le e^{-aH(w)+o(H(w))}\), uniformly. Both \(H(w)\asymp\log N\) and (5) hold. After fixing the height, the remaining exponential \(e^{-P(t)H(w)}\) cancels the exponential rate of \(Z_{H(w)-3}(t)\), giving at most \(N^{1-t+o(1)}\) in total.

For the lower bound use just the words of (6) with combined mass at least \(N^{-o(1)}\). Among them discard those of probability below \(N^{-a/x-\epsilon}\). Their total mass is at most \(N^{-\epsilon+o(1)}\). Thus at least \(N^{a/x-o(1)}\) words remain by the uniform probability bound. Each remaining summand contributes at least \(N^{-P(t)/x-p\epsilon-o(1)}\). Let \(\epsilon\downarrow0\) and use \((a-P(t))/x=1-t\).

The argument supplies an exponentially sharp family of cells at each height or length separately. It does not require that a typical ordinary site remain in these families for all large heights. In particular (1) at \(p>1\) does not imply equality at Shannon order, and (4) does not settle the [almost sure slow level problem](law_overlap.md).
