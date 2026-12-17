# Eventual choices of color at a noncentral mean

17 December 2026 · Proposed proof for review

For a bilateral smooth row write \(x_i\in\{1,2\}\) for its digits. Let \(\mu\) be a probability invariant under horizontal shift and fixed by the [normalized run derivative](eigenlaws.md). Set \(r=\int x_0\,d\mu\), \(q=3/2\). At a typical site let \(T_j\) be the entire \(j\)-tile containing it, with \(T_0\) the single digit. Write \(m(T)\) for the average digit of a word. Consider
\[
           A_j=E_\mu|m(T_j)-r|,\qquad \sum_{j\ge0} A_j<\infty .     \tag{1}
\]

**Theorem.** For **all** such probabilities with \(r\ne q\), the possible values of \(r\) belong to a single countable set. The set can be specified without knowing any of the probabilities.

* Start from any finite nonempty word on 1 and 2. At each step integrate it as run lengths. For the plus rule take the output with average digit strictly greater than \(q\), for the minus rule the one strictly below \(q\). Stop on a tie. Use the same rule throughout.
* Retain the limiting ratios of successive lengths on infinite trajectories for which they exist. It suffices to keep those for which the absolute differences of the ratios from their limit are summable.

Each candidate coming from (1) has such a trajectory. In fact its starting word can be taken from an integration of a single digit. Under the stronger assumption \(A_j=O(\rho^j)\) for some \(\rho<1\), one can require exponential convergence of the ratios. These are necessary tests. An arbitrary such numerical limit need not produce the law.

A [second result](greedy_components.md) shows that the horizontal ergodic components themselves come from a countable library and are periodic under run differentiation. A [word-count consequence](greedy_counts.md) concerns the number of words needed to account for almost all sites.

## 1. An ordinary block test

One sufficient hypothesis for (1) is
\[
     \sum_{k\ge0} e(2^k)<\infty,\qquad
       e(n)=E_\mu\left|\frac1n\sum_{i=0}^{n-1}x_i-r\right| .        \tag{2}
\]
Indeed
\[
                          A_j\le e(n)+2n r^{-j} .                  \tag{3}
\]
In each tile sum \(x_i-r\) over its sites and replace every summand by the forward \(n\)-term average starting there. The difference of the sums costs at most \(2n\) per tile by the endpoints, even for short tiles. Take the absolute value and charge the absolute averages to their sites. The intensity of \(j\)-cuts is \(r^{-j}\) by successive conditioning. The first term on the right then comes from a typical site and the second from a typical cut. This proves (3). Taking \(n=2^{\lfloor j/4\rfloor}\) suffices since \(r\ge4/3\).

In particular \(e(n)=O(n^{-\delta})\) for any \(\delta>0\) gives \(A_j=O(\rho^j)\). Taking \(n\) of order \(r^{j/(1+\delta)}\) gives \(\rho=r^{-\delta/(1+\delta)}\). These tests average over the starting site. A bound only for prefixes from the origin of a prescribed sequence would require an additional argument.

## 2. One joint law on infinite keys

Sample a typical \(j\)-cut, read its \(j\) derivative rows and reverse the order so that the top is numbered zero. Record the top letter and the entering colors through the \(j\) integrations. These are consistent distributions on prefixes of a single infinite key
\[
                             k=(a,i_1,i_2,\ldots).
\]
In fact from \(j+1\) levels, forget the bottom one by taking run lengths there. Under conditioning on just a run start the result has law \(\mu\), and conditioning further on a \(j\)-cut gives exactly the previous experiment. We can keep all the marked rows as well, by the same consistency. Denote the probability on keys by \(\pi\). Every row at level \(j\), at this mark, has law \(\mu\) conditioned to begin a \(j\)-tile.

Let \(v_j(k)\) be the expansion of \(a\) using the first \(j\) colors, \(L_j=|v_j|\) and \(M_j=L_j/r^j\). The digit sum of \(v_j\) is \(L_{j+1}\). Counting every site in every tile gives
\[
 \begin{split}
  E_\pi M_j&=1,\qquad
  A_j= E_\pi\big[M_j|L_{j+1}/L_j-r|\big],\\
  E_\pi |M_{j+1}-M_j|&=A_j/r .                                   \tag{4}
 \end{split}
\]
No independence of the colors is used here. In particular (1) gives a nonnegative function \(H\) with
\[
    M_j\longrightarrow H\quad\text{almost surely and in }L^1(\pi),
   \qquad E_\pi H=1,\qquad
   \|H-M_j\|_1\le r^{-1}\sum_{t\ge j} A_t .                         \tag{5}
\]
Indeed the sum of the absolute increments is integrable. On the keys with \(H>0\) we have \(L_j\sim H r^j\) and, by (4),
\[
                         \sum_j|L_{j+1}/L_j-r|<\infty              \tag{6}
\]
almost surely.

## 3. A countable set that carries the length

Consider the probability \(\widehat\pi=H\pi\). At \(\widehat\pi\)-almost every key (6) holds. Because \(r\ne q\), the means of \(v_j\) eventually stay strictly on the same side of \(q\) as \(r\). From \(v_{j-1}\) there are two possible words at the next step and their means add to 3. Thus the correct color is uniquely determined by this side. All but a finite initial string of key digits are determined in this way. The resulting set of keys is countable, and common to all these laws if we allow both sides.

Consequently \(\widehat\pi\) is purely atomic. At every atom \(k\) of \(\widehat\pi\), also \(\pi\{k\}>0\), \(H(k)>0\), and
\[
       |L_{j+1}(k)/L_j(k)-r|
            \le \frac{A_j}{\pi\{k\}M_j(k)}
            \le \frac{2 A_j}{\widehat\pi\{k\}}
                   \qquad\text{for all sufficiently large }j .   \tag{7}
\]
This proves the theorem. It is the law \(H\pi\) that is immediately identified as atomic. A branch with zero limiting relative length is invisible to this argument.

For later use put \(B_j=\{(m(v_j)-q)(r-q)\le0\}\), counting a tie as a failure, and
\[
                       b_j=\widehat\pi(B_j).
\]
By (4) and (5),
\[
                 b_j\le |r-q|^{-1}A_j+r^{-1}\sum_{t\ge j}A_t .      \tag{8}
\]
If \(A_j=O(\rho^j)\), then the probability of even one failure at or after \(j\) is \(O(\rho^j)\). Equivalently the number of colors needed before deterministic continuation has an exponential tail under \(\widehat\pi\).

## 4. Which direction is being sampled?

There are two distinct infinite objects here. A fixed physical mark has a succession of ancestors as the height increases. Formula (4) instead holds a **top letter** fixed while adding colors below it. The physical law of one height-\(j\) tile is obtained by giving each such key the weight \(M_j\). The limiting weight \(H\) describes that change of measure on the joint key space. It does not assert that the ancestors at a single physical site eventually coincide with any one list. The distinction is needed in both [the component argument](greedy_components.md) and [the covering argument](greedy_counts.md).
