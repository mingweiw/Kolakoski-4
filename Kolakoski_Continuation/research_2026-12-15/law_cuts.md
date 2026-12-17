# Slow growth at a typical marked cut

17 December 2026 · Proposed proof for review

Consider all entering color histories at a seed 2, or only the closed set whose every finite prefix occurs at a 2 in \(W\). Let \(k_n\) specify the seed and first \(n\) colors. The length \(L_n\) after these \(n\) integrations is independent of the final color, but retain that color. Put
\[
  b(t)=\lim_n\frac1n\log\sum_{k_n} L_n^t\quad(t\le0),\quad
  u=\lim_{t\to-\infty} b(t)/t,\quad
  f(x)=\inf_{t\le0}\{b(t)-tx\}.
\]
Thus \(u>0\) is the minimum possible exponential rate of growth in logarithmic units. Use either distance \(2^{-n}\) or \(1/L_n\) at the longest common prefix of \(n\) colors.

**Theorem.** For either one-sided derivative \(x\) at a finite \(t<0\), the left derivative at 0, and the minimum \(u\), the level
\[
                   A(x)=\{k:\log L_n(k)/n\to x\}
\]
has Hausdorff and packing dimensions \(f(x)/\log2\) in the bit metric and \(f(x)/x\) in the length metric. There is a probability \(\gamma\) attaining both dimensions, with
\[
            \frac{-\log\gamma[k_n]}n\longrightarrow f(x),\qquad
                 \frac{\log L_n}n\longrightarrow x
                    \quad\gamma\text{-almost surely}.               \tag{1}
\]
It is equivalent with bounded density ratios to sampling a typical 2 in a horizontally stationary row carrying an infinite hierarchy of integration colors. The result applies as well to any \(x=\chi(\pi)\) of a \(D\)-ergodic maximizer at an interior negative order.

In particular, at the zero \(b(-d_X)=0\), choose an endpoint slope there, using the left slope at 0 if \(d_X=0\). The resulting marked-cut distribution at that slope has full dimension \(d_X\) in the length metric. Here \(1+d_X\) is the [ordinary word-count exponent](raw_dimension.md). This is a statement about colors at a typical cut. The [horizontal measure theorem for fast levels](law_sites.md) concerns a different sampling of a position inside a word.

## 1. Selecting an actual process

The [law formula](law_pressure.md) gives \(b(t)=\max_\pi\{h_\pm(\pi)+t\chi(\pi)\}\). Choose a \(D\)-ergodic maximizing \(\pi\) of the stated slope, as in [the endpoint argument](law_sites.md#1-selection-of-a-maximizing-distribution). For the minimum choose the greatest \(h_\pm\) among laws of minimum \(\chi\). Compactness and upper semicontinuity give \(h_\pm=f(u)\) by taking \(t\to-\infty\), since \(b(t)-tu\) decreases towards its infimum in this direction. In every case we have \(\chi=x,\ h_\pm=f(x)\).

Use the [cut experiment at a 2](law_information.md#4-reading-from-a-seed-2-at-a-cut) with this \(\pi\), retaining the infinite key. This is \(\gamma\). First consider the same process without specifying the top digit. Generate all marked rows at their common start along just the sampled branch. At any finite horizon, conditional on the row laws, this is precisely the bottom law conditioned on a cut, together with its successive ancestors. The induced shift from one such cut to the next preserves the conditional probability. On the top row with the entering colors attached at every site, this is ordinary shift by one letter. Consistency at finite horizons thus gives a stationary marked top row in the infinite experiment.

Conditioning this stationary law on top digit 2 gives the usual distribution at a typical 2. In \(\gamma\) we instead condition the site **within each root law**, leaving the root law distribution unchanged. The ratio of these two changes of probability is bounded in both directions by 2 since every root law has probability in \([1/3,2/3]\) of digit 2. This proves the sampling assertion, also after projection onto keys.

## 2. The pointwise proof

Write \(I_n=-\log\gamma[k_n]\), \(\ell_n=\log L_n\). By (6) of the [cut identity](law_information.md#4-reading-from-a-seed-2-at-a-cut),
\[
             \liminf I_n/n\ge f(x),\qquad \limsup\ell_n/n\le x .
\]
For each \(t\le0\), compare \(\gamma\) on finite keys with probabilities proportional to \(L_n^t\). The chance of assigning less than \(e^{-n\epsilon}\) times the comparison mass to the sampled key is at most \(e^{-n\epsilon}\). Hence almost surely
\[
                    \limsup_n (I_n+t\ell_n)/n\le b(t)              \tag{2}
\]
simultaneously at all these orders by continuity. The sign of \(t\) and the **upper** bound on \(\ell_n/n\) give \(\limsup I_n/n\le f(x)\).

At a finite maximizing \(t<0\) inequality (2) then forces \(\liminf\ell_n/n\ge x\). At the left slope of 0 use \(\liminf\ell_n/n\ge (b(t)-b(0))/t\) and send \(t\uparrow0\). At the minimum use \((b(t)-f(u))/t\) and send \(t\to-\infty\). This proves (1). As before these assertions give convergence in mean since there are at most \(2^n\) keys at this seed and \(0\le\ell_n\le n\log2\).

For the length metric, along the ray the first depth at which \(L_n\ge M\) has \(n/\log M\to1/x\), since \(L_n\) is nondecreasing and changes by a factor at most two. Its cylinder is precisely the closed ball of radius \(1/M\). Thus (1) gives the stated pointwise dimensions and hence the Hausdorff lower bounds. For the upper bounds restrict to the set on which \(|\log L_n/n-x|\le\epsilon\) at all depths from a fixed one onward. At depth \(n\) this set meets at most
\[
                   \exp\{n(b(t)-tx+|t|\epsilon+o(1))\}
\]
cylinders, by the finite sum at \(t\). Their diameters are at most \(2^{-n}\) and \(e^{-n(x-\epsilon)}\) respectively. Use upper box dimension on each restricted set and countable stability of packing dimension. Let \(\epsilon\) decrease and optimize over \(t\).

## 3. When the seed is also allowed to vary

For a selected \(\pi\) with \(f(x)>0\), the **unconditioned** stationary marked row of §1 has speed \(x\) simultaneously at every site almost surely. Here is why the seed 1 introduces no exception. On all keys, the first inequality of the cut bound still holds without conditioning on seed 2, by exactly the same comparison with the probability \(z\) of a branch in the auxiliary tree. Thus the law has no atom at the infinite all-1 key. The length upper bound in the cut argument also holds using \(E(L/G)=1\).

Almost surely every site either has digit 2 or, following first children in successive expansions, reaches a 2 after finitely many steps. Each such descendant at a fixed finite depth \(j\) has the future speed assertion at seed 2. Indeed the joint law of the row at that depth and all its further entering colors is absolutely continuous with respect to the original stationary marked law. Conditional on the starting row law at that depth it is obtained by imposing a \(j\)-cut on the row. The higher derivative laws are determined by this law, and the future chain and the integration kernels are unchanged conditional on the row and its law. The density is at most \(2^j\) by cut intensity. A countable union over depths suffices. The subtree over that 2 supplies the length lower bound for the original seed. Finally use horizontal stationarity and take the intersection over all sites.

This argument concerns forward growth from a typical top letter. It gives no general conclusion about a physical site sampled with weight proportional to the final length.
