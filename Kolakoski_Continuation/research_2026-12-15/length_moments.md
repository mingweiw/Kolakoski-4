# A second-moment test along actual cuts

15 December 2026

The [prefix speed argument](speed.md) has a version that uses no digit signs and needs no lower bound on how often individual tile types occur. Its conclusion for the canonical law requires only a sublinear loss of address entropy. There is a separate transfer for the classical word.

## The two finite measurements

Let \(W=221121\ldots\), \(D_N=2\cdot3^N\), and \(S(i)=\sum_{j<i} W_j\). Let \(M\le D_N\) be the last complete \(N\)-tile boundary, as in [the preceding note](speed.md). At each height \(0\le h\le N\) set
\[
 S^h(t_h)=M,\qquad l_{h,i}=S^h(i+1)-S^h(i)\quad(0\le i<t_h).
\]
The \(t_h\) tiles at this height partition the prefix. In particular \(t_0=M\) and \(S(t_h)=t_{h-1}\). Choose a physical site uniformly in the complete prefix.

* **Trit entropy.** Let \(Z_N\) consist of its first \(N\) trits, one for each run position, omitting the initial raw digit. Set \(E_N=N\log3-H(Z_N)\) in natural logarithms. This is a nonnegative relative entropy. One can instead use an upper bound obtained from the full-address counts.
* **Lengths.** Compute
\[
             B_{N,h}=\frac{t_h}{M^2}\sum_{i<t_h}l_{h,i}^2 .
\]
This is one plus the squared coefficient of variation of the lengths at **uniform cuts**. Equivalently it is the second moment at a uniform cut of the ratio of the physical-site probability to the cut probability.

**Theorem.** Suppose that on an unbounded sequence of \(N\),
\[
 E_N=o(N),\qquad
 \#\{1\le h\le N:B_{N,h}\le C\}\ \ge\ \delta N \tag{1}
\]
for some finite \(C\) and positive \(\delta\). Then the canonical law has almost sure ordinary half-density, equivalently \(J=0\) in the notation below.

Under the archive's global tightness hypothesis (G), the entropy hypothesis follows automatically. Thus (G) and the second condition of (1) give ordinary half-density for \(W\) and \(1W\). The same applies with (G) replaced by the [paired upper-tail condition (12)](speed.md), using its height as the top of the tested height range. The result gives no conclusion of horizontal ergodicity. The asymptotic measurements in (1) remain to be established.

For clarity one may compute both quantities from the counts \(c_h(u)\) of pairs of complementary orientations. A pair has common length \(L_u\). Then
\[
 B_{N,h}=\frac{t_h}{M^2}\sum_u c_h(u)L_u^2,\qquad
 E_N=\sum_{u:c_N(u)>0}\frac{c_N(u)L_u}{M}
                \log\frac{3^N c_N(u)}{M}.
\]
Indeed the \(N\) trits specify exactly an orientation pair and offset. For the version at shorter depth use the same formula with that depth throughout, keeping \(M\). Uniform integrability of the corresponding paired densities implies the entropy condition, since their log positive parts are at most \(N\log3\) at depth \(N\). Divide at any fixed density cap, use the upper-tail hypothesis above it and let the cap increase. Alternatively with \(\Gamma_N\) the mean full-address multiplicity in the whole prefix, entropy only increases in the deficit comparison on adjoining the raw digit. Jensen's inequality gives
\[
             E_N\le\log\big(\Gamma_N(D_N/M)^2\big).
\]
In fact the sum of the squared full-address counts on the complete prefix is at most the full sum \(D_N\Gamma_N\). The raw digit and trits are compared to the uniform reference on the \(D_N\) addresses.

## Why trit entropy controls almost every level

Keep \(q=3/2\), \(d\) for the marked run derivative, \(\rho\) for the canonical law and \(m=(x_0/q)\rho\) for its digit tilt. Let \(\eta_h\) be the law at the \(h\)-th ancestor of the sampled physical site. Since the parent word at every level is again \(W\), this is the law at index \(i<t_h\) with probability \(l_{h,i}/M\). Let \(\nu_h\) be the empirical law at a uniform index in this shorter prefix. Thus \(\nu_h\) is the prefix law of length \(t_h\), whereas \(\eta_h\) uses the original physical weights.

At any fixed address depth \(a\), for all but \(o(N)\) heights \(1\le h\le N-a\), the \(a\)-address marginal of \(\eta_h\) approaches that of \(m\), in the sense that the average total variation distance tends to zero. The key is that this holds in **mean of the distances**. The digit at the ancestor is one or two according to whether trit \(h\) indicates a singleton or a double. The next \(a\) trits are the consecutive trits through \(h+a\). The uniform law on these \(a+1\) trits projects to the stated tilted marginal.

Partition such windows by the starting index modulo \(a+1\). In each class the windows are disjoint. By entropy subadditivity the sum of their relative entropies against uniform is at most \(E_N\), allowing the unused trits their full entropy. The mean window deficit therefore tends to zero. Apply Pinsker and Cauchy–Schwarz, then project. This proof is valid for any fixed \(a\), simultaneously along a countable family of tests in the limiting argument.

## The speed viewed from a good height

Call \(h\) good when \(B_{N,h}\le C\). At any such height \(h\ge k\), write \(r_b\) for the number of \((h-k)\)-tiles inside \(h\)-tile \(b\). The list \(r_b\) sums to \(t_{h-k}\). Apply nonnegativity of relative entropy to the probabilities \(p_b=l_{h,b}/M\) and \(r_b/t_{h-k}\). It gives
\[
 \begin{split}
 E_{\eta_{h-k}}\log L_k
 &=\sum_b p_b\log r_b\\
 &\le \log(t_{h-k}/t_h)+\sum_b p_b\log(t_hp_b)\\
 &\le \log(t_{h-k}/t_h)+\log C . \tag{2}
 \end{split}
\]
Here \(L_k\) denotes the length of the containing \(k\)-tile on the ancestor row. The last inequality is Jensen's inequality. Only the ending height \(h\) has to be good for (2).

We recall the canonical input. The distribution \(\sigma\) on horizontal ergodic laws \(y\) has \(g(y)=(1+y[2])/q\), \(\tau=g\sigma\), and \(\chi=\log q+J\) for \(J=\int\log g\,d\tau\ge0\). The component parent \(\partial\) takes \(\sigma\) to \(\tau\), preserving \(\tau\), and is exact. By the [intensity calculation](../background/985.md) and Jensen,
\[
 E_m\log L_k=E_\rho\log L_k\ge
 \int\sum_{j=1}^k \log\big(qg(\partial^j y)\big)\,d\sigma(y)=k\chi .
 \tag{3}
\]
Indeed complementation preserves lengths, giving the first equality. On component \(y\), \(E_y(1/L_k)\) equals the cut intensity \(\prod_{j=1}^k(qg(\partial^j y))^{-1}\), since each entire tile contributes one unit.

Take a stationary limit of the list of prefix laws and good-height indicators in the order \(h=N,N-1,\ldots,0\), as in [the chain proof](speed.md). Forward time now means one expansion. Denote the limiting measures by \(\nu_i^*\) for \(i\in\mathbb Z\), with \(s_i=1+\nu_i^*[2]\). They are stationary horizontal laws since \(t_h\ge M/2^N\to\infty\) uniformly. By the mean trit comparison, for each fixed \(k\), (2) and (3) give at every flagged time \(i\)
\[
             \sum_{j=i}^{i+k-1}\log s_j\ge k\chi-\log C
             \qquad(k\ge1) . \tag{4}
\]
In fact \(L_k\) is read directly from the \(k\)-address. The fraction of indices within \(k\) of an end vanishes. The left expression is continuous in the finite list of empirical digit means and the indicated comparison error tends to zero in probability. We can therefore take all the inequalities simultaneously almost surely.

There is a second consequence at a flagged time. For any function \(u\) on finite marked addresses, Cauchy–Schwarz gives \(|E_{\eta_h}u|^2\le C E_{\nu_h}|u|^2\). Passing to the limit,
\[
                   |E_m u|^2\le C E_{\nu_i^*}|u|^2 . \tag{5}
\]
The finite collars used in \(\nu_h\) have negligible endpoint errors. The marked trits in \(\eta_h\) are the native ones. If necessary use just rational-valued tests to pass to the limit. The marked addresses generate the row almost surely under every measure here. The \(L^2\) representation theorem applied to (5) gives \(m\ll\nu_i^*\), with squared norm of the density at most \(C\).

## Allowing singular pieces in the chain

The entropy hypothesis in (1) need not give absolute continuity of the prefix limits. Write the absolutely continuous part of \(\nu_i^*\) relative to \(\rho\) as \(f_i(y)\,d\rho\), of mass \(c_i=\int f_i\,d\sigma\le1\). It has invariant density. At every flagged time, (5) gives
\[
               f_i>0\quad \sigma\text{-almost surely},\qquad
               \int f_i^{-1}d\sigma\le q^2 C . \tag{6}
\]
This follows by integrating the squared density of \(m\) on the absolutely continuous part and using \(x_0/q\ge1/q\).

The relation \(P f_{i+1}=f_i/(s_i/q)\) from the [speed proof](speed.md) holds **on the absolutely continuous parts**. To see this, the component decomposition of a stationary law splits into its absolutely continuous and singular parts relative to \(\sigma\). This follows by the common measurable component map obtained from empirical cylinder frequencies. A \(\sigma\)-null set of child components has a null set of parents. Indeed given almost every parent, every possible ergodic child has positive conditional probability under \(\sigma\), and the total conditional probability of the null set is zero. This uses the finite one- or two-child classification at run starts. Hence a singular piece stays singular under parent induction. The positive change of weight by cut intensity preserves this assertion. The normalization \(s_i\) still comes from the whole shorter prefix.

Condition the stationary list law on the shift-invariant event that it has at least one flagged time. This event has probability at least \(\delta\) before conditioning. On it \(f_i>0\) almost surely at every time. The zero-set inclusion in the speed proof and stationarity make the measures of the zero sets constant along a list, and (6) makes that constant zero. Equation (4) gives a lower limiting speed at least \(\chi\) along each such list, since a fixed initial shift is immaterial. Stationarity and Fatou give \(E\log s_0\ge\chi\).

The identity (8) of [the speed proof](speed.md) used only positivity, the relation on densities and stationarity. It holds for these unnormalized \(f_i\)'s as well. Thus \(E\log s_0=\chi\) and the equality case yields
\[
           (s_i/q) f_{i+1}(y)=g(y) f_i(\partial y). \tag{7}
\]
For two independent lists the quotient argument using exactness now shows that \(f_i/c_i\) is the **same** probability density \(f\) for all times and almost all lists. Substitution in (7) shows that the scalar \((s_i/q)c_{i+1}/c_i\) is constant, since it equals \(g(y) f(\partial y)/f(y)\). Its log is \(J\). Indeed the log difference of the \(c_i\)'s is bounded by the constant and the bounded \(\log(s_i/q)\), hence has mean zero by the same clipping argument as before. Thus
\[
                         f(y)=e^{-J}g(y) f(\partial y).
\]
Now \(1/f\) is integrable under \(\tau\) by (6), since \(c_i\le1\) and \(g\) is bounded. Conditional on the parent under \(\tau\), the expectation of \(1/g\) is one. Taking reciprocals and integrating gives
\[
        \int 1/f\,d\tau=e^J\int 1/f\,d\tau .
\]
The integral is finite and positive. This proves \(J=0\).

The proof does not transfer canonical half-density to the classical word under a sublinear entropy deficit alone. Under (G) or its paired replacement, every actual prefix limit is absolutely continuous relative to \(\rho\), giving that transfer.

## A weaker moment assumption

The same conclusion holds if, for **each** fixed \(1<p<2\), condition (1) uses a bounded \(p\)-th moment of \(t_h l_{h,i}/M\) at a positive fraction of heights, instead of the second moment. The constants and successful sequences may depend on \(p\), with sublinear entropy loss on each. Indeed in (2) the log bound becomes \((\log C)/(p-1)\) by Jensen, and Hölder in (5) yields integrability of \(f^{1-p}\) under \(\tau\). Equation (7) again gives the normalized density relation. A normalized positive solution, whenever obtained, is unique by exactness. For \(J>0\) the lower-tail calculation in [the speed proof](speed.md) forces divergence of every moment of \(1/f\) of order at least \(1-J/\log((9/8)e^J)<1\). Take \(p\) sufficiently close to two to contradict this.

## Finite measurements

The [complete-prefix table for \(N=31\)](data/moments31.csv) uses \(M=1,235,346,792,498,210\) sites at **all 31 heights**. In it,
\[
   \max_{1\le h\le31} B_{31,h}\le 1.283393838576,\qquad
             E_{31}\le\log(1.499968121910).
\]
The maximum of the length ratios occurs at \(h=25\). The entropy inequality uses the first collision sum in [the direct test](tile_selection.md) and Jensen. The exact raw moments sum \(c_hL^2\), \(c_h^2 L\), \(L^2\), and \(c_h^2L^2\) over complementary pairs, in that order. Here \(c_h=c_h(u)\), \(L=L_u\). The third sum, multiplied by \(2^h/9^h\), is the corresponding second moment at **uniformly distributed types**, with no visits to the fixed word used in its definition.

[The verifier](verify_moments.py) also checks the [small table](data/moments10.csv) by evaluating the iterated prefix sums in the literal word and expanding every possible tile separately. It verifies length-mass bounds and integer identities on both tables. In particular if \(R_h=\sum_u L_u^2\), \(R_0=1\), then \(2R_{h+1}-9R_h\) is the sum of squared discrepancies over the \(h\)-pairs, by the two lengths \((3L\pm d)/2\). The [summary](data/moment_summary.csv) rounds upper bounds upward and inverse-cost lower bounds downward at scale \(10^{12}\). These checks do not decide the asymptotic conditions.
