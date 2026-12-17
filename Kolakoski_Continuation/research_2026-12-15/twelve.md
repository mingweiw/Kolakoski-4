# Twelve letters are necessary for an arbitrary morphic presentation

16 December 2026 · Proposed proof for review

**Theorem.** Given the interval estimates of [the fixed-cost search](fixed_cost.md) at \(Q=32000\) for the classical prefixes and \(Q=28000\) for the smooth language, any substitution generating \(W=221121\ldots\) or \(K=1W\) uses **at least twelve letters**. An arbitrary final morphism is allowed, including empty outputs, provided the initial iterates give prefixes growing without bound.

This is a lower bound on the original alphabet even when substitution steps have no prescribed relationship to runs. It is distinct from the much larger [minimum size for a presentation that follows the actual runs](finite_keys.md). The argument does not establish existence of a morphic presentation, and the threshold twelve is not claimed to be optimal.

## 1. Reduction to one or two minimal systems

Suppose there is such a presentation with \(D\le11\) used letters. The [alphabet-size theorem](alphabet_size.md) and its [integer tests](perron.md) give the following information.

* Each cycle of ergodic laws requires at least eight letters. Thus there is just one cycle, of size \(s\), with common speed \(r\), and every law in the cycle contributes to prefix limits.
* Power the given substitution so its nonzero diagonal blocks are primitive. For every law there is a distinct primitive class terminal at the initial growth rate \(\alpha\), of size at least \(d=[\mathbb Q(r^s):\mathbb Q]\). The cylinder field of the law lies in \(\mathbb Q(\alpha)\).
* When \(s=1\) we have \(d\ge8\). When \(s>1\) the initial letter lies outside the \(s\) classes, since it reaches every class. Thus \(s d\le10\). The power tests give \(s d\ge10\) and exclude \((s,d)=(5,2),(10,1)\). This leaves \(s=2,d=5\) and forces \(D=11\). In that case the two classes have exactly five letters each and only the initial letter is outside them.

No chosen class reaches a further growing letter outside itself. In the two-class case there is no room for one. In the one-class case a letter growing at a smaller rate would reach another class terminal at that rate. That class gives an ergodic law of the only cycle, so requires eight further letters by the same field argument. An additional primitive block of the maximal rate likewise requires at least eight letters since its Perron root has degree at least eight. These facts also follow from [the proof for \(D\le15\)](alphabet_size.md#why-a-small-alphabet-forces-linear-complexity).

Consequently [the junction argument](junctions.md) applies to each chosen primitive class, with the uniform gap bound from [the finite-cycle proof](finite_cycles.md). Each law has minimal support. If \(s=2\) the supports are disjoint. Indeed in this case a class is a primitive substitution on its own letters, without outgoing edges. Its output support is uniquely ergodic. For any fixed word, all sufficiently high images have frequencies uniformly close to the limiting one by the class calculation. Splitting long intervals into those images leaves vanishing boundary and join errors. Thus two distinct such laws cannot have the same minimal support.

Use the graph on a chosen support and the notation of [the cycle calculation](cycle_rank.md). Here \(V\) is the eventual image of the action of \(s\) integrations on cycles, \(b=\dim V\), and \(T\) is that action. The spectral radius on \(V\) is \(r^s\) and is a positive eigenvalue. Write \(t=m_1\) for the trace of \(T\) there.

## 2. Three small exclusions

Put
\[
     Q=28000,\quad a=(3/2)^s,\quad u=(3/2+1/(2Q))^s,\qquad
     \delta=u/a-1 .
\]
The weaker of the two precisions suffices in the rest of the proof. In particular \(a(1-\delta)\le r^s\le u\), with the upper inequality strict since a rational noninteger is not an algebraic integer.

The following cases are impossible. Only the middle row uses the parity condition on reversal.

| \(s\) | \(t\) | Extra condition | Excluded \(b\) |
|---:|---:|---|---:|
| 1 | 1 | | \(\le10\) |
| 1 | 2 | \(m_j\) even at odd \(j\) | \(\le11\) |
| 2 | 1 | | \(\le5\) |

Here is an exact verification. For a proposed upper bound \(h\) on \(b\), pad the characteristic polynomial on \(V\) by zero roots to degree \(h\). Call the result \(P(X)=\sum_{j=0}^h p_j X^{h-j}\), with \(p_0=1\). Write \(a=N/H\) in lowest terms. The integer \(k=H^hP(a)\) is odd. From the [trace identity](cycle_rank.md#2-a-trace-identity-with-nonnegative-counts),
\[
 Z(z)=z^hP(1/z)=\prod_{j\ge1}(1-z^j)^{m_j},\qquad
        0\le t_j=\sum_{l\mid j}l m_l\le h u^j,                    \tag{1}
\]
where \(t_j\) is the sum of the \(j\)-th powers of the roots. Thus \(m_1=t\) and the \(m_j\) are nonnegative integers.

For \(0<z<1/u\) with \(zu^2<a\), any \(|\lambda|\le u\) satisfies
\[
        \frac{|a-\lambda|}{|1-z\lambda|}
                    \le\frac{a+u}{1+zu}.
\]
On the boundary circle the squared ratio is decreasing in the real part by the two inequalities on \(z\). Use the maximum modulus principle inside. Apply this to all roots apart from \(r^s\), on which the ratio is at most \((u-a)/(1-zu)\). Consequently for every \(l\ge1\),
\[
 |k|\le B_h \prod_{j\le l}(1-z^j)^{m_j},\qquad
 B_h=\frac{H^h(u-a)}{1-zu}
                \left(\frac{a+u}{1+zu}\right)^{h-1}.               \tag{2}
\]
The infinite product in (1) converges at this \(z\) by the trace bound. Take \(z=4/7\) for \(s=1\), \(z=1/3\) for \(s=2\). In the table order the bounds after just the loop factor are less than \(4.110,5.690,5.597\).

For each odd target \(k\), enumerate \(m_j\) using (1) and (2). Newton's identity gives
\[
             j p_j=-t_j-\sum_{i=1}^{j-1}p_{j-i}t_i .
\]
Increasing \(m_j\) by one decreases \(p_j\) by one. With \(w_i=N^{h-i}H^i\), require \(\sum_{i\le j}w_i p_i\equiv k\bmod H^{j+1}\) for \(j<h\), then solve exactly for the constant coefficient.

For clarity, the two final pruning inequalities in [the verifier](rank_tests.py) use
\[
     D_1=\sum_i (h-i)w_i p_i,\qquad
     D_2=\sum_i(h-i)(h-i-1)w_i |p_i|.
\]
For \(|y|\le\delta\) the second derivative of \(H^hP(a(1+y))\) is bounded in modulus by \(2D_2\) since \((1+\delta)^h<2\). At zero the value and derivative are \(k,D_1\). A zero in the interval and a strictly positive value at its upper end require
\[
              |k|\le\delta |D_1|+\delta^2D_2,\qquad
                         D_1+2\delta D_2>0 .
\]
At the penultimate coefficient \(D_2\) is fixed and \(D_1\) decreases as that count increases. Finally use the [strict disk test](perron.md#2-the-short-power-tests) at radii \(u\) and \(a(1-\delta)\). All roots must lie inside the first and at least one outside or on the second. No candidate survives.

## 3. Deleting a few roots

We will also use the version of (2) for a factor. Let \(s=1\), and suppose deletion of a set \(E\) of roots from \(1,-1,i,-i\), with no repetitions and complex roots in pairs, leaves a polynomial \(P_0\) of degree at most \(h\). Pad \(P_0\) by zeros to degree \(h\). The remaining polynomial is monic integral, and still has the root \(r\). Apply the ratio inequality just to those remaining roots. At \(z=4/7\) this gives
\[
          1\le |2^h P_0(3/2)|
               \le B_h\,\frac{(1-z)^t}
                              {\prod_{\lambda\in E}|1-z\lambda|}.  \tag{3}
\]
In particular when \(t=1\), \(h=8\) and \(+1\) is not deleted, the upper bound is at most \(B_8(1-z)<0.394\). When \(t=2\), \(h=9\) and at least three roots are deleted, the upper bound is at most
\[
                B_9(1-z)^2/((1-z)(1+z^2))<0.959.
\]
Both are contradictions.

## 4. Counting the letters

Suppose \(s=1\). Let \(g\) be the size of the chosen primitive class, \(l\) the number of bounded letters accessible from it, counting letters with empty output if present.

* If \(t=2\), reversal gives the middle row of §2, so \(b\ge12\). If \(l\le1\) then \(b\le g+l\le11\) by part 1 of the junction proposition. Otherwise \(g\le9\), and part 2 gives a deletion of at least three roots leaving at most nine. This contradicts (3).
* If \(t=1\), the initial letter is outside this class. Were it inside, each prefix would recur with bounded gaps in the output by primitivity and the bounded gaps of growing blocks. This would give the initial key \(2^\infty\) in the support, hence \(t=2\). The initial letter grows, so \(g+l\le10\). By the first row of §2, \(b\ge11\). Again \(l\le1\) is impossible. Otherwise \(g\le8\), and part 2 of the junction proposition gives a deletion without \(+1\), excluded by (3).

These are all possibilities at \(s=1\) by [the loop count](cycle_rank.md#3-reversal-and-the-two-possible-loop-counts).

Finally take \(s=2\). A chosen class has \(g=5\) and reaches no bounded letters. Thus \(b\le5\). The last row of §2 excludes \(t=1\). If \(t>1\), [reversal between the two supports](cycle_rank.md#4-a-two-cycle-with-an-extra-loop) gives degree at most five for \(r\). But \(r\) is a weak Perron number in the indicated interval, where the degree is at least eight. This proves the theorem.

## Reproduction

~~~sh
python3 -B rank_tests.py --arithmetic
~~~

This runs all three integer tests, the two bounds in (3) and the independent enumeration of central words. Omitting the flag also checks the smooth-language precision in the summary. Run [the degree tests](perron.py) as well for the first reduction. These small arithmetic checks are separate from the large expansion searches supplying the intervals.
