# Infinite color lists, exact dimensions and exceptional growth

15 December 2026

Use the forward binary tree of **literal integrations starting with 2**. For an infinite color list \(\omega\), let \(L_n(\omega)\) be the length after using its first \(n\) colors. Write \([v]\) for the color cylinder with finite prefix \(v\) and \(L(v)\) for the corresponding length. Put
\[
      G_n(t)=2^{-n}\sum_{|v|=n}L(v)^t,\quad
      \Psi(t)=\lim_n n^{-1}\log G_n(t),\quad \Psi(-d)=-\log2 .
\]
The [full smooth language](complexity.md) has complexity \(P(n)=n^{1+d+o(1)}\). Here is an interpretation of \(d\) in terms of **arbitrary covers**, even if different branches are inspected to very different depths.

For unequal lists let \(v\) be their longest common prefix. Give the boundary the distance \(1/L(v)\), with \(L(\varnothing)=1\). This is an ultrametric since lengths never decrease and tend to infinity uniformly. We call it the length metric. The usual bit metric is \(2^{-|v|}\). These are metrics on integration instructions. We make no identification with the ordinary prefix metric on raw smooth words.

**Theorem 1.** In the length metric the Hausdorff dimension of the whole boundary is \(d\), with strictly positive \(d\)-dimensional Hausdorff measure. In fact there is a probability \(\beta\) and a fixed \(C\) such that
\[
                         \beta([v])\le C L(v)^{-d} .               \tag{1}
\]
This applies to every prefix at once. An analogous assertion holds for each strong bispecial tree from \(12\) or \(21\), with lengths of the padded words.

**Theorem 2.** Write \(E_v=\{\omega:\log L_n(\omega)/n\to v\}\), using \(v\) as a speed in this notation. Whenever \(\Psi\) is differentiable at \(t\) and \(v=\Psi'(t)\),
\[
 \boxed{\begin{aligned}
  \dim_{\rm bit} E_v&=\frac{\log2+\Psi(t)-tv}{\log2},\\
  \dim_{\rm length} E_v&=\frac{\log2+\Psi(t)-tv}{v}.
 \end{aligned}}                                                   \tag{2}
\]
This also holds at \(t=0\) with \(v=u=\Psi'_-(0)\), and at \(t=1\) with \(v=w=\Psi'_+(1)\), allowing corners at those two orders. For example the fair paths of rate \(u\) have length dimension \(\log2/u\). The size-weighted paths of rate \(w\) have length dimension \((\log3-w)/w\). The latter identity uses \(\Psi(1)=\log(3/2)\). All speeds here are logarithmic. No assumption about existence of a nontrivial range of speeds is needed.

## A single probability on infinite paths for each order

We prove the upper mass bound
\[
 \log \beta_t([v])\le t\log L(v)-n(\log2+\Psi(t))+o(n),
                        \quad |v|=n ,                             \tag{3}
\]
uniformly over prefixes, interpreting a zero mass as log mass \(-\infty\). The \(o(n)\) can be replaced by a constant for \(t\le0\) or \(t\ge1\).

**Exterior orders.** For \(t<0\) or \(t>1\) use [the composition estimate](complexity.md), conditional on the initial word,
\[
  E_{\rm fair}(L_{j+k}^t\mid \omega_1,\ldots,\omega_j)
                   \le C_t L_j^t G_k(t)\qquad(j\ge3).               \tag{4}
\]
Set \(a_n=G_n(t)e^{-n\Psi(t)}\). There is a fixed \(D_t\) and a sequence \(N\to\infty\) for which
\[
                   a_k\le D_t a_N\qquad(0\le k\le N).
\]
Indeed \(a_n\) is bounded below away from zero. For each fixed \(n\ge3\), iterate (4) at multiples of \(n\), obtaining \(1\le C_t a_n\) by taking roots. If the sequence is bounded above use every \(N\), otherwise take record heights.

At height \(N\) give each list probability \(L_N^t/(2^N G_N(t))\) and continue by fair colors. For a prefix \(v\) of length \(3\le n\le N\), (4) gives
\[
 \Pr([v])\le C_t 2^{-n} L(v)^t G_{N-n}(t)/G_N(t)
         \le C_t D_t L(v)^t e^{-n(\log2+\Psi(t))}.
\]
Pass to a weakly convergent subsequence of these probabilities. Cylinders are clopen, so the estimate holds at every fixed \(n\) in the limit. The first two heights require only an enlarged constant. At order zero take fair colors and at order one use the size-weighted law of [the two pathwise speed theorems](fair_speed.md), under which a cylinder of length \(n\ge1\) has mass \(L(v)/(2^n\cdot2q^{n-1})\), \(q=3/2\).

For the strong bispecial tree, (4) at negative orders holds for the padded outputs with the same literal \(G_k(t)\), by keeping the descendants of the 2's. The padded moment is at least \(G_N(t)\) times a fixed positive constant by the two length comparisons in [the complexity proof](complexity.md), using that the two initial words have the same length law. Thus the same record sequence gives (1) there too.

**Interior orders.** For \(0<t<1\) the composition estimate goes the other way. We exploit it when normalizing a conditional law. Begin with three fair choices. Take successive blocks of lengths \(1,2,3,\ldots\). At the beginning of a block of length \(k\), at depth \(j\), give its \(2^k\) choices probabilities proportional to \((L_{j+k}/L_j)^t\). Conditionally on the existing prefix the mean of this power with fair continuation is at least \(5^{-t}G_k(t)\). Indeed at least one fifth of the input letters are 2's, each receives uniform phases, and concavity gives the bound on their sum. Thus a specified block has conditional probability at most
\[
     5^t 2^{-k}(L_{j+k}/L_j)^t/G_k(t).
\]
Multiplying at block endpoints telescopes the powers of the lengths. The accumulated normalization error is \(o(n)\), since the number of blocks is \(O(\sqrt n)\) and \(\log G_k(t)=k\Psi(t)+o(k)\). Inside a block, bound the mass by that at the preceding endpoint. Its distance in steps is \(O(\sqrt n)\), and each log length increment is bounded by \(\log2\). This proves (3). A reversal of the exterior-order argument alone would have given the opposite inequality.

## Dimension calculations

At \(t=-d\), (3) with its constant error gives (1). A cylinder has diameter \(1/L(v)\) in the length metric. Every nonsingleton set lies in a cylinder of the same diameter, by taking its common prefix. Singletons have zero \(\beta\)-mass by uniform growth. Thus every countable cover costs at least \(1/C\) in dimension \(d\). On the other hand covering at height \(n\) in any dimension \(s>d\) costs \(2^nG_n(-s)\), exponentially small. The same reasoning uses the padded length comparison for the strong trees. This proves Theorem 1.

At a differentiability point, (3) gives exponential concentration under \(\beta_t\). For example the upper tail beyond \(v+\delta\) at height \(n\) has probability at most
\[
 \exp\{n(\Psi(t+c)-\Psi(t)-c(v+\delta))+o(n)\}
\]
for every fixed \(c>0\). Choose \(c\) small and use \(t-c\) for the lower tail. Hence \(\beta_t(E_v)=1\). At the two specified exterior derivatives use the almost sure limits from [the fair and size-weighted laws](fair_speed.md).

Write \(H=\log2+\Psi(t)-tv\). On \(E_v\), (3) gives lower local dimensions at least \(H/\log2\) and \(H/v\), respectively. More explicitly, for any exponent strictly below the proposed dimension, restrict to a positive-mass subset where the corresponding upper mass bound by diameter to that power holds for every depth past a common threshold. Such a subset exists by the pointwise limits. Use the cylinder cover argument above. For the upper estimates, the number of prefixes with \(|\log L_n/n-v|\le\delta\) is at most
\[
                 \exp(n(H+|t|\delta)+o(n))
\]
by summing their \(t\)-powers. Their length diameters are at most \(e^{-n(v-\delta)}\). Cover the subset where the band holds for all \(n\) after a fixed height, then take the countable union over the starting height and let \(\delta\downarrow0\). This proves (2), including the zero-dimensional case.

The same counting upper bound applies at every \(t\) for any proposed \(v\), whether or not it is a derivative. In particular any attainable \(v\) satisfies
\[
               \dim_{\rm bit} E_v\ \le\
                       1-\sup_t(tv-\Psi(t))/\log2 .
\]
The [feedback construction](speed_intervals.md) gives equality across every corner with \(0<t<1\), including the adjacent limiting slopes at \(0\) and \(1\). It also gives dimensions of sets with a prescribed interval of accumulation points.

## An all-height lower-deviation probability

For a fair color sequence from 2 put \(r_-=\lim_n(\min L_n)^{1/n}\). Suppose
\(\log r_-<b<u\), an interval which may be empty. Write \(\theta>0\) for the unique positive zero of
\[
                         x\longmapsto\Psi(-x)+bx .
\]
It exists by convexity, the initial right derivative \(b-u<0\) and the extreme rate at infinity. For the last property, compare \(G_n(-x)\) to \((\min L_n)^{-x}\) within the factor \(2^n\). Put \(Z=\sup_{n\ge0}(bn-\log L_n)\). For every \(0<p<\theta\) there are positive constants such that for all \(y\ge0\)
\[
                 c e^{-\theta y}\ \le\ \Pr(Z\ge y)\
                                      \le C_p e^{-py}.             \tag{5}
\]
Consequently the log tail rate is exactly \(-\theta\) and \(E e^{pZ}<\infty\) for \(p>0\) precisely when \(p<\theta\), with divergence at the critical order.

Indeed the upper bound follows by summing \(e^{pbn}G_n(-p)\), since the exponent is negative. By (1) of [the fair path proof](fair_speed.md) the supremum is attained almost surely. Under \(\beta_{-\theta}\) the crossing \(bn-\log L_n\ge y\) is almost sure for every fixed \(y\). The probability of remaining below \(y\) at time \(n\) is bounded by
\[
 C E_{\rm fair}\!\left[e^{\theta(bn-\log L_n)}
                   {\bf1}_{bn-\log L_n<y}\right]
          \le C e^{(\theta-p)y} e^{pbn}G_n(-p)\longrightarrow0.
\]
At a first crossing the overshoot is at most \(b\), since lengths never decrease. By the constant-error bound (3) each first-crossing cylinder has \(\beta_{-\theta}\)-mass at most \(C e^{\theta(y+b)}\) times its fair probability. Summing over the disjoint cylinders gives the lower bound in (5). For the moment assertion integrate the tails, taking an intermediate exponent in the upper bound.

These statements are about exceptional choices of entering colors. The classical all-2 color list has probability zero under fair sampling. Neither the almost sure growth rate nor the dimensions prescribe its digit density.

[Fixing the color list instead](trit_fibres.md) leaves a tree of possible positions. The same lower-deviation exponent as in (5) controls the smallest cost of **arbitrary** cuts of that tree.
