# What a rate for the dyadic parity counts would buy

15 December 2026

This note connects two experiments on the classical word. The [first](sparse_clocks.md) asks how evenly the parities of successive partial sums are distributed at \(2^N\) driver letters. The [second](sharp_windows.md) asks how long an ordinary window can be before its empirical distribution ceases to approximate the canonical law \(\rho\). One difficulty is that after many integrations a small fraction of driver letters might generate a large fraction of the observed word.

Use \(W=221121\ldots,\ S(n)=\sum_{i<n}W_i,\ q=3/2,\ \chi=\log q+J\) and natural logarithms. Let \(\beta\) be the exponent for convergence to zero in total variation for windows of length \(\lfloor m^\beta\rfloor\), in the supremum sense of [the threshold formula](sharp_windows.md). The upper bound \(\beta\le\chi/\log3\) is unconditional. We give two sufficient tests for lower bounds. **Their asymptotic hypotheses are open.**

## 1. A direct test with lengths

Take \(n=2^N\), \(1\le h\le N\). For each \(h\)-tile type up to final complementation, write \(c_u\) for its occurrence count in the list of \(n\) driver letters and \(L_u\) for its length. Put
\[
   s=S^h(n),\qquad s_*=nq^h,\qquad
   Z(N,h)=\frac{1}{s_*}\sum_u L_u|c_u-2^{N-h}|.
\]
No approximation of an unknown limiting density is needed to evaluate the statistic. There are \(2^h\) types in this paired list with total length \(3^h\).

**Theorem 1.** Suppose \(0<\alpha\le1\). If \(h=\lfloor\alpha N\rfloor\) and \(Z(N,h)\to0\), then
\[
              \boxed{\displaystyle\beta\ge
                       \frac{\alpha\chi}{\log2+\alpha\log q}.}       \tag{1}
\]
In particular all ordinary word frequencies are canonical. At \(\alpha=1\) it suffices to have
\[
               \lim_{d\to\infty}\limsup_N Z(N,N-d)=0 .              \tag{2}
\]
Then \(\beta=\chi/\log3\). There is also convergence in total variation for every window length \(o(m^{1/\gamma})\), \(\gamma=\log3/\log q\), and in the singular case even for every length \(O(m^{1/\gamma})\).

**Proof.** Let \(A_h(s)\) be the variation distance of the \(h\) upward trits from uniform in the first \(s\) sites. Since each visit to a tile makes one visit to each offset,
\[
               |s/s_*-1|\le Z,\qquad A_h(s)\le Z .                 \tag{3}
\]
For the second inequality, the count vector with entries \(c_u/s_*\) repeated \(L_u\) times is within \(Z\) in \(L^1\) of uniform and is within \(|1-s/s_*|\) in \(L^1\) of the empirical probability.

Fix \(\delta>0\). Write \(b=\log2+\alpha\log q\). For each large physical length \(m\), choose a bounded number of consecutive integers starting just above \(\log(m)/b\), with enough initial slack that \(s_*>qm\) for all of them. The residues of
\[
             \log s_* = N\log2 + h\log q \pmod{\log q}
\]
give a \(\delta\)-net of the circle when the number is large enough, independently of the starting point. This follows from irrationality of \(\log2/\log q\). Consequently one can take an \(N\) in that list and \(1\le j\le C_\delta\) with
\[
                         |\log(s_*/(mq^j))|<\delta .
\]
By the conditioning inequality (2) of [the threshold proof](sharp_windows.md), the prefix at the ancestor level has length within relative \(q^j A_h(s)\) of \(s/q^j\) and full-address distance at most \(q^j A_h(s)\) at height \(h-j\). By (3), at \(m\) the distance is \(O(\delta)+o(1)\). Here
\[
                          h-j\ge\frac{\alpha}{b}\log m-O_\delta(1).
\]
Project to any height with a strictly smaller positive coefficient of \(\log m\), let \(m\to\infty\), then let \(\delta\downarrow0\). The threshold formula proves (1).

For (2), fix \(d\) first. Center the list above \((\log m+d\log q)/\log3\). The bound on \(j\) is independent of \(d\). Choose \(d\) large enough that the limsup error in (3) times \(q^{C_\delta}\) is below \(\delta\). Now \(h-j\ge\log_3 m-O_{\delta,d}(1)\). This proves (5) of [the threshold proof](sharp_windows.md) with \(\theta=1\), giving the finer conclusion as well.

The first argument also works if \(h_N=\alpha N+O(1)\). More generally it works for nondecreasing \(h_N\) with bounded increments and \(h_N/N\to\alpha\). Take the list just after the first crossing of \(qm\) by \(s_*\), using the upper bound on the spacing of crossings. Only the asymptotic coefficient is needed for (1).

## 2. A test without computing expansion lengths

For \(h\) parities use the score of [the finite loss identity](sparse_clocks.md):
\[
 R(n,h)=\frac{2^h}{S(n)^2}\sum_z
          \left(\sum_{i<n} W_i\,{\bf1}_{\theta_h(i)=z}\right)^2-1,\qquad
 \theta_h(i)=(S^j(i)\bmod2)_{0\le j<h}.
\]
Permuting the phase labels does not affect this expression.

**Theorem 2.** Fix \(0<\alpha\le1\) and \(a>\alpha J\). Suppose
\[
              R(2^N,\lfloor\alpha N\rfloor)
                         \le \exp(-aN+o(N)).                      \tag{4}
\]
Then (1) holds. Moreover, for every fixed \(C<\infty\),
\[
             \lim_{x\to\infty}\ 
             \sup_{0\le j\le C\log x}
                \left|\frac{S^j(x)}{q^j x}-1\right|=0               \tag{5}
\]
through integer \(x,j\). For (5) it suffices to have **any** \(a>0\) at any fixed \(\alpha>0\).

An illustrative rate would be
\[
    R(2^N,\lfloor\alpha N\rfloor)
                    \le 2^{-(1-\alpha)N+o(N)}
                      \quad\text{for each fixed }0<\alpha<1 .
                                                                    \tag{6}
\]
It would give
\[
            \frac{\chi}{\log3+J}\le\beta\le\frac{\chi}{\log3}.
                                                                    \tag{7}
\]
Indeed take \(\alpha\uparrow\log2/(\log2+J)\). In particular the lower bound in (7) is at least \(\log q/\log3\). At \(J=0\) the two endpoints agree even if the length martingale is singular.

### First calibrate the endpoints

Only \(a>0\) is needed here. Put \(n=2^N,\ t=S(n),\ h=\lfloor\alpha N\rfloor\). At the driver length \(t\), collect the joint digit and first \(h-1\) phases, with density \(f\) relative to the fair joint law \(P\) on \(2^h\) possibilities. By (3) of [the loss identity](sparse_clocks.md),
\[
              E_P(f-1)^2\le\exp(-a' N+o(N)),\quad
                       a'=\min(a,\log2).
\]
Indeed \(2^h\le n\). The estimate for a shorter list follows by conditional expectation. Let \(M_j=L_j/q^j\) for the expansion of the fair seed with the first \(j\) entering colors. Then
\[
 \frac{S^j(t)}{q^j t}=E_P M_j f,\qquad E_P M_j=1,\qquad
                       E_P M_j^2\le(10/9)^j,\quad 0\le j<h .       \tag{8}
\]
The length is unchanged by the last color. Begin with the unknown seed and successively expose the choices needed for the next length. The ratios \(M_{i+1}/M_i\) lie in \([2/3,4/3]\) with conditional mean one. At the first step this uses the fair seed and later it uses complementation. Thus each conditional second moment is at most \(10/9\).

Choose \(0<c<\alpha\) with \(c\log(10/9)<a'\). Cauchy–Schwarz in (8) proves (5) at \(t=S(2^N)\) uniformly up to \(cN\). The qualitative [dyadic theorem](sparse_clocks.md) already gives \(S(n)/n\to q\). We now have
\[
             S^k(2^N)/(q^k 2^N)\longrightarrow1
                           \quad\text{uniformly for }0\le k\le cN.
\]

For arbitrary large \(x\), bracket \(x\) on the log scale between two numbers \(q^k2^N\) with bounded \(k\ge1\) and with log distances in \([\delta,3\delta]\) on either side. This is the irrational grid again. Both exponents \(N\) are \(\log_2 x+O_\delta(1)\). The actual numbers \(S^k(2^N)\) still bracket \(x\). Apply the increasing map \(S^j\) to the bracket for every \(j\le c(\log_2 x)/2\). The ratios in (5) then lie between \(e^{-3\delta}(1-o(1))\) and \(e^{3\delta}(1+o(1))\). Let \(\delta\downarrow0\). Finally split an arbitrary \(j\le C\log x\) into a bounded number of steps of size at most \(c(\log_2 x)/2\). The arguments only increase, so multiplication proves (5). Bracketing on **both** sides avoids multiplying an endpoint error by a long iterate of a Lipschitz constant.

### Then keep almost all the physical mass

For \(j=h-1\) define \(Q_j\) by density \(M_j\) relative to \(P\). By [the tilted speed law](fair_speed.md), \(\log M_j/j\to J\) in \(Q_j\)-probability. We use a deficit estimate, for any \(K>0\):
\[
     E_{Q_j}(1-f)_+
       \le Q_j\{M_j>K\}+
                 \sqrt{K E_P(f-1)^2}.                              \tag{9}
\]
On the exceptional set the positive part is at most one. On the remainder apply Cauchy–Schwarz using \(E_P M_j=1\). Since \(J\le\log(2/q)<\log2\), choose \(\epsilon>0\) with \(\alpha(J+\epsilon)<a'\) and take \(K=e^{(J+\epsilon)j}\). Both terms tend to zero. On the other hand (5) gives \(E_{Q_j} f\to1\). Thus **the entire weighted \(L^1\) error tends to zero**.

At the output prefix \(S^h(n)\) a full \(j\)-address consists of this type and a tile offset. The empirical-to-canonical ratio is \(f/E_{Q_j} f\). The full-address variation therefore tends to zero. By (5) the prefix is asymptotic to \(2^N q^h\). The same grid and conditioning as in Theorem 1 now give (1), since losing one height is immaterial.

Using a moment of order two in (9) without the truncation could replace \(J\) by an unnecessarily large growth exponent. Ignoring exceptionally *large* empirical densities there without first proving (5) would leave a missing mass estimate.

## 3. Checking the numbers

For instance, starting at \(n=2^{35}\), the \(31\)-fold integration gives \(s=9\,882\,773\,274\,717\,146\) against \(s_*=9\,882\,774\,340\,543\,152\). Although the relative clock error is below \(1.08\cdot10^{-7}\), the score \(Z(35,31)\) is approximately .198431. At heights 28, 24 and 20 it is approximately .0704714, .0176350 and .00441147. A close match of total lengths by itself says little about the variation among individual counts.

The [table](data/dyadic.csv) includes seven additional columns after the parity census. Write \(c_v\) for an oriented seed and phase count, \(e=2^{N-h-1}\), and \(c_u\) for the sum over the two orientations. The extra columns are
\[
 \sum_v c_v^2,\quad s,\quad
 \sum_v L_v c_v^2,\quad \sum_v L_v|c_v-e|,\quad
 \sum_u L_u c_u^2,\quad \sum_u L_u|c_u-2e|,\quad
 \sum_w L_w B_w^2.
\]
The last sum uses the child joint count at \(S(n)\), so \(w\) has \(h-1\) colors. The middle absolute sum on pairs, divided by \(s_*\), gives \(Z\). The [normalized table](data/dyadic_lift.csv) truncates at \(10^{-15}\). Its last three columns give the Pearson divergences of the full and folded address counts at height \(h\) and of the full addresses at height \(h-1\), all in the same prefix of length \(s\).

[The implementation](dyadic.hpp) recovers the shorter expansion lengths in place. Penultimate color choices give two lengths adding up to three times the previous length. Outgoing lower bits are obtained by truncation. A second traversal is unnecessary. [The verifier](dyadic.py) separately takes successive partial sums of an ordinary digit array on short examples, measuring each length by the distance between successive starts. It checks the mass identity \(s=\sum_v L_v c_v=\sum_w L_w B_w\) and the contraction of the squared count under projection. The recorded range is finite.
