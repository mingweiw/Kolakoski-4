# A change of measure for ordered prefix counts

16 December 2026 · Proposed proof for review

This finite estimate is used in [the word-frequency bound](physical_powers.md). Its purpose is to allow a different worst prefix at every height. Even when the observed densities have only a \(3/2\)-moment under physical sampling, their changes admit a **cubic** bound after integration. There is no need to estimate the second moment of every possible tile length.

## 1. Statement

Let \(P\) be fair bits on a finite tree with filtration \(\mathcal F_i,\ 0\le i\le N\), and \(Q\) any strictly positive probability there. Write \(M_i\) for the likelihood of \(Q\) relative to \(P\) at depth \(i\). Let \(X_i(v)\), \(1\le v\le t\), be a vector of nonnegative \(P\)-martingales. Put
\[
  a_i=\sum_{v=1}^t X_i(v),\qquad A_i(s)=\sum_{v\le s}X_i(v)
       \quad (0\le s\le t).
\]
Restrict attention to \(i\in[u,z]\subset[0,N]\). For \(1<p\le2\) set
\[
 r=\frac p{p-1},\quad
 H=\max_{u\le i\le z}\|1+a_i\|_{L^p(Q)},\qquad
 I=E_Q\log(M_z/M_u).
\]
For a finite family of pairs \(u\le b_j<d_j\le z\), take \(h\) to be the maximum number of intervals \((b_j,d_j]\) covering any one step. Then
\[
 \boxed{\quad
 \sum_j\left(\max_s E_Q|A_{d_j}(s)-A_{b_j}(s)|\right)^r
 \le C_r h H^r(1+I+\log H).
 \quad}                                                         \tag{1}
\]
The maximum is **outside** the expectation and may depend on \(j\). The bound is independent of \(t,N\), the order used for the \(t\) coordinates and the number of pairs. No integrability under \(P\) is required beyond the finite martingale property. In particular \(E_P a_u\) does not enter the bound.

We prove it for disjoint step intervals, with deterministic maximizing \(s_j\). Sorting by left endpoint and reusing any color whose previous interval has ended partitions a family of overlap \(h\) into at most \(h\) such lists. All estimates below concern one list in increasing order.

## 2. A bounded martingale under its own measure

Suppose \(X_i\) is a nonnegative vector martingale with terminal total at most \(L\), and use its own probability \(\pi\). For disjoint steps as above,
\[
 \sum_j \big(E_\pi |A_{d_j}(s_j)-A_{b_j}(s_j)|\big)^2\le C L^2 .  \tag{2}
\]
The initial time and terminal time can be any deterministic horizons. This estimate also applies after stopping the martingale and keeping it constant.

To prove it, let \(Y_j\) be the sign of the displayed increment minus the conditional expectation of that sign at \(b_j\). These are martingale differences in chronological order and \(|Y_j|\le2\). Against coefficients \(c_j\) of Euclidean norm one the sum of the expectations weighted by \(c_j\) equals
\[
 E_\pi\sum_{v=1}^t X_{\rm end}(v)
                     \sum_{j:s_j\ge v} c_jY_j .
\]
Indeed the part at \(b_j\) pairs to zero and the part at \(d_j\) can be replaced by the terminal vector. The absolute value is at most \(L\) times the expected maximum absolute partial sum in the order of decreasing \(s_j\).

Here are details of the uniform bound on that expectation. For every deterministic subset \(J\), successive conditioning **in time order** gives
\[
 E_\pi\exp\left(\lambda\sum_{j\in J}c_jY_j\right)
       \le \exp\left(2\lambda^2\sum_{j\in J}c_j^2\right).
\]
This follows from the chord on \([-2,2]\) and \(\cosh x\le e^{x^2/2}\). Label partial sums in the desired order by their cumulative squared coefficients in \([0,1]\), including the initial zero. In the dyadic partition of mesh \(2^{-k}\), keep the first label in each occupied bin, closing the last bin at 1. From each representative to its parent the coefficient square sum is at most \(2^{1-k}\). The expected maximum absolute difference over at most \(2^k\) such links is at most \(C\sqrt{k+1}\,2^{-k/2}\), by the exponential bound for both signs and optimization in \(\lambda\). Sum over \(k\ge1\). Repeated labels represent identical partial sums and every distinct label is eventually retained. Duality gives (2).

## 3. How often to restart

Start at \(u\). From a start \(\sigma\) continue until the first time one of the ratios
\[
       M_i/M_\sigma,\qquad (1+a_i)/(1+a_\sigma)
\]
leaves \([1/2,2]\). Count this as an exit, restarting at that time. End the procedure at \(z\), counting an exit there if it occurs. The expected number of starts, including the initial one, is bounded by
\[
                         C(1+I+\log H).                           \tag{3}
\]

To see this, compare three probabilities that agree on \(\mathcal F_u\). The first is \(Q\). The second, \(P_0\), continues with fair bits after \(u\). The third, \(P_1\), uses the same continuation tilted at \(i\) by \((1+a_i)/(1+a_u)\), a consistent likelihood relative to \(P_0\). Thus, on \(\mathcal F_z\),
\[
 D(Q\Vert P_0)=I,\qquad
 D(Q\Vert P_1)= I+E_Q\log\frac{1+a_u}{1+a_z}\le I+\log H .
\]
Here \(D\) is relative entropy in nats. Apply its chain rule to the successive stopped fields including the final field, padding by repeated end times. Over a step \(\sigma\) to \(\tau\), with the starting atom given, the two likelihoods relative to \(Q\) are
\[
        x=M_\sigma/M_\tau,\qquad
        y=x(1+a_\tau)/(1+a_\sigma).
\]
Their contributions to the two conditional entropies dominate the conditional expectation of \((1-\sqrt{x})^2+(1-\sqrt y)^2\). Indeed \(w-1-\log w\ge(1-\sqrt w)^2\) and both conditional likelihoods have mean one. On an exit at least one of \(\sqrt x,\sqrt y\) differs from 1 by at least \(1/8\). Otherwise \(x\) and \(y/x\) are both in \([1/2,2]\). Summing proves (3), including the case of a nontrivial starting field.

The intervals \((b_j,d_j]\) containing an exit on a given path contribute little in total. Write \(E_j\) for this event. Hölder bounds the expectation on \(E_j\) by \(2H Q(E_j)^{1/r}\). Summing its \(r\)-th power and using disjointness costs at most \(C_r H^r(1+I+\log H)\).

## 4. Times with comparable probability of being in the same size range

For each path assign a scale \(K\) at each start \(\sigma\), the power of two with \(K\le1+a_\sigma<2K\). Keep it up to, but excluding, the next start. The old scale and the new one can coincide. Write \(w_j=w_{K,j}\) for the \(Q\)-probability of scale \(K\) at \(b_j\), and let \(n_K\) be the expected number of starts with this scale. Put
\[
 e_j=e_{K,j}=\frac1K E_Q\!\left[
      |A_{d_j}(s_j)-A_{b_j}(s_j)|
      \mathbf1_{\{\text{scale }K\text{ at }b_j\}\cap E_j^c}\right].
\]
In particular \(e_j\le4w_j\). We claim
\[
             \sum_{j:w_j>0}\frac{e_j^2}{w_j}\le C n_K .          \tag{4}
\]

For each gap \((b_j,b_{j+1}]\) let \(v_j\) be the expected number of starts or ends of stretches of scale \(K\) in the gap. Count both if a restart retains that scale. Then \(|w_{j+1}-w_j|\le v_j\) and \(\sum v_j\le2n_K\). Skip zero weights. Begin a block at the first remaining \(j_0\) with \(w=w_{j_0}>0\) and extend up to the last \(j_1\) for which
\[
                    \sum_{j_0\le j<j_1}v_j\le w/2 .
\]
Repeat from the next unused index. Inside a block every \(w_j\ge w/2\). Over the blocks the sum of their initial weights is at most \(5 n_K\). In fact each block except a possible last one is charged twice the cost including the very next gap. Those charges do not overlap, and any final weight is at most \(n_K\).

For one such block collect the atoms at \(b_{j_0}\) already at scale \(K\), and the atoms at all starts of that scale after \(b_{j_0}\) through \(b_{j_1}\). The sum of their \(Q\)-weights is at most \(3w/2\), allowing repeated visits by a path. On each collected atom at time \(c\), run the vector martingale with the fair conditional law and stop at the next exit or at \(z\). This uses the original reference values at the last start, known on the atom even if \(c=b_{j_0}\). The terminal total is at most \(8K\). Before exit it is at most \(4K\), and a nonnegative martingale on a fair binary tree can increase at most twofold in a single step.

Every path contributing to \(e_j\) is accounted for by the atom for its current stretch, with \(c\le b_j\). On the event of continuing from \(c\) through \(d_j\) without exit, \(M_{d_j}/M_c\le4\). We may thus bound that atom's contribution by its \(Q\)-weight times \(4/K\) times the fair conditional expectation of the absolute stopped increment. Dropping the continuation event in the last expectation only increases the bound. Omit indices with \(b_j<c\) for this atom. Apply (2) and the triangle inequality in \(\ell^2\) over the atoms. This gives \((\sum_{\rm block}e_j^2)^{1/2}\le C w\). Division by \(w/2\) in the squared estimate and summation over blocks prove (4).

## 5. Summing the size ranges

At every \(b_j\), \(1+a_{b_j}\ge K/2\) on scale \(K\). Hence \(\sum_K K^p w_{K,j}\le 2^p H^p\). By Hölder and \(r\ge2\),
\[
 \begin{aligned}
 \sum_j\left(\sum_K K e_{K,j}\right)^r
  &\le (2H)^r\sum_K\sum_{j:w_{K,j}>0}
               \frac{e_{K,j}^r}{w_{K,j}^{r-1}}\\
  &\le C_r H^r \sum_K n_K .
 \end{aligned}
\]
The last inequality uses \(e_{K,j}\le4w_{K,j}\) and (4). The sum of the \(n_K\)'s is exactly the expected start count. Add the contribution from intervals containing exits and use (3). This proves (1).

The grouping in §4 matters at the endpoint \(p=2\). Applying (2) once per size range and adding the resulting norms can lose a factor depending on the number of occupied ranges. We use the time dependence of their probabilities before summing them.
