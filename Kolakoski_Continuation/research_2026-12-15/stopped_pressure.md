# The pressure bound holds at an arbitrary stopping rule

16 December 2026

Choose the seed and all entering colors independently and fairly. Write \(L_0=1\), \(L_j\) for the length after \(j\) successive integrations, \(Y_j=\log L_j\), \(q=3/2\). Use \(\mathcal F_j\) consisting of exactly \(j\) bits starting with the seed. This reveals \(L_j\), leaving the final orientation hidden. Put
\[
          \Lambda(t)=\lim_{n\to\infty}\frac1n\log E e^{tY_n}
                     =\max(-\log 2,\Psi(t)),
\]
with \(\Psi\) the [seed-2 pressure](complexity.md). The maximum accounts for the possible initial string of singleton digits before the first 2. For \(0\le t\le1\) the two pressures coincide.

**Theorem.** For any bounded stopping time \(T\) of these bits, including a rule using the full oriented genealogy available at each step,
\[
 E \exp\{tY_T-\Lambda(t)T\}
 \begin{cases}
      \le1 & (0\le t\le1),\\
      \ge1 & (t\le0\ \text{or}\ t\ge1).
 \end{cases}                                                      \tag{1}
\]
The first inequality also holds with an arbitrary stopping time and the integral restricted to \(T<\infty\). Equivalently there is a single probability on infinite lists, depending only on \(t\), giving **every** cylinder through time \(j\) at least
\[
                      2^{-j}\exp\{tY_j-\Lambda(t)j\}                \tag{2}
\]
when \(0\le t\le1\), and at most that amount in the exterior ranges. At zero and one there is equality. The lower bound on an interior-order cylinder is in the opposite direction from the upper mass estimates for [Hausdorff dimension](tree_dimension.md).

In particular, for every \(0<t\le1\), \(0\le s<1\) and \(y\ge0\),
\[
 \begin{aligned}
 P\left\{\sup_{j\ge0}\left(Y_j-\frac{\Psi(t)}t j\right)\ge y\right\}
     &\le e^{-ty},\\
 Q\left\{\sup_{j\ge0}\left(\frac{\log q-\Psi(s)}{1-s}j-Y_j\right)\ge y\right\}
     &\le e^{-(1-s)y}.
 \end{aligned}                                                     \tag{3}
\]
Here \(P\) is fair and \(Q\) is the [forward length tilt](tilted_path.md). Each estimate costs no factor for the number of times inspected. The proof uses long extensions of every history, with no need to assume a pointwise supermartingale inequality at the interior orders.

## Proof

Write \(V_j=e^{tY_j-j\Lambda(t)}\), \(a_j=E V_j\). By the [conditional composition inequality](length_pressure.md),
\[
 E(V_N\mid\mathcal F_j)
    \begin{cases}\ge V_j a_{N-j}&0\le t\le1,\\
                  \le V_j a_{N-j}&t\le0\ \text{or}\ t\ge1 .
    \end{cases}
\]
Indeed the length multiplier is the average of descendant lengths over the current word. Each letter separately has the fair-seed law for its descendants, by the unresolved color and the permutation rule for subsequent phases. Apply Jensen. The exponential rate of \(a_N\) is zero.

At an interior order choose \(\epsilon>0\). There are arbitrarily late running minima of \(a_N e^{-\epsilon N}\), since this tends to zero. For such \(N\), \(a_{N-j}/a_N\ge e^{-\epsilon j}\) at every \(j\le N\). In the exterior case take running maxima of \(a_N e^{\epsilon N}\), giving instead \(a_{N-j}/a_N\le e^{\epsilon j}\). Take \(\epsilon\downarrow0\), choosing these records at increasing heights, and take a weak limit of probabilities with density \(V_N/a_N\). Cylinders are clopen. The two conditional estimates give (2) and its reverse for every cylinder of the same limiting probability.

Sum over the prefix-free cylinders of a stopping time. For the reverse inequality they must exhaust the comparison probability, as they do for bounded stops. This proves (1). To prove (3) use the first crossing of a slightly smaller threshold in (1) and take a limit. For the second bound use \(dQ|_{\mathcal F_j}=e^{Y_j-j\log q}\,dP\) on each crossing cylinder with \(t=s\). No density for the infinite histories is required.

## Variational consequences

For positive bounded \(T\) there is a unique real \(b_T(t)\) solving \(E e^{tY_T-b_T(t)T}=1\). By (1) and the constant stopping rules,
\[
 \Lambda(t)=\sup_T b_T(t)\quad(0\le t\le1),\qquad
 \Lambda(t)=\inf_T b_T(t)\quad(t\le0\ \text{or}\ t\ge1).
\]
The [almost sure speeds](fair_speed.md) \(u=\Psi'_-(0)\), \(w=\Psi'_+(1)\) satisfy the stronger endpoint identities
\[
             u=\sup_T \frac{E_P Y_T}{E_P T},\qquad
             w=\inf_T \frac{E_Q Y_T}{E_Q T}.
\]
For the inequalities take one-sided derivatives in (1) from the exterior. The respective extremal values are approached by the constant times by bounded convergence. Thus adapting the stopping rule cannot raise the best lower speed estimate above \(u\) or lower the best upper speed estimate below \(w\).

Under a uniform positive [phase gap](phase_log.md) \(g\), one has \(\Psi(t)=tu\) up to \(t=g/100\). Thus the first bound of (3) holds at the **actual fair speed** with \(t=g/100\), and
\[
        E_P\sup_j (L_j e^{-u j})^p\le \frac{g}{g-100p}
                           \qquad(0<p<g/100).
\]
The gap hypothesis in this last conclusion has not been established. Fixed-seed-2 upper bounds follow by conditioning on an event of fair probability \(1/2\) or tilted probability \(2/3\).

At noncentral rates in (3), the [sum over all heights](critical_sums.md) has the same upper tail power as the maximum, up to a constant. The largest contact order gives its exact logarithmic tail exponent.
