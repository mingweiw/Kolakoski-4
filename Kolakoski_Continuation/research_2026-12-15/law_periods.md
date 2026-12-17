# Periodic probabilities for positive length moments

16 December 2026 · Proposed proof for review

Take either the full smooth language or the language of the classical word \(W=221121\ldots\). Write \(X\) for the bilateral shift, \(\mathcal M\) for its compact space of horizontally stationary laws and \(\mathcal E\) for its **horizontally** ergodic laws. Use the [law formula](law_pressure.md)
\[
       P(t)=\max_\pi\{h_\pm(\pi)+t\chi(\pi)\},\qquad t\ge1 .
\]
Here \(P(t)\) is the exponential rate of the sum of \(t\)-th powers of tile lengths over the available keys. The probability \(\pi\) on \(\mathcal M\) is invariant under the normalized run derivative \(D\). The functional \(h_\pm\) is the uncertainty between a row law \(\eta\) and its complement \(J\eta\), counting \(\log2\) when they agree, and \(\chi=\int\log\lambda\,d\pi\) for the mean digit \(\lambda(\eta)\).

**Theorem 1.** Suppose \(\mathcal E\) is at most countable. For every \(t\ge1\),
\[
 \boxed{\quad
 P(t)=\max_{\substack{k\ge1,\ \xi\in\mathcal M\\D^k\xi=\xi}}
       \frac{1}{k}\left[
          (\log2)\#\{0\le i<k:JD^i\xi=D^i\xi\}
          +t\sum_{i=0}^{k-1}\log\lambda(D^i\xi)
                   \right] .\quad}                                  \tag{1}
\]
The periodic laws may be mixtures. A maximizing cycle can be chosen with mean log growth \(P'_+(t)\), or with \(P'_-(t)\) when \(t>1\). Therefore each of
\[
          \frac{P(t)-tP'_\pm(t)}{\log2}                             \tag{2}
\]
is rational where indicated. In a proper classical language these ratios are at most \(1/2\).

Outside a relatively closed **countable** set of orders in \((1,\infty)\), \(P\) is locally affine. On any open interval there on which \(P\) is differentiable everywhere it must be affine. In particular, proving smooth, strictly curved growth on even a small interval would imply uncountably many horizontally ergodic laws. We have not proved such curvature. For the full language one may use \(P(t)=\log2+\Psi(t)\) throughout.

This goes beyond the [finite enumeration of cycles](law_cycles.md). The transformation on a countably infinite \(\mathcal E\) need not be a permutation. Even a trajectory with no repeated state can contribute to the proof.

## 1. Extremal slopes and symmetry

Put
\[
   \mathcal F=\{\eta:J\eta=\eta\},\quad s={\bf1}_{\mathcal F},\quad
   p_\pi=\frac{d\pi}{d(\pi+J_*\pi)} .
\]
The set \(\mathcal F\) is closed, and \(h_\pm(\pi)=\int-\log p_\pi\,d\pi\ge
(\log2)\pi(\mathcal F)\). On \(D\)-invariant probabilities the functional \(h_\pm\) integrates over the \(D\)-ergodic decomposition. Indeed the component is determined almost surely by the empirical averages of a countable dense set of continuous tests. This label can be taken to be a function of \(D\eta\) alone, so is the same for \(\eta,J\eta\), even working in the full space. Disintegrating both \(\pi\) and \(\pi+J_*\pi\) over that label gives the same conditional density \(p_\pi\) almost surely. This proves the assertion and in particular affinity on invariant probabilities.

Fix \(t\), and choose an optimizer with greatest \(\chi\), or with least \(\chi\) when \(t>1\). Compactness, upper semicontinuity and continuity of \(\chi\) give these extrema. Their values are the indicated one-sided derivatives. Indeed comparison with the same optimizer at neighboring orders gives one inequality. For the other, pass to a cluster point of optimizers at those orders, which is optimal here by upper semicontinuity. Almost every \(D\)-ergodic component is optimal with this same \(\chi\), by the preceding paragraph. Start with such an ergodic optimizer \(\pi\), writing \(h=h_\pm(\pi),\ x=\chi(\pi)\).

Let \(m_\eta(e)\) be the mass of a fixed \(e\in\mathcal E\) in the horizontal decomposition of \(\eta\). Choose \(e\) with \(\int m_\eta(e)\,d\pi>0\). This uses countability. Put \(e_i=D^i e\), and
\[
       x_n=\frac1n\sum_{i<n}\log\lambda(e_{i+1}),\qquad
       h_n=\frac{\log2}n\sum_{i<n}s(e_i).
\]
The reweighting of components by reciprocal mean run length gives
\[
  m_{D\eta}(De)=\frac{\lambda(D\eta)}{\lambda(De)}
        \frac{m_\eta(e)+m_\eta(Je)}{1+s(e)} .                       \tag{3}
\]
We use masses zero outside the selected hull. Equality uses the two-color description of ergodic lifts over \(De\). If the two lifts agree their common mass occurs just once. In particular
\[
    m_{D^n\eta}(e_n)\ge
    m_\eta(e)\exp\left(\sum_{i=1}^n\log\lambda(D^i\eta)-n x_n\right).
\]
The left side is bounded by one. Applying the ergodic theorem on the positive-probability event \(m_\eta(e)>0\) gives \(\liminf x_n\ge x\). The [atom inequality](law_atoms.md#1-distributions-and-the-atom-inequality) gives the second estimate
\[
               \liminf_n(h_n+x_n)\ge h+x .                        \tag{4}
\]

Take any weak limit \(\mu\) of the empirical probabilities of \(e_0,\ldots,e_{n-1}\) along a subsequence where \(x_n\to y,\ h_n\to g\). The limit is invariant and \(\chi(\mu)=y\). Closedness of \(\mathcal F\) gives
\[
   h_\pm(\mu)\ge(\log2)\mu(\mathcal F)\ge g .
\]
Consequently
\[
   P(t)\ge h_\pm(\mu)+ty\ge g+y+(t-1)y\ge h+x+(t-1)x=P(t).
\]
There is equality throughout. For \(t>1\) this gives \(y=x\). For \(t=1\) it follows from \(y\ge x\) and our choice of the largest optimizing slope. We have shown
\[
      x_n\to x,\qquad h_n\to h,\qquad
      h_\pm(\mu)=(\log2)\mu(\mathcal F)=h .                         \tag{5}
\]
In a proper language \(e\) differs from the canonical law. The [parity exclusion](law_atoms.md#2-how-often-can-an-ancestor-be-symmetric) then gives \(h\le(\log2)/2\).

## 2. From a typical trajectory to a periodic record of symmetry

Almost every \(D\)-ergodic component \(\nu\) of \(\mu\) is optimal with \(\chi=x\) and \(h_\pm(\nu)=(\log2)\nu(\mathcal F)=h\). This uses extremality of the chosen slope and the nonnegative gap in the symmetry inequality. Fix one such \(\nu\). By countability again choose \(f\in\mathcal E\) with \(B=\{\eta:m_\eta(f)>0\}\) of positive \(\nu\)-measure. Repeating §1 with \(\nu,f\) gives both convergences in (5) for \(f_i=D^i f\).

At a step with \(s(\eta)=1,\ s(f)=0\), the two masses in (3) are equal and the multiplier beyond the mean ratio is two. At every other step it is at least one. Thus for \(\eta\in B\)
\[
 \begin{split}
  0\ge\log m_{D^n\eta}(f_n)
  &\ge \log m_\eta(f)+\sum_{i=1}^n\log
                 \frac{\lambda(D^i\eta)}{\lambda(f_i)}\\
  &\hspace{8mm}+(\log2)\sum_{i<n}s(D^i\eta)(1-s(f_i)).
 \end{split}                                                       \tag{6}
\]
The log ratio sum is \(o(n)\) almost surely on \(B\) by (5) and ergodicity. Hence the last count is \(o(n)\) there. Both binary lists have the same limiting average \(h/\log2\), so the converse mismatch count is also \(o(n)\). In particular
\[
       \frac1n\sum_{i<n}|s(D^i\eta)-s(f_i)|\longrightarrow0
                            \quad\text{almost surely on }B .       \tag{7}
\]

Choose \(k\ge1\) with \(\nu(B\cap D^{-k}B)>0\), by recurrence. On this intersection (7) holds almost surely for both \(\eta\) and \(D^k\eta\), with the **same** list \(s(f_i)\). Therefore the time average of \(|s-s\circ D^k|\) vanishes on a set of positive probability. Ergodicity gives \(s=s\circ D^k\) almost surely. Thus the symmetry record is periodic along almost every trajectory. We have proved this without knowing that the laws themselves repeat.

## 3. Closing the cycle of probabilities

Use a two-sided stationary extension \((\eta_j)_{j\in\mathbb Z}\) of \(\nu\) with \(D\eta_j=\eta_{j+1}\). Fix a sample with the symmetry record \(k\)-periodic at all indices and the two-sided ergodic averages of \(\log\lambda\) equal to \(x\) in each direction. Write \(A\) for the [linear run derivative](eigenlaws.md), so
\[
    A^k\eta_{jk}=e^{-b_j}\eta_{(j+1)k},\qquad
    b_j=\sum_{i=1}^k\log\lambda(\eta_{jk+i}).
\]
Take \(w_0=1,\ w_{j+1}=w_j e^{kx-b_j}\) for all integers \(j\). Then \(\log w_j=o(|j|)\) at both ends. For \(\delta>0\) form the probability
\[
      \xi_\delta=\frac{\sum_j w_j e^{-\delta|j|}\eta_{jk}}
                         {\sum_j w_j e^{-\delta|j|}} .
\]
Shifting the index proves
\[
    \|A^k\xi_\delta-e^{-kx}\xi_\delta\|_{\rm TV}
                                      \le e^{-kx}(e^\delta-1).
\]
Every weak cluster point as \(\delta\downarrow0\) solves \(A^k\xi=e^{-kx}\xi\), so \(D^k\xi=\xi\) with mean log growth \(x\). For every \(0\le i<k\) with \(s(\eta_i)=1\), the finite measures \(A^i\eta_{jk}\) are all symmetric. The same holds for \(A^i\xi\) by linearity and continuity. Thus at least the prescribed fraction of positions on this cycle are symmetric.

The uniform probability on any periodic \(D\)-orbit gets exactly \(\log2\) per symmetric position and zero at the others. Indeed \(D\) is injective on an orbit of this kind and \(DJ=D\). The constructed cycle therefore has objective at least \(h+tx=P(t)\). Optimality forces equality, which proves (1) and (2). Neither the period nor the individual horizontal decompositions had to be bounded in advance.

## 4. Possible shapes of the pressure

For \(t>1\), the right derivative is nondecreasing. By (1) each of its values has an optimizing line with intercept in \((\log2)\mathbb Q\). A given intercept can occur with only one such slope, since the larger of two slopes with the same intercept gives the strictly larger value at every positive \(t\). The derivative therefore has countable range. The inverse image of each value is an interval, possibly a point. Outside the union of the interiors of these intervals there are at most two endpoints per value, proving the claim of a relatively closed countable exceptional set. On any interval of differentiability the intermediate value property of derivatives forces constancy of the slope.

The proof at a single order needs two choices of an atom, first for an extremal optimizer and then for a symmetry-saturating optimizer in §2. Thus if a specified extremal slope fails (2), there must be an ergodic optimizer of that slope whose **average horizontal decomposition is nonatomic**. The proof gives no periodic realization for negative moments, where the sign of \(t-1\) reverses the comparison preceding (5).

## 5. When a horizontally ergodic cycle suffices

Use all keys of height \(n\), including both seeds and the last color, and define
\[
         Z_n(t)=\sum_v L(v)^t,\qquad
         R_n(t)=e^{-nP(t)} Z_n(t).
\]
A useful sufficient condition at a fixed order \(t\ge1\) is
\[
                      \sum_{n\ge1} R_n(t)^{-1/t}=\infty .            \tag{8}
\]
Under the hypothesis of Theorem 1 and (8), each specified extremal slope in Theorem 1 is attained on a cycle of **horizontally ergodic** probabilities. In fact, in the cycle constructed in §3, every horizontal atom is periodic with the same mean log growth and the same record of symmetry. In stating the latter property we compare the two sequences with their initial phases aligned, allowing different periods.

To prove this let \(\xi_i=D^i\xi\) be the cycle in §3 with mean log growth \(x\), and fix an atom \(f\) of \(\xi_0\). Write \(f_i=D^i f,\ m_i=m_{\xi_i}(f_i)\). Set \(a_i=s(\xi_i),\ b_i=s(f_i)\). Inequality (6) gives
\[
       \prod_{i=1}^n\lambda(f_i)
       \ \ge\ \frac{m_0}{m_n}\,2^{\sum_{i<n}a_i(1-b_i)}
                                     \prod_{i=1}^n\lambda(\xi_i).
\]
The single path from \(f_n\) down to \(f_0\) has multiplicity \(2^{\sum_{i<n}b_i}\). The [simultaneous realization and Jensen inequality](law_pressure.md#4-realizing-an-entire-tree-of-choices-at-a-single-site) therefore gives
\[
 \begin{split}
        Z_n(t)&\ge 2^{\sum_{i<n}b_i}
                              \left(\prod_{i=1}^n\lambda(f_i)\right)^t\\
        &\ge c e^{nP(t)}(m_0/m_n)^t .
 \end{split}
\]
Indeed \(b_i+t a_i(1-b_i)\ge a_i\), and the partial sums of the periodic data differ from their linear trends by bounded amounts. If the \(f_i\)'s are all distinct, \(\sum_n m_n\le k\) by summing in each of the \(k\) phases of \(\xi_i\). This would contradict (8). Thus every atom enters a cycle in finite time.

For a cycle atom the two averages in (5) are \(x,h\) by §1 applied to the uniform orbit of \(\xi\). Over a common period, all the inequalities
\[
       m_{i+1}\ \ge\ m_i\lambda(\xi_{i+1})/\lambda(f_{i+1})
\]
must be equalities, since the products of means agree. By (3) no other atom can merge into this path. This rules out every nonperiodic atom. Also \(a_i\le b_i\) by (6), and equality of the averages gives \(a_i=b_i\) at every position. Choosing any atom proves the assertion. This proof of periodicity for the atoms requires only a periodic optimizer of the indicated slope, even if its horizontal decomposition also has a diffuse part.

## 6. A criterion using ordinary words

Take \(t>1\) and \(s=P(t)/\log3\), so \(s>\alpha=P(1)/\log3\). The [comparison at orders above the position entropy](moment_thresholds.md#3-interior-windows-above-the-position-entropy) gives
\[
       \sum_{n=1}^N R_n(t)
          \ \le C_t\left(1+\sum_{j=0}^N 2^{j(t-1)}M_s(2^j)\right).
                                                                    \tag{9}
\]
Indeed the terms with \(L=1\) sum to a bounded amount since only the all-singleton key can have this length. For \(L\ge2\) use the largest power \(2^{j+1}\le L\), replace \(L^t\) by at most \(4^t2^{jt}\), and sum over all heights contributing lengths at least \(2^{j+1}\). We have \(L\le2^N\) and the height weight is \(3^{-ns}\). This proves (9).

For example, a bound
\[
       M_s(l)=O\left(l^{1-t}
                    [(\log l)\log\log l]^t\right) \qquad(l\to\infty)
\]
suffices for (8). By (9), the mean of \(R_n\) on \(N<n\le 2N\) is at most \(C N^t(\log N)^t\) for large \(N\). Jensen's inequality gives a contribution of at least \(c/\log N\) to (8) on that block. Sum over dyadic \(N\). In a proper classical language one can take \(t=\tau_W,\ s=1\), so this is a criterion involving just the total canonical probability of occurring words. The logarithmic exponents alone do not settle (8).
