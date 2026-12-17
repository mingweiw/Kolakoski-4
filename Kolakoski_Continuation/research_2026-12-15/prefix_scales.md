# What can be missed by testing only every third size?

17 December 2026 · Proposed proof with rational comparisons

The prefix lengths \(D_N=2\cdot3^N\) leave a large gap between successive measurements. Simply embedding an arbitrary prefix in the next tested one can lose a factor of three. For concentration on sets of small canonical measure, the self-description of the Kolakoski word nearly removes that loss.

Use the [defect](prefix_defect.md) of a family of limiting prefix laws. Write \(\delta\) for the defect at lengths \(D_N\) and \(d\) for the defect at **all** lengths. Thus \(d\ge\delta\). Let \(q=3/2\) and \(S(n)=\sum_{i<n}W_i\), where \(W=221121\ldots\). Call the canonical law \(\rho\) balanced in this note if almost every horizontal ergodic component has mean digit \(q\). Equivalently every stationary probability absolutely continuous with respect to it has mean \(q\). This is the condition \(J=0\) of the [speed proof](speed.md). Canonical ergodicity suffices.

**Theorem.** We have
\[
 \boxed{\qquad
      d\ \le\ \frac{C\delta}{1+(C-1)\delta}\ ,
       \qquad C=
        \begin{cases}
           1.00723 & \text{always},\\
           1.00463 & \text{if balanced}.
        \end{cases} \qquad}                                         \tag{1}
\]
Equivalently the increase in the odds is at most the given factor. The weaker factors \(1.00788\) and \(1.00496\) use only the single-step digit bound at height 35.

In the balanced case, let \(d_*\le d\) be the supremum of singular masses of individual limiting prefix laws at arbitrary lengths. Then
\[
 \limsup_{n\to\infty}\left|\frac{\#_2(W[0:n])}{n}-\frac12\right|
             \le \frac{d_*}{56000}.                              \tag{2}
\]
If \(d_*<1\), **the same constants work at every fixed number of iterations**,
\[
      1-d_* \ \le\ \liminf_{n\to\infty}\frac{S^h(n)}{q^h n}
      \ \le\ \limsup_{n\to\infty}\frac{S^h(n)}{q^h n}
      \ \le\ \frac{1}{1-d_*} \qquad(h\ge1).                        \tag{3}
\]
The order matters. The length threshold may depend on \(h\). Under ergodicity \(d_*=d\).

## 1. Two endpoints before using the run structure

Take lengths \(n_i\to\infty\) with \(D_{N_i}\le n_i<D_{N_i+1}\) and \(n_i/D_{N_i}\to x\in[1,3]\). By compactness pass to simultaneous limiting prefix laws at these three lengths, denoted by \(\mu_-,\nu,\mu_+\) in length order. As inequalities of measures,
\[
                       \mu_-\le x\nu\le3\mu_+ .
\]
Indeed these hold for the corresponding unnormalized prefix sums before taking limits, with one common padding of the infinite word. Testing any small set \(E\) on the right and its complement on the left gives
\[
        \nu(E)\le \min\left(1-\frac{1-\mu_-(E)}x,\frac{3\mu_+(E)}x\right).
\]
Let \(\rho(E)\downarrow0\), uniformly over these triples. Maximizing the limiting right side in \(x\) gives
\(d\le3\delta/(1+2\delta)\). This argument uses only nesting. In what follows assume \(0<d<1\), \(\delta<1\), since the other cases are settled by this estimate.

## 2. Transport of a small set

Recall the [unnormalized run derivative](eigenlaws.md#1-a-linear-run-derivative) \(A\) on finite stationary measures. It retains the sites at the start of a run and reads the row of run lengths at those sites. Write \(B\) for integration with a fair entering color, summed over the whole initial run. Then
\[
  A\rho=\rho/q,\quad B\rho=q\rho,\qquad
  BA\lambda=(\lambda+\bar\lambda)/2,\qquad
  \int x_0\,d(A\lambda)=\|\lambda\| ,                             \tag{4}
\]
where the bar denotes digit complement and \(\|\lambda\|\) is total mass for a positive measure.

Use the same subsequence as in §1. Set \(n_{i,0}=n_i\) and \(n_{i,j+1}=S(n_{i,j})\) forwards. Backwards choose the largest preimage with sum at most the given endpoint. This misses by at most one. For each fixed finite list of integers \(j\) pass to simultaneous limits \(\Lambda_j\) of the row sums up to \(n_{i,j}\) divided by **\(n_i q^j\)**. They are finite stationary measures, \(\Lambda_0=\nu\), and
\[
                          q A\Lambda_{j+1}=\Lambda_j .              \tag{5}
\]
The run lengths of \(W\) give this equality. For every fixed test cylinder only a bounded number of end sites can be wrong. Include also the limiting probability \(\mu_m\) at \(D_{N_i+m}\) for every fixed integer \(m\), using a diagonal subsequence.

Take a shift-invariant event \(E\) with \(\rho(E)\) small. Split \(\Lambda_0=\eta_0+\xi_0\) by restricting to \(E\) and its complement. We can split the entire list in (5) into two positive stationary lists obeying the same equation. Moreover \(\eta_j\) is carried by a Borel set \(E_j\) with \(\rho(E_j)\le c_j\rho(E)\) for constants depending only on \(j\).

* Forwards, take the event that the parent row read at the containing run belongs to the current event. It is invariant because the parent event is invariant. Integrating over that event at run starts gives the required derivative. Its canonical mass is at most \(2/q\) times the current mass by (4) and the maximum run length two. Repeat.
* Backwards, apply \(qA\) to each part separately. A carrying set for the first part is the event that one of the two integrations at a run start belongs to the previous carrying set. Its canonical mass is at most \(2q\) times the previous mass, by the fair-color formula for \(B\rho\), even counting just the first site of the run. The two parts may overlap after differentiation. Only domination of the transported part is needed.

To approach the supremum defining \(d\), one may require that \(\xi_0\ll\rho\). Indeed take laws approaching \(\Delta_M\) as \(M\to\infty\) in [equation (1)](prefix_defect.md). Use a carrying null set for their singular part together with the event where their density exceeds \(M\). These sets are invariant after choosing invariant versions. One can saturate the singular null set by all integer shifts, and use an invariant version of the density by discarding an invariant null set. They have canonical mass at most \(1/M\) and \(\eta_0\)-mass tending to \(d\). Then \(\xi_j\ll\rho\) for all \(j\). In the backward direction use \(A\rho=\rho/q\). In the forward direction use \(\xi_{j+1}\le2BA\xi_{j+1}=2B\xi_j/q\) and \(B\rho=q\rho\).

## 3. Numerical bounds for the transport

For any positive list in (5), there are bounds
\[
          a_j\|\eta_0\|\le\|\eta_j\|,
           \qquad \|\xi_j\|\le b_j\|\xi_0\|.                       \tag{6}
\]
Here \(a_0=b_0=1,\ a_{-j}=1/b_j,\ b_{-j}=1/a_j\) before any balanced improvement. There are two choices for positive \(j\).

* With \(\epsilon=1/84000\), use \(a_j=(1-\epsilon)^j,\ b_j=(1+\epsilon)^j\). In fact every smooth stationary probability has mean digit in \(q\pm1/56000\) by averaging the [height-35 bound](fixed_cost.md#height-35-for-arbitrary-smooth-intervals) over intervals of increasing length. Apply the last identity of (4) at each step.
* Use \(a_j=.9999(l/q)^j,\ b_j=1.0001(u/q)^j\), where \(l=1.499984389662743,\ u=1.500015600271525\). These follow from [the long-interval estimate (5)](four_thirds.md#4-a-sharper-estimate-for-long-starting-segments). For a finite stationary measure \(\lambda\), mark all \(j\)-cuts. Their intensity is \(\|A^j\lambda\|\) by successive run induction. The integral over those marks of the length of the next \(m\) tiles is \(m\|\lambda\|\), since every physical site is covered exactly \(m\) times. Bound this length between \(.9999(m-190990)l^j\) and \(1.0001(m+190990)u^j\), divide by \(m\) and let \(m\to\infty\). Now \(A^j\eta_j=q^{-j}\eta_0\) and likewise for \(\xi\). This proves (6), including the reverse direction by reversing the comparison.

When balanced, every \(\xi_j\) has mean \(q\) after normalization. Consequently all its masses are identical. **After** forming the negative-index bounds one can set \(b_j=1\) on both sides, keeping \(a_j\) unchanged.

## 4. Interlacing geometric sizes and actual iterates

The [integer verifier](verify_prefix_cover.py) proves that for every real \(v>0\) there are integers \(|j|\le400,\ m\) with
\[
                    b_jv<3^m q^{-j}<C a_jv .                       \tag{7}
\]
It suffices to cover \(1\le v\le3\), since multiplying by three adds one to \(m\). For each \(j\), take the unique power with \(b_j\le3^m q^{-j}<3b_j\) and also the next power. Form the open intervals
\[
 \left(\frac{3^m q^{-j}}{C a_j},\ \frac{3^m q^{-j}}{b_j}\right).
\]
Round inward on the grid \(10^{-14}\) by exact fractions. Starting at 1, among intervals whose left end is strictly smaller than the current point, go to the farthest right end. Success means passing strictly beyond 3. Here are the full comparisons.

| Bounds | Balanced assumption | \(C\) | Intervals used | Largest \(|j|\) used |
|---|---|---:|---:|---:|
| Single step | no | 1.00788 | 404 | 285 |
| Single step | yes | 1.00496 | 490 | 328 |
| Long intervals | no | 1.00723 | 414 | 290 |
| Long intervals | yes | 1.00463 | 523 | 335 |

Now choose a sequence of limiting laws, each with its own list as above, and events approaching \(d\) as in §2. Pass further so that the associated ratios \(x\) converge to \(x_*\in[1,3]\). Apply (7) **once** to
\[
                    v=x_*\frac{1-d}{1-\delta}.
\]
For this fixed \(j,m\), \(\Lambda_j\) and \(r\mu_m\), \(r=3^m q^{-j}/x\), are ordered as measures, since both come from nested prefixes with the same normalization. Use a subsequence on which the order is fixed.

If \(\Lambda_j\ge r\mu_m\), testing the complement of \(E_j\) gives \(b_j\|\xi_0\|\ge r(1-\mu_m(E_j))\). In the limit the left side tends to \(b_j(1-d)\), and the lower limit of the right side is at least \(3^m q^{-j}(1-\delta)/x_*\). This contradicts the strict left inequality of (7). Thus along the other order, testing \(E_j\) gives \(a_j\|\eta_0\|\le r\mu_m(E_j)\). Consequently
\[
        a_j d\le (3^m q^{-j}/x_*)\delta
              \le C a_j\frac{1-d}{1-\delta}\,\delta .
\]
This proves (1). The carrying sets can have very large constant multipliers. They tend to zero in canonical mass because the chosen time is fixed.

## 5. What a positive observed fraction would buy

In the balanced case split each limiting probability into its absolutely continuous and singular parts. Both are stationary. The first has mean \(q\) when nonzero, and the second has mean within \(1/56000\) of \(q\) after normalization. This proves (2).

For (3), \(A\) preserves both measure classes by (4) and the carrying set argument. Therefore in (5) the absolutely continuous masses are exactly equal at all times. If \(s_0,s_h\le d_*\) are the singular fractions of the two normalized limits, any subsequential limit of \(S^h(n)/(q^hn)\) equals
\[
                              (1-s_0)/(1-s_h).
\]
This gives (3) directly. In particular if \(d_*<1\), the log growth error at fixed \(h\) stays bounded by a constant independent of \(h\) in the length limit. The [long-chain speed](eigenlaws.md#4-what-this-says-about-ordinary-density) then equals \(\log q\) uniformly over starting lengths. Indeed take a long fixed block of \(h\) steps, apply (3) past a fixed length threshold and divide the bounded log error by \(h\). The steps before that threshold and the last incomplete block have negligible weight in a sufficiently long chain.

For example, suppose the [joint test](adaptive_pairs.md) at fixed global cap \(B\) and local height tending to infinity succeeds on a fraction with lower limit \(p>0\) on \(D_N\). Its positive upper limit implies canonical ergodicity. Its positive **lower** limit implies \(\delta\le1-p\) by [the no-pass bound](prefix_defect.md#searching-for-a-passing-height), since the global height also diverges. Thus (3) would follow with lower constant at least \(p/(p+C(1-p))\). If the lower limit can be made arbitrarily close to one by varying the fixed cap, all canonical word frequencies follow. No such asymptotic lower bound has been established here.
