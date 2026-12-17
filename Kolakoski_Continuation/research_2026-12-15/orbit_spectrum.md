# Which position paths describe the classical word?

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots\), let \(\mathcal L_n\) be its set of length-\(n\) factors, and put
\[
        X_W=\overline{\{\sigma^p W:p\ge0\}},
\]
where \(\sigma\) drops one raw digit. This one-sided space has the [raw prefix metric](raw_metric.md), with distance \(1/\max(1,n)\) at a common prefix of length exactly \(n\). Write \(\rho\) for the canonical probability on the full smooth language. We study
\[
   E_W(x)=\left\{y\in X_W:\lim_{n\to\infty}
            \frac{-\log\rho[y[0:n]]}{\log n}=\frac{\log3}{x}\right\}.
\]
In this note *every length of prefix* of \(y\) must occur in \(W\). We make no assumption that \(W\) contains every smooth word.

## 1. Statements

Write \(S(p)=\sum_{j<p} W_j\) and \(c(p)=2-(p\bmod2)\). Put
\[
 \mathcal Y=\overline{\{W_p\,c(p)c(S(p))c(S^2(p))\cdots:p\ge0\}},
       \qquad \Xi=\{\xi\in\{0,1,2\}^{\mathbb N}:\pi(\xi)\in\mathcal Y\}.
\]
Here \(\pi\) is the [trit map](ray_offsets.md). In the direction of expansion, 0 follows the only child of a 1, and 1 and 2 follow the first and second child of a 2 respectively. A prefix of \(j\) trits specifies \(j\) history bits \(z\) (the seed and \(j-1\) entering colors) and a position among the \(L_j(z)\) sites after \(j\) integrations. The final color of those sites is still free.

Let \(\mathcal Y_j\) be the set of length-\(j\) prefixes. Define
\[
 a(t)=\lim_j j^{-1}\log\sum_{z\in\mathcal Y_j} L_j(z)^t
       \quad(t\ge1),\qquad R=\lim_j j^{-1}\log\max_{z\in\mathcal Y_j}L_j(z).
\]
This is \(a\) of [the restricted pressure calculation](classical_complexity.md). Each prefix here is counted just once, whereas retaining the last color would give it one or two copies. Put \(\alpha=a(1)/\log3\).

**Theorem 1.** The space \(\Xi\) is a closed shift-invariant set of trit lists. Its topological entropy is \(a(1)\). With \(h\) the entropy rate of a stationary law \(\mu\) on these trits and
\[
               c_\mu=H_\mu(T_0\mid T_{<0},\pi(T_{\ge0}))
\]
in its two-sided extension, one has
\[
  \boxed{\qquad a(t)=\max_{\mu\ {\rm ergodic}}\{h+(t-1)c_\mu\}
                          \qquad(t\ge1).\qquad}                     \tag{1}
\]
In particular the exponent \(\tau_W\) in \(\sum_{w\in\mathcal L_n}\rho[w]=n^{1-\tau_W+o(1)}\) satisfies
\[
           \boxed{\qquad \tau_W-1=
            \min_{\mu\ {\rm ergodic},\, c_\mu>0}
                    \frac{\log3-h}{c_\mu} .\qquad}                 \tag{2}
\]
This exponent loss per unit of conditional position entropy is zero exactly in the full-occurrence case. The trit process in (1) or (2) need not give a horizontally stationary law on raw rows.

**Theorem 2.** Take \(x\) equal to either one-sided derivative at \(t>1\), the right derivative at 1, or \(R\). Then
\[
 \boxed{\qquad
       \dim_H E_W(x)=\dim_P E_W(x)
         =1+\frac{\inf_{t\ge1}\{a(t)-tx\}}{x}.
                \qquad}                                           \tag{3}
\]
There is an exact-dimensional probability on this level, of the dimension shown. It can give full mass to rays having arbitrarily long two-sided extensions in the language of \(W\).

**Theorem 3.** For every \(s\ge\alpha\), let \(t\ge1\) be the unique solution of \(a(t)=s\log3\). Then
\[
          \boxed{\qquad
       \sum_{w\in\mathcal L_n}\rho[w]^s=n^{1-t+o(1)}.
                  \qquad}                                         \tag{4}
\]
At \(s=1\) this gives the exponent in (2). The [earlier proof](classical_complexity.md) covered \(s\ge1\) and a separate range \(s\le0\). Formula (4) also covers \(\alpha\le s<1\) when some smooth word is missing. We do not decide whether \(\alpha<1\).

All the assertions about the raw rays, their dimensions and the moments hold also with \(K=1W\) using the same \(a\). For **all smooth rays**, regardless of occurrence in \(W\), (3) holds with \(a(t)=\log2+\Psi(t)\), where \(\Psi\) is the [unrestricted pressure](complexity.md). This last version extends [the level at the canonical speed](raw_levels.md) to exposed high speeds and the largest speed.

## 2. The exact trit language

The \(j\)-trit words in \(\Xi\) are precisely all the \(L_j(z)\) words in the fibers of the histories in \(\mathcal Y_j\). Indeed any such prefix of bits occurs at some actual site \(p\). Every one of the positions in the expansion is available, and every path can continue indefinitely through actual children. Conversely the first \(j\) trits fix those \(j\) bits. More explicitly the trit word for position \(r\) describes the successive descendants from \(p\) to \(S^j(p)+r\). Dropping the first trit starts the description at the appropriate child of \(p\). This proves shift invariance by taking closures. Each \(p\) is itself a child, so the shift is onto. The count of \(j\)-trit words proves the entropy assertion.

One can also start with **just the one tree** over \(2^\infty\), the history of position 0. Take all shifts of the paths in this tree and close the set. This gives exactly \(\Xi\). Indeed \(S^m(1)\to\infty\), so every \(p\) is a descendant of 0. Thus the assertions concern a specified closed set even in the possible absence of recurrence. Full trit entropy forces \(\Xi\) to be the entire ternary shift since forbidding any finite trit word gives a strict entropy loss by disjoint blocks. Equivalently \(\mathcal Y\) is the entire binary shift. This is equivalent to full occurrence by [the cut argument](phase_coverage.md) and [the inverse construction](classical_complexity.md).

The maximum length is submultiplicative. Split after \(i\) integrations, then each of the intermediate letters has an allowed history for the remaining integrations. This proves existence of \(R\). We have \(a(t)-tR\in[0,\log2]\), nonincreasing by the maximum length, so \(R=\lim_{t\to\infty}a(t)/t\). The secant slopes of \(a\) are between \(\log(4/3)\) and \(\log(5/3)\) by the [seed-2 comparison](classical_complexity.md). In particular all speeds under consideration are positive.

## 3. Equilibrium on the restricted language

We detail the modification of [the trit variational theorem](trit_pressure.md) since an arbitrary concatenation of permissible words need not be permissible. For any stationary law supported on \(\Xi\), the entropy chain rule gives
\[
 j^{-1}H_\mu(T_{0:j}\mid\pi_j)\longrightarrow c_\mu,\qquad
 H_\mu(\pi_j)+tH_\mu(T_{0:j}\mid\pi_j)
                      \le \log\sum_{z\in\mathcal Y_j}L_j(z)^t.
\]
These are (2) and (4) of that proof, using only the admissible histories. Hence \(h+(t-1)c_\mu\le a(t)\).

For the converse take blocks of length \(j\) with probabilities proportional to \(L_j(\pi_j)^{t-1}\) on precisely the permissible trit words. Concatenate independent blocks and randomize their offset. This is an auxiliary stationary law on the **full** shift. Let \(v_j\) be the mean of \((\log L_j)/j\) on a block. On a subsequence take \(v_j\to v\) and a weak limit \(\mu\) of the auxiliary laws. Each finite forbidden word of length \(m\) can start at the origin with probability at most \(m/j\), since it must cross a join. Thus \(\mu\) is supported on \(\Xi\).

As in [§3 of that proof](trit_pressure.md#3-proof-of-1), the block entropy and upper semicontinuity give \(h\ge a(t)+(1-t)v\), while
\[
 H_\mu(T_0\mid T_{-m:0},\pi_m(T_{\ge0}))\ge v
\]
for each \(m\), by dropping conditioning outside a block window. Thus \(c_\mu\ge v\). This proves (1), since \(h,c_\mu\) average over ergodic components and the supports pass to almost every component.

For \(t>1\) convexity and compactness give ergodic maximizing laws with \(c_\mu\) equal to either specified endpoint of the subgradient interval. Approach \(t\) from the desired side by differentiability points. In a weak limit both entropies are at least their limits, and (1) forces equality. The component average of \(c_\mu\) is then an endpoint, so almost every component realizes it. At \(t=1\) approach from the right. Now \(h=a(1)\) in the limit, \(c_\mu\ge a'_+(1)\) by upper semicontinuity, and (1) gives \(c_\mu\le a'_+(1)\) for every maximum-entropy law. Again use components.

At \(R\) take the limit from differentiability points tending to infinity. For any stationary law \(c_\mu\le R\). The limiting law has \(c_\mu=R\) and
\[
                h\ge R+\lim_{t\to\infty}\{a(t)-tR\}
\]
by \(h\ge a(t)-(t-1)R\) on the approximants. The upper bound in (1) forces equality, also on almost every component. In all cases we have an ergodic law with
\[
            c_\mu=x,\qquad h=x+\inf_{t\ge1}\{a(t)-tx\}.             \tag{5}
\]
At \(a(\tau_W)=\log3\), (1) gives the lower bound on the ratios in (2), and (5) gives attainment, even at \(\tau_W=1\).

## 4. A mark with a fixed end time

Use the two-sided stationary extension of the law in (5). At time zero, use the digit indicated by \(T_0\) and the trits \(T_{-j:0}\) to construct the marked tile going back \(j\) generations. These tiles nest. They really occur in \(W\) since the extra trit \(T_0\) specifies the final color together with the preceding trits. Denote their lengths by \(D_j\) and their left and right arm lengths, each inclusive of the mark, by \(B_j,C_j\).

We claim
\[
 \frac{\log B_j}{j},\quad\frac{\log C_j}{j},\quad
                 \frac{\log D_j}{j}\longrightarrow x
                   \qquad\text{almost surely}.                   \tag{6}
\]
For the lower bound condition on all trits before \(-j\) and the entire history starting at \(-j\). The information of the observed \(T_{-j:0}\) under this conditional law is exactly
\[
    \sum_{i=-j}^{-1} -\log\mu(T_i\mid T_{<i},\pi(T_{\ge i})).
\]
This is the probability chain rule since, given earlier trits, the remaining bits are bijectively translated to the current site. The sum divided by \(j\) tends to \(c_\mu=x\) by the backward ergodic theorem. For each conditioning value at most \(2e^{(x-\epsilon)j}\) trit blocks give \(\min(B_j,C_j)\le e^{(x-\epsilon)j}\), by the bijection with positions. Their total conditional probability among blocks of conditional probability at most \(e^{-(x-\epsilon/2)j}\) is summable in \(j\), uniformly. This proves the lower bounds by Borel–Cantelli.

For the upper bound, with \(p>1\) the number of admissible trit words having \(D_j\ge e^{(x+\epsilon)j}\) is at most
\[
           \exp\{j[a(p)-(p-1)(x+\epsilon)+o(1)]\}.
\]
For \(x\) at a finite \(t>1\) use \(p=t\). For \(x=a'_+(1)\) choose \(p\) close enough to 1 from above. In either case the limiting exponent is strictly below \(h\). Backward Shannon–McMillan–Breiman gives probabilities at most \(e^{-j(h-\delta)}\) eventually almost surely, for \(\delta\) smaller than this gap. Summing the probabilities of the exceptions within this bound proves the result. At \(R\) use the maximum itself.

Since \(c_\mu>0\), first children of doubles have positive probability. Otherwise the first trit would be determined by the seed. Among the first \(\lfloor\epsilon j\rfloor\) trits starting at time \(-j\) there are eventually seven such choices by the ergodic theorem, subtracting two past counts. Each adds at least one site to the right. As in [the seven-tile estimate](word_entropy.md), the right arm in the resulting raw row thus has trimmed height greater than \(j-\lfloor\epsilon j\rfloor\), and at most \(j\). Its height divided by \(j\) tends to 1.

By nesting, (6) gives an infinite row on both sides. Taking the right ray \(y\) starting at the mark gives a law \(\nu\) carried by \(X_W\). Sandwich arbitrary prefixes between successive arms and use monotonicity of trimmed height. Since \(\rho[w]=3^{-H(w)}2^{-e(w)}\), with terminal length \(e(w)=0,1\), we obtain \(\nu(E_W(x))=1\).

## 5. Dimension and moments

The information of the digit and the preceding \(j\) trits divided by \(j\) tends to \(h\), by squeezing between the trit blocks of lengths \(j\) and \(j+1\). The address specifies the right arm, so (6) gives the upper local dimension bound \(h/x\). For the lower bound, apply [the one-sided comparison](raw_levels.md#4-why-missing-the-entire-left-side-costs-no-exponent). In detail, restrict to a positive-mass event on which at every sufficiently large \(j\) with a common cutoff we have
\[
         C_j\le e^{(x+\epsilon)j},\quad H(\text{arm})\ge(1-\epsilon)j,
         \quad\mu[\text{address}]\le e^{-j(h-\epsilon)} .
\]
For length \(n\ge e^{(x+\epsilon)j}\), any contributing address already gives the shortest prefix \(w\) reaching the height threshold. Its canonical probability is at most \(3^{-(1-\epsilon)j}\). Because each address has canonical probability \(1/(2\cdot3^j)\), at most \(2\cdot3^{\epsilon j}\) such addresses contribute to any one length-\(n\) prefix. Take the largest available \(j\). This gives the lower bound \((h-\epsilon-\epsilon\log3)/(x+\epsilon)\) for the restriction. Cylinder probabilities of the restriction divided by the original ones converge to a positive derivative almost everywhere for the restriction by martingale convergence. Exhaust by these events, then let \(\epsilon\downarrow0\). Thus \(\nu\) is exact dimensional of dimension \(h/x\).

For the upper estimate on the level, use the [large key in the height argument](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor). A word of length \(n\) and height \(j+3\) has an allowed key of height \(j\) with length at least \(n/28\), and a given key with its final color can serve at most \(C n\) such words. Consequently for each \(p\ge1\) their number is at most
\[
             2 Cn(28/n)^p\exp\{j[a(p)+o(1)]\}.                    \tag{7}
\]
To cover \(E_W(x)\), take \(j/\log n\) within \(\epsilon\) of \(1/x\) eventually. Sum (7) over that range, using countably many sets for the possible cutoffs in \(n\). Taking upper box bounds, sending \(\epsilon\downarrow0\) and optimizing \(p\) gives the packing upper bound (3). The lower bound was just proved.

For (4), multiply (7) at \(p=t\) by \(3^{-(j+3)s}\) and sum. The heights are \(O(\log n)\) uniformly since the trimmed derivative shortens long words geometrically. This proves the upper bound also at \(t=1\). For the reverse bound use (5) at \(t\) and exact dimensionality. For every \(\epsilon>0\) and all large \(n\), at least \(\tfrac12 n^{h/x-\epsilon}\) distinct prefixes have canonical mass at least \(n^{-\log3/x-\epsilon}\). Indeed the event with this lower bound and \(\nu\)-mass per cylinder at most \(n^{-h/x+\epsilon}\) has probability tending to one. The resulting lower exponent tends to \((h-s\log3)/x=1-t\).

The space for \(K\) adds at most the single ray \(K\), so (3) persists. For the extra length-\(n\) word the suffix of length \(n-1\) is in \(\mathcal L_{n-1}\) and has at least its canonical mass by stationarity. This suffices for (4). For the full language use all histories, the same height estimate and the full variational formula. This completes the proofs.

The [finite verification](verify_orbit_spectrum.py) tests the path language, the change of mark to subblocks, and the two arm counts against literal pieces of \(W\). A finite search can establish membership of histories. It cannot establish permanent absence.

For a constant-factor lower bound in (4), a cylinder measure at \(s=\alpha\), and a second range of orders from the entropy of the keys, see [the threshold estimates](moment_thresholds.md).
