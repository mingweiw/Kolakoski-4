# A logarithmic saving for the coverage of heights

16 December 2026

A small change in how one counts the last observation improves the [bound on low-repetition bands](many_bands.md). With one copy per address, the expected total harmonic credit through height \(T\) in the nonergodic case is at most of order
\(\log\log T/\log\log\log T\). Thus a mean credit of just \(1/\log h\) over all large heights in an expanding observation would already prove canonical ergodicity.

All logarithms are natural. Put \(D_h=2\cdot3^h,\ q=3/2,\ \Lambda=\log 3/\log q\). On a nonempty finite interval \(I\) in any smooth hierarchy, sample a uniform site \(x\). Its \(h\)-address \(z_h\) gives the marked oriented \(h\)-tile, equivalently the digit and first \(h\) trits. Write
\[
 m_h=\min_{\substack{J\subset I,\ x\in J\\1\le |J|\le D_h}}
 \frac{D_h}{|J|}\#\{y\in J:z_h(y)=z_h(x)\},
\]
using contiguous intervals. For any deterministic \(R_h\ge1\) with \(\log R_h=o(h)\), define
\[
 w_h=\min(1,R_h/m_h),\qquad
 Q_T=\sum_{h=1}^T w_h/h,\qquad
 A_T=1+\sum_{h=1}^T R_h/h.
\]

## The bound

**Theorem.** If the canonical horizontal law \(\rho\) is nonergodic, then for each \(0<c<1/\log\Lambda\),
\[
 \boxed{\qquad
 \sup_I E_I\big[\exp(c Q_T\log(1+Q_T))\big]\le C_{c,R} A_T .
 \qquad}                                                     \tag{1}
\]
Here the supremum ranges also over the hierarchies. In particular
\[
 \limsup_{T\to\infty}
 \frac{\log\log A_T}{\log A_T}\ \sup_I E_I Q_T
 \ \le\ \log\Lambda.                                         \tag{2}
\]
For every \(b>\log\Lambda\) one also has
\[
 \lim_{T_0\to\infty}\sup_I
 \Pr_I\left\{\exists T\ge T_0:
 Q_T>b\,\frac{\log A_T}{\log\log A_T}\right\}=0 .              \tag{3}
\]
The cap can be irregular. A collection of tall isolated spikes is charged by its harmonic mass. For some examples, the upper bounds on the mean, with arbitrary fixed slack in the coefficient, are

| Cap \(R_h\) at large \(h\) | Bound divided by \(\log\Lambda\), up to a factor \(1+o(1)\) in the upper limit |
|---|---|
| \(1\) | \(\log\log T/\log\log\log T\) |
| \((\log h)^a,\ a>0\) | \((a+1)\log\log T/\log\log\log T\) |
| \(h^a,\ a>0\) | \(a\log T/\log\log T\) |
| \(h^{a\log\log h},\ a>0\) | \(a\log T\) |

The last line is useful only while the bound improves on the trivial one. For the table, apply (2) to the elementary growth estimates for \(A_T\). In the last line one can bound the sum below using \(T/2\le h\le T\), and above by the largest cap times the harmonic sum.

## What can be tested

On any \(D_N\)-interval take the grid of aligned \(D_h\)-blocks, \(h\le N\). In each block \(B\), let
\[
 c_h(B)=D_h^{-1}\sum_z\min(R_h,n_z(B))
\]
where \(n_z\) counts the \(h\)-address \(z\). At a site of \(B\) credit \(\min(1,R_h/n_{z_h}(B))\). This is at most \(w_h\) and averages to \(c_h(B)\) on the block. Thus (2) applies to the harmonic sum of the **mean block credits** for \(h\le T\le N\), uniformly even as \(N\) and the row vary. At cap one these are just proportions of distinct addresses. In particular, a sequence of observations with \(T\to\infty\) and a fixed positive multiple of \(1/\log h\) as a lower bound on the mean credits at each \(3\le h\le T\) contradicts (2). One may also use the site counts directly in (1)–(3). No independence of observed blocks is required.

Here is another form giving a divergence test. At cap one and every \(\epsilon>0\), with the start \(h_0\) large enough to make the logarithms positive,
\[
 \sup_I E_I\sum_{h\ge h_0}
 \frac{w_h}{h\log\log h\ (\log\log\log h)^\epsilon}<\infty.    \tag{4}
\]
Apply partial summation to (2) with \(u=\log\log T\). The boundary term is bounded and the integral at infinity is dominated by a constant times
\(\int du/[u(\log u)^{1+\epsilon}]\). The analogous statement for aligned credits stops at \(N\).

These are tests for **ergodicity of \(\rho\)**. None gives the required empirical lower bound. Transferring typical behavior to the prescribed Kolakoski word is a further issue, addressed for example by [the full-address tightness condition](../entropy/Half_Depth.md).

## Measured coverage

The [block table](data/harmonic.csv) gives all 650 aligned histograms for \(1\le h\le N\le25\), separately in both starting conventions. Across all aligned blocks of a fixed height, count the sites whose address has exactly \(j\) copies within its own block. Call this number \(H_j\). Then
\[
       \overline c_{h,R}=D_N^{-1}
                         \sum_{j\ge1}\frac{\min(j,R)}j H_j.
\]
The last two columns below divide the harmonic total \(\sum_{h\le N}\overline c_{h,R}/h\) by \(\sum_{h\le N}1/h\). The first numerical column uses cap one. All rows here use \(W\).

| \(N\) | Smallest mean over heights | Normalized total at cap 1 | At cap 2 |
|---:|---:|---:|---:|
| 8 | 0.580780369 | 0.775608874 | 0.978436871 |
| 12 | 0.628124288 | 0.759127688 | 0.969785365 |
| 16 | 0.632737532 | 0.749281361 | 0.963855584 |
| 20 | 0.631550687 | 0.741852629 | 0.959458781 |
| 22 | 0.632035511 | 0.739071201 | 0.957865139 |
| 23 | 0.632004463 | 0.737814747 | 0.957141211 |
| 24 | 0.632000529 | 0.736643213 | 0.956466053 |
| 25 | 0.632001222 | 0.735544865 | 0.955834997 |

At \(N=25\), among all 25 heights the smallest mean at cap one occurs at height 10. It is \(535487436365/847288609443\) in \(W\) and \(535487435831/847288609443\) in \(K\). At cap two the minimum occurs at height 25 in both and equals \(1518874443911/1694577218886\). These are finite tests for the aligned version of the criterion. The limiting lower bound in the previous section remains unproved.

[The scanner](harmonic.cpp) counts copies of each complete oriented tile in a physical block. Every offset of that tile gets the same number. The two partial tiles at the ends contribute a suffix and a prefix of their offset lists. These can overlap when they have the same type. For \(K\), replace the last site of the \(W\) block by its predecessor at the other end. At the initial block the new address is the all-singleton site with digit 1. [The verification](verify_harmonic.py) checks the cap identities, the block extrema, the site totals, both overlaps with the global and half-height scans, and a reconstruction from raw digits and run positions through depth 11.

## Proof

Fix \(\lambda>1,\ 0<a<1,\ S>\lambda\Lambda\) and an integer \(d\) with \(a\lambda^d>S\). Put \(b_i=\lambda^i,\ s_i=\lceil S b_i\rceil\), \(i\ge0\). Use the [localization lemma, equation (3)](many_bands.md) with a length exponent slightly larger than \(\log3\) and below \(S\log q/\lambda\). It supplies \(\theta>0\) and flags \(F_i=B_i\cup E_i\) with the following properties.

* A site with \(m_h\le e^{\theta h}\) for any integer \(b_i\le h<b_{i+1}\) has flag \(F_i\). This implication is pointwise on smooth hierarchies.
* \(B_i\) uses only trits \(\lfloor a b_i\rfloor+1,\ldots,s_i\) and \(\sum_i\rho(B_i)<\infty\).
* \(E_i\) uses at most the \(s_i\)-address and \(\rho(E_i)\le C_0 e^{-c_0 b_i}\).

One can take finitely many early flags to be certain. Within each class modulo \(d\) the \(B_i\) are independent under \(\rho\), after ignoring a fixed initial segment. Write \(Z=\sum_i1_{F_i}\). For any \(c_1<1/d\) and all sufficiently large integers \(t\),
\[
 \rho\{Z\ge t\}\le\exp(-c_1 t\log t).                         \tag{5}
\]
Indeed, fix small \(\eta>0\). The probability of \(\eta t\) or more \(E_i\)'s is at most the tail sum of their probabilities starting at \(\lceil\eta t\rceil-1\). Otherwise one of the \(d\) classes must have at least \((1-\eta)t/d-O(1)\) occurrences of \(B_i\). The factorial bound \(\mu^l/l!\) for \(l\) occurrences in a class of total mean \(\mu\) proves (5) on taking \(\eta\) small enough.

Use the earlier flags visible at a last height \(h\),
\[
 Z_h=\sum_{i:\ s_i\le h}1_{F_i}.
\]
This is readable from \(z_h\). There exists a constant \(C_1\ge1\) for which **on every physical interval**
\[
 Q_{h-1}+1\le C_1+(\log\lambda) Z_h .                          \tag{6}
\]
In fact a flagged band costs at most \(\log\lambda+O(1/b_i)\), with a summable error. Among the bands meeting heights below \(h\), only a bounded number have \(s_i>h\). In unflagged bands \(w_j\le e^{-\theta j/2}\) for large \(j\), by the assumption on the cap. These contributions together cost a constant.

For any \(h\)-address event \(A\) of canonical probability \(p\) and \(0<u\le1\), the covering estimate [(6) for a final hit](many_bands.md) gives
\[
 \Pr_I\{A,\ w_h\ge u\}\le\min(1,2R_h p/u).
\]
Integration over \(u\), splitting at \(p\), yields
\[
 E_I[1_A w_h]\le 2R_h p(1+\log(1/p)),                          \tag{7}
\]
with the zero case understood by continuity. For fixed aligned blocks and the site credit defined above the right side can simply be \(R_h p\).

Set \(F(x)=\exp(c x\log(1+x))\) for \(x\ge0\). Choose parameters so that \(c\log\lambda<c_1<1/d\). This is possible since with \(\lambda\downarrow1,\ a\uparrow1,\ S\downarrow\Lambda\) and the least allowed \(d\), \(d\log\lambda\) approaches \(\log\Lambda\). By convexity and \(w_h\le1\),
\[
 F(Q_h)-F(Q_{h-1})
 \le (w_h/h)F'(Q_{h-1}+1).
\]
On \(Z_h=t\), (6) bounds the derivative by \(F'(C_1+t\log\lambda)\), whose logarithm is \((c\log\lambda+o(1))t\log t\). Use (7) on each such event. Its \(p\) is at most the tail in (5), and \(p(1+\log(1/p))\) is increasing on \([0,1]\). The resulting series over \(t\) converges with a bound independent of \(h,I\). Therefore
\[
 E_I[F(Q_h)-F(Q_{h-1})]\le C_2 R_h/h.
\]
Summing proves (1). The factor \(1/h\) on the last observation is what replaces the earlier charge for all \(T\) possible last heights.

Jensen's inequality gives (2). For (3) choose \(c\) with \(cb>1\) and \(c<1/\log\Lambda\). Group the horizons by \(2^n\le A_T<2^{n+1}\), skipping empty groups. Every group is finite because \(R_h\ge1\). Apply (1) at the largest horizon in a group and the smallest threshold \(b n\log2/\log(n\log2)\) in its budget range for large \(n\). The probability for the group is at most \(C\,2^{-(cb-1+o(1))n}\). Sum the tail beginning at \(\lfloor\log_2 A_{T_0}\rfloor\). This proves the uniform assertion, including horizons chosen after inspecting the site.
