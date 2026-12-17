# Removing a length ratio from the spectral criterion

15 December 2026

The [phase graph estimate](phase_gap.md) uses the smallest and largest normalized seed-2 lengths to control a change of measure. The following sharpening removes the largest length entirely. It works at the increasing ranks of the [spectral counting test](phase_rank.md) as well.

Keep the notation of those proofs. Thus \(q=3/2\), \(r\) is the component entropy, \(p\) the splitting probability, \(W_j=L_j(2,\phi)/q^j\), \(c_m=\min W_m\), and \(A_j\) the canonical mean square of the digit-sign average on the containing \(j\)-tile. The phase gap \(\delta_{h,i}\) is one minus eigenvalue number \(i\) in decreasing order on the odd subspace of the four-arrow phase walk.

**Theorem.** Under nonergodicity of the canonical law, for every fixed \(m\ge1\) and \(0\le b<r\),
\[
 \boxed{\displaystyle
 \limsup_{h\to\infty}\delta_{h,\lfloor e^{bh}\rfloor}
 \ \le\ \frac{95}{32c_m}(A_m-A_\infty).} \tag{1}
\]
Here \(b=0\) gives the single largest adjacency eigenvalue. We can take \(b=\log q\) by the strict entropy comparison. The point is that the squared norm and the cost of the likelihood comparison acquire the **same factor** \(p\). The result needs an asymptotic lower bound on a gap to imply ergodicity. Such a lower bound remains open.

## Remote phases and local component information

Take \(C_h(\phi)=B_h(2,\phi)Y_h(2,\phi)\), with \(Y_h\) as in the spectral counting proof. For the one-dimensional version take \(Y_h=1\). Its squared norm is always \(B_h(2,\phi)^2\). Set \(r_j=W_j/W_m\) for \(j\ge m\). The length at height \(j\) is determined by the first \(j-1\) colors. Index the filtration accordingly, with \(\mathcal F_j=\sigma(\phi_1,\ldots,\phi_{j-1})\). For any fixed \(j\ge m\) and bounded \(\mathcal F_j\)-measurable function \(f\),
\[
 \lim_{h\to\infty} E_\phi r_h f\,\|C_h\|^2
     = p\,E_\phi r_j f . \tag{2}
\]
Here \(E_\phi\) is for fair phases. Indeed the left expectation before taking the limit is
\[
 2E_\rho\left[
   \mathbf1_{\{\text{seed at }h=2\}}\frac{f}{W_m}\,B_h^2\right].
\]
The factor multiplying \(B_h^2\) is bounded uniformly in \(h\) for fixed \(m,j\). We can replace \(B_h^2\) by \(B^2\) in \(L^1\) with vanishing error, then approximate \(B^2\) by a bounded function of the initial digit and finitely many initial trits. Once \(h-j\) exceeds their number, the remaining factor depends on disjoint trits. Indeed the top \(j\)-tile is recovered by undoing \(h-j\) integrations, and its marked input uses only trits starting at \(h-j\). The initial digit and the trits are independent under \(\rho\). Thus the limiting factor from the label is \(E_\rho B^2=p\). The remaining expectation, including the factor 2, is \(E_\phi r_h f=E_\phi r_j f\) by the length martingale. This proves (2). In particular
\[
 E_\phi\|\sqrt{r_h}C_h\|^2\longrightarrow p .
\]

## The leading endpoint on an edge

Use either \(\psi=g_2\phi\) or \(\psi=g_1g_2\phi\), and \(t_j=W_j(\psi)/W_m(\psi)\). The two compatible families of probability densities \(r_j,t_j\) on fair phase prefixes define probability laws \(P,Q\) on infinite phase lists. Under \(P\), the prefix likelihood ratio \(t_j/r_j\) is a nonnegative martingale. In fact for any cylinder at level \(j\), integrating it against this ratio gives its \(Q\)-probability, which is unchanged at later levels. Thus
\[
 f_j=(1-\sqrt{t_j/r_j})_+^2
\]
converges in \(L^1(P)\) by martingale convergence and boundedness. This does not require the likelihood ratio itself to converge in \(L^1\).

First replace \(f_h\) by the fixed prefix function \(f_j\) in \(E_\phi r_h f_h \|C_h(\phi)\|^2\). The error is bounded by \(E_P|f_h-f_j|\) since \(|B_h|\le1\). Use (2) and then let \(j\) increase to obtain
\[
 E_\phi(\sqrt{r_h}-\sqrt{t_h})_+^2 \|C_h(\phi)\|^2
 =p E_\phi(\sqrt{r_h}-\sqrt{t_h})_+^2 +o(1).
\]
Interchanging the endpoints gives the corresponding identity with \(C_h(\psi)\) and the opposite positive part. For this interchange the map on each finite phase set is a permutation respecting truncation, so (2) applies in the new coordinates.

In the difference of \(\sqrt{r_h}C_h(\phi)\) and \(\sqrt{t_h}C_h(\psi)\), the term
\(\sqrt{\min(r_h,t_h)}(C_h(\phi)-C_h(\psi))\)
tends to zero in mean square by the pair comparison in the counting proof. The other term uses the vector at the endpoint with the larger likelihood. The two positive-part identities therefore give
\[
 E_\phi\|\sqrt{r_h}C_h(\phi)-\sqrt{t_h}C_h(\psi)\|^2
 = p\,E_\phi(\sqrt{r_h}-\sqrt{t_h})^2+o(1).
\]
Use (7) of the phase graph proof. For the two edges the upper limits are at most \(6p u^2\) and \(48.6p u^2\), where \(u^2=(A_m-A_\infty)/(8c_m)\). By the triangle inequality the total normalized graph energy has upper limit at most \(95p u^2/4\). The rank truncation in the counting proof still loses \(o(1)\) in squared norm since \(m\) is fixed. Dividing by the limiting squared norm \(p>0\) proves (1).

## Carrying a finite interval bound far above the enumerated heights

A calculation bounding **all** smooth intervals improves the input to (1). Use \(h_0,Q,M\) from a completed [positive-prefix search](smooth_bound.md). Write \(\epsilon=1/Q\) and \(K=M/Q\). Every \(j\)-tile with \(j\ge h_0\) satisfies
\[
 |D_j^*|\le\epsilon L_j+K . \tag{3}
\]
Indeed it is a string of complete \(h_0\)-tiles. For the required top extension choose either the two-start fixed row or its digit complement to start with the prescribed seed, then integrate with the prescribed colors. This gives a smooth one-sided extension at every intervening row. No charge for a partial tile is needed.

For \(m\ge h_0\), summing the squares of (3) divided by the lengths gives
\[
 A_m\le\epsilon^2+(2\epsilon K+K^2)q^{-m}. \tag{4}
\]
The sums of lengths and of units are \(2\cdot3^m\) and \(2^{m+1}\) respectively, and \(1/L_m\le1\). The seed-2 minimum length at a starting height \(j_0\ge h_0\) is available by enumeration. From a lower bound \(l_j\) for this minimum, put
\[
 l_{j+1}=\left\lceil \frac{3-\epsilon}{2}l_j-\frac K2\right\rceil.
\]
This is valid because the next length is \((3L_j+D_j^*)/2\). Thus \(c_m\ge l_m/q^m\) while \(l_m>0\).

The [rational check](slope_consequences.py) uses \(m=120\) for (4) to make the additive term small. The last column of the [summary](data/slope_summary.csv), divided by \(10^{12}\), is an outward-rounded upper bound under nonergodicity on the limsup in (1). The numerical height 120 is used for a **bound** on the tile variance and minimum length. No phase graph or full dictionary at level 120 was enumerated. Nor do these numbers constitute lower bounds on any later gap.

Using \(m=30\) directly, the [new length enumeration](phase_gap.md) gives a strict upper bound
\[
 \frac{95\cdot 3^m}{32\cdot 2^m\cdot95689}
       \frac{13612731398784476}{2^{30}\cdot3^m}
   <3.6632\cdot10^{-7}
\]
on the limsup in (1) if the canonical law is nonergodic. Using the height-28 interval search and \(m=120\) in the last paragraph gives the smaller bound \(9.0164\cdot10^{-8}\). Both apply also to the eigenvalue of rank \(\lfloor(3/2)^h\rfloor\) in increasing gap order. The former check is in [verify_phase.py](verify_phase.py), the latter in [slope_consequences.py](slope_consequences.py).

[The information comparison](phase_information.md) gives an alternative bound in terms of \(I_{m+1}-I_m-J\). It uses the simultaneous contributions of disjoint \(22\) and \(212\) endpoint pairs and also gives a liminf test for regularity.
