# A finite bound on canonical digit variance from the mesh

15 December 2026

Use a [piecewise quadratic potential](mesh.md) on a finite range of heights, including the change from fair keys to length-weighted sampling. This gives certified estimates of the mean squared digit-sign average of a tile at heights well beyond enumeration. It also gives a threshold in the [spectral counting criterion](phase_tail.md).

## 1. A uniform estimate after a specified height

Write \(q=3/2,\ \rho=2/3\). For successive integrations from seed 2 with fair colors, use the length \(L_j\), discrepancy \(d_j\), total \(C_j=\sum_{i=0}^j d_i\), \(x_j=d_j/(3L_j)\). Take a fixed-charge stack of height \(h\) with coefficients \(\beta,K_s\) in [the integer estimate](growth.md), and set \(p=h+1\). At all \(j\ge h+1\),
\[
                  |C_j|\le\beta L_{j-h}+K_s+|C_{j-p}|.
\]
Also \(|C_j|\le 6 L_j\) always. Indeed \(L_3\ge3\), by expanding the first three levels, and a smooth word of length \(l\ge3\) expands to at least \(l+\lfloor l/3\rfloor\ge 6l/5\). The bound holds through the first three levels by monotonicity, and then follows by induction.

Use a completed length-based search of height \(h_0\), scale \(Q_0\) and peak \(M_0\), setting
\[
 e=M_0/Q_0,\qquad a=q-1/(2Q_0),\qquad c=e/(2(a-1)).
\]
On complete tiles \(j\ge h_0\) it gives \(|d_j|\le L_j/Q_0+e\). From \(L_{j+1}\ge aL_j-e/2\) it follows that \(L_{j-i}\le a^{-i}L_j+c\) when \(j-i\ge h_0\). For any integer \(v\ge1\) with \(j-vp\ge h_0\), iteration gives
\[
     \frac{|C_j|}{L_j}\le b_0+b_1/L_j,\quad
     b_0=\beta\sum_{i=0}^{v-1}a^{-h-ip}+6 a^{-vp},\qquad
     b_1=vK_s+(v\beta+6)c.                                      \tag{1}
\]
Take \(v=4\) at height 12 and \(v=2\) at height 33. Starting from the measured minimum over all seed-2 tiles at height 30, propagate an integer lower bound \(\ell_j\) by taking the ceiling of the best available lower recurrence from the length-based searches at heights 12 and 28. The resulting bound grows. For an integer \(J\) with \(J-1\ge\max(30,h_0+vp)\), use \(\ell=\ell_{J-1}\) for every \(j\ge J-1\).

## 2. Using the finite one-step bound

Use the mesh parameter \(K\), cap \(b\), potential \(W\) with minimum subtracted, gain \(g\), coordinate bounds \(H_u,H_y\) and range bound \(H\) from [the grid calculation](mesh.md). The radius \(r\) in this finite version has its own reciprocal in the [results](data/finite_energy.csv). Put
\[
 \eta=\frac{b_0+b_1/\ell}{3rK},\quad
 z_0=\min\left(\eta,\frac{1/Q_0+e/\ell}{3rK}\right),\quad
 \delta=\frac{r}{K(1-r)}+\frac1{2rK\ell}.
\]
The [integer and rational check](finite_energy.py) requires
\[
         \eta\le 1-r,\qquad z_0\le\min(1/K,b),\qquad
                    (1+r)\eta+\delta\le1.                        \tag{2}
\]
At all \(j\ge J-1\) the final sign can align \(d_j\) with \(C_{j-1}\), so \((|C_{j-1}|+|d_j|)/(3rK L_j)\le\eta\), by (1) applied to that choice. This and the length-based bound give \(|d_j|/(3rK L_j)\le z_0\), hence \(|x_j|\le r\).

For \(j\ge J\) the [mesh coordinates](mesh.md) satisfy \(u\le\rho\eta/(1-r)\le\rho\). In the first coordinate the next-state error relative to \(\rho|u\pm y|\) is at most \(\rho r/(1-r)\). The second coordinates differ from their average by at most \(\delta\). In fact the difference in their numerators is at most three in absolute discrepancy, and the next lengths differ by at most \(2qr L_j\). Use \(z_0\le1/K\) for the length correction and \(\ell\) as a lower bound in the first correction. By the aligned next state and (2), \(\rho(u+y)+z\le(1+r)\eta+\delta\le1\), where \(z\) is the average of the next second coordinates. Thus the entire comparison is inside the verified mesh domain.

Write \(W_j=W(u,y)\). Conditional on the first \(j-1\) colors, apply (2) of the mesh calculation at exponent one in the length tilt:
\[
     y^2+E[(1+x_j)W_{j+1}\mid\mathcal F_{j-1}]
           \le W_j+\theta_*,\qquad
     \theta_*=g+H_u\frac{\rho r}{1-r}+H_y\delta+H r.               \tag{3}
\]
This is finite, with no asymptotic error. Multiply by \(M_j=L_j/q^j\), known under the conditioning, and use \(M_{j+1}=M_j(1+x_j)\). Under the seed-2 law \(E M_j=4/3\) for \(j\ge1\). Therefore on any interval of \(t\) consecutive heights starting at or after \(J\),
\[
        \sum_j E_{\rm seed\,2} M_j(d_j/L_j)^2
                     \le\tfrac43 (3rK)^2(t\theta_*+H).             \tag{4}
\]

## 3. Fair seeds, terminal variance and the spectral test

Let \(A_j=E_{\rm fair} M_j(d_j/L_j)^2\) with a fair seed and entering colors. This is the squared mean averaged under the canonical physical law. Starting with a 1 may cause a delay before a 2 appears. If the first 2 is at step \(i\) (the seed is step zero), the probability is \(2^{-i-1}\), and subsequent contributions are those of seed 2 scaled by \(q^{-i}\). For \(j\ge d\), the unresolved initial delay of at least \(d\) has contribution \(3^{-d}A_{j-d}\le3^{-d}\), by conditioning on the first \(d\) choices all being 1. Use (4) for each \(0\le i<d\) on the shifted range corresponding to \(J+d\le j\le m\). The coefficients \(1/(2\cdot3^i)\) sum to at most \(3/4\).

By canonical tile averaging \(A_j\) decreases. The last term is thus bounded by the average of the \(t=m-J-d+1\) terms. We get
\[
  \boxed{\qquad
       A_m\le (3rK)^2(\theta_*+H/t)+3^{-d}.
       \qquad}                                                     \tag{5}
\]
The reported calculation chooses among \(12\le d\le40\), \(J+d\le m\le850\). Under nonergodicity the [phase criterion](phase_tail.md) now gives
\[
       \limsup_{n\to\infty}\delta_{n,\lfloor q^n\rfloor}
                   \le \frac{95}{32}\,\frac{q^m}{\ell_m}
                          \big((3rK)^2(\theta_*+H/t)+3^{-d}\big).
\]
This uses the upper bound on \(A_m\) and \(A_\infty\ge0\). No graph at the auxiliary height \(m\) needs to be built. A lower bound above this threshold on an unbounded subsequence would prove canonical ergodicity. The threshold itself gives no such lower bound.

At stack height 33 and scalar height 28 the integer tests use \(J=97,\ d=27,\ m=529\). They give \(A_{529}\le2.288566\cdot10^{-9}\) and the upper threshold \(1.4007231\cdot10^{-8}\) in this criterion. The [entropy comparison](phase_information.md) improves the latter to \(8.573156\cdot10^{-9}\) from the same bound on \(A_{529}\).

With [scalar height 35](fixed_cost.md) the finite calculation uses \(J=104,\ d=29,\ m=638\). Now \(A_{638}\le1.258519\cdot10^{-9}\) and the threshold is \(7.608797\cdot10^{-9}\). Applying the same entropy comparison lowers the threshold to \(4.656981\cdot10^{-9}\).
