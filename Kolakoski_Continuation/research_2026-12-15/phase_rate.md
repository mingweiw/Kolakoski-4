# A test using the loss over three integration steps

16 December 2026 · Proposed proof for review

Let \(A_h\) be the physical mean square of the mean digit sign in the containing \(h\)-tile. Larger tiles average smaller ones, so \(A_h\) decreases. It is unknown here whether it decreases to zero. We give a test using **differences alone**. In particular no asymptotic hypothesis on a graph is needed in this test.

Use \(q=3/2,\ b=0.71427\). The later [physical comparison](physical_gap.md) permits \(b=0.71427828\) as well. The following are consequences of the [recursive graph bound](phase_transfer.md) and the [growth certificate](growth.md).

* If \(\liminf_h (A_h-A_{h+3})^{1/h}<b\), almost every canonical horizontal component has digit mean \(3/2\).
* The same holds if \(\liminf_h (a_h-a_{h+3})^{1/h}<b\) for the successive information gains \(a_h\) in [the phase information test](phase_information.md). These gains can instead be measured by predicting the first trit.
* If either three-step difference is \(O(\theta^h)\) for some \(\theta<b\), then **\(A_h=O(\theta^h)\)**. In this case ordinary half-density follows for the prescribed words \(W=221121\ldots,\ K=1W\) if, for a uniform site of the first \(D_h=2\cdot3^h\) positions of \(W\), its full address multiplicity \(n_h\) satisfies \(\theta^h n_h\to0\) in probability. A sufficient special case is \(\limsup_h(E n_h)^{1/h}<1/\theta\).

For example, a bound \(O(h^{10}(2/3)^h)\) on either difference would suffice on the canonical side. The conclusions for \(W\) require an additional observation. None of these asymptotic decay conditions follows from the finite table.

## 1. A finite inequality on the whole odd space

Write \(L_i(\phi)=L_h(i,\phi)\), \(c=\min_\phi L_2(\phi)/q^h,\ M=\max_\phi L_2(\phi)/q^h\), with phases uniform. The seed-1 expansion is a prefix of the seed-2 expansion at fixed colors, so both normalized lengths are at most \(M\). Give the two seeds and their phases weights \(L_i(\phi)/(2\cdot3^h)\).

For any function \(f\) on these types that changes sign when the terminal color flips, use \(U=f(1,\cdot)\), \(V=f(2,\cdot)\). Let \(R_{h,h+3}f\) average \(f\) over the constituent tiles of an enclosing \((h+3)\)-tile with physical weights. Put
\[
  D=\|f\|^2-\|R_{h,h+3}f\|^2 .
\]
Here the norms on tile types use the physical weights, whereas all expectations below on phases use uniform probability. Denote the \(j\)-th odd [phase gap](phase_gap.md) by \(\delta_{h,j}\) in increasing order. If \(V\) is orthogonal to the first \(j-1\) odd modes, then
\[
                       \boxed{\quad
                \|f\|^2\le\frac{216 M}{c\,\delta_{h,j}}D .\quad}    \tag{1}
\]
Consequently the \(j\)-th eigenvalue of \(I-R_{h,h+3}^*R_{h,h+3}\) on the odd space is at least \(c\,\delta_{h,j}/(216 M)\), for \(1\le j\le 2^{h-1}\).

**Proof.** In three distinct upper three-step expansions keep the indicated pairs.
\[
\begin{array}{c|c|c}
 \text{seed and three colors}&\text{output}&\text{selected indices from zero}\\\hline
 1122&22&0,1\\
 2221&112212&3,5\\
 1211&12&0,1
\end{array}
\]
For the first two the seeds are both 2, at phases related by \(g_2\) and \(g_1\circ g_2\) respectively. The third pair is at seeds 1 and 2 with the latter phase obtained by \(g_1\). The earlier phase is uniform for each selected pair by bijectivity of the preceding moves.

Write \(x,y\) for the two expected squared differences of \(V\) on the first two edges and \(z=E[(L_1/q^h)(U-V\circ g_1)^2]\). For weights \(r,t\) the pair cost of averaging is \(rt/(r+t)\) times the squared difference. Use normalized lengths as weights. This factor is at least \(c/2\) for the first two pairs and at least \(c(L_1/q^h)/(2M)\) for the third. The total weight normalization across all top words is \(2\cdot3^3=54\), since upper length is the sum of constituent lengths. Taking just these disjoint losses gives
\[
                        x+y+z/M\le108D/c .
\]
By the triangle inequality after moving through \(g_2\), the energy of \(V\) is at most \((x+2x+2y)/4\le3(x+y)/4\). Thus \(E V^2\le 3(x+y)/(4\delta_{h,j})\). Finally
\[
     \|f\|^2\le z+\tfrac32 M E V^2
            \le (2M/\delta_{h,j})(x+y+z/M),
\]
where the first inequality follows by adding and subtracting \(V\circ g_1\) in \(U\). We used \(\delta_{h,j}\le2\) for the second. This proves (1), and the stated spectral conclusion follows by codimension.

## 2. Implications for digits

Use \(f\) equal to the tile mean of \(2x_0-3\). Then \(D=A_h-A_{h+3}\) exactly. Recall that \(a_h\) is the physical expectation of \(G(f/3)\) for
\[
       G(t)=\tfrac12\big((1+t)\log(1+t)+(1-t)\log(1-t)\big).
\]
Since \(1\le G''(t)\le9/8\) for \(|t|\le1/3\), conditional Jensen gives
\[
          \tfrac1{18}D\le a_h-a_{h+3}\le\tfrac1{16}D .             \tag{2}
\]
At rank one we now have
\[
       A_h-A_{h+3}\ \ge\ c_0\left(\frac{5}{7}
               \frac{1499984389662743}{1500015600271525}\right)^h A_h
                          \ \ge\ c_0 b^h A_h                      \tag{3}
\]
with an absolute \(c_0>0\). Indeed the numbers in (3) come from the height-33 row of [the growth table](data/growth.csv), applied to the minimum and maximum at height \(h\). The prefactors in that row and the positive constants of [the graph theorem](phase_transfer.md) are absorbed into \(c_0\).

The lower-limit hypothesis gives \(A_h\to0\) along a subsequence and hence along the whole sequence. The limit is the canonical mean square of the component digit bias, by [tile averaging](../background/985.md). If \(D=O(\theta^h)\), sum \(D\) at \(h,h+3,h+6,\ldots\) once the limit is known to be zero. This gives the **same** exponential rate for \(A_h\), without dividing by \(b^h\). Equation (2) transfers both implications to the information losses.

For the last step on \(W\), let \(g(z)\) be the full address counts in the \(D_h\)-prefix. Each address specifies its enclosing tile and mean \(f\). Thus for every fixed \(\epsilon>0\)
\[
   D_h^{-1}\sum_z g(z) f(z)^2
      \le\Pr\{\theta^h n_h>\epsilon\}
                      +\epsilon\,\theta^{-h} A_h .
\]
The upper limit tends to zero with \(\epsilon\). In any prefix of length between \(D_h/3\) and \(D_h\) sum the digit sign first over complete \(h\)-tiles, then bound the last piece by \(2^h\). The absolute sum over complete tiles divided by \(D_h\) is bounded by the square root of the displayed left side, by Cauchy–Schwarz. This covers all sufficiently large lengths and gives the same answer on restoring the initial 1.

Inequality (1) also applies to averages of any fixed odd function of a marked address at a smaller height, since their tile averages are odd. It bounds the [two-level loss spectrum](spectral_series.md) directly. These statements concern the canonical physical weighting. A row with arbitrary observed counts need not have the same spectrum.

## 3. Measured losses

[Exact intervals](data/phase_losses.csv) cover \(1\le h\le28\). The first 30 input heights use [the canonical enumeration](data/phase_certificate.csv). The independent [two-sum computation](data/observed.csv) gives the same sums on the overlap and adds height 31. We use its **fair** columns only. Grouping squared discrepancies by integer tile length requires at most one ceiling per length at scale \(2^{30}\). Subtracting the maximum possible number of ceilings before division by \(2^{30}3^h\) gives a lower endpoint for \(A_h\). [The calculation](phase_losses.py) subtracts opposite endpoints. Sample values rounded to six significant figures follow.

| \(h\) | \(A_h-A_{h+3}\) | \((3/2)^h(A_h-A_{h+3})\) |
|---:|---:|---:|
| 6 | 0.0195027 | 0.222148 |
| 12 | 0.000302272 | 0.0392187 |
| 18 | \(8.52630\cdot10^{-6}\) | 0.0126009 |
| 24 | \(5.21888\cdot10^{-7}\) | 0.00878553 |
| 26 | \(2.24268\cdot10^{-7}\) | 0.00849455 |
| 27 | \(1.48153\cdot10^{-7}\) | 0.00841731 |
| 28 | \(9.81947\cdot10^{-8}\) | 0.00836842 |

The last column decreases throughout the table, with a ratio approaching one over this finite range. This suggests testing a rate near \((2/3)^h\). A slowly decaying contribution below the measured scale could still change the answer at large heights.
