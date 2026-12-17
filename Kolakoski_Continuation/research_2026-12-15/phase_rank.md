# A spectral counting test for canonical ergodicity

15 December 2026

It suffices to control how **many** eigenvalues approach one. This allows an increasing number of exceptional eigenvalues, even if some individual gaps approach zero. The argument combines the two-edge length comparison in [the phase graph note](phase_gap.md) with the component entropy obstruction in [the band estimate](summable_bands.md).

Write \(C_h\) for the symmetric signed adjacency on the \(2^{h-1}\) representatives of the odd subspace. Equivalently operate on the odd subspace of the \(2^h\) phases with uniform measure. List the eigenvalues of \(I-C_h\) in increasing order including multiplicities as
\[
 0<\delta_{h,1}\le\delta_{h,2}\le\cdots\le\delta_{h,2^{h-1}}.
\]
Use \(A_m,c_m,M_m,A_\infty\) from that note, and \(r\) for the backward component entropy in nats.

## Theorem

If \(\rho\) is nonergodic then for every \(0<b<r\) and fixed \(m\ge1\),
\[
 \boxed{\displaystyle
 \limsup_{h\to\infty}\delta_{h,\lfloor e^{bh}\rfloor}
 \ \le\ \frac{95\cdot33}{32\cdot17}
            \frac{M_m}{c_m}\,(A_m-A_\infty).} \tag{1}
\]
The index is valid for all sufficiently large \(h\), since \(r\le\log 2\).

In particular, put \(q=3/2\). The estimate \(r\ge r_0>\log q\) on this branch, together with the integer certificate at \(m=26\), gives a criterion involving just two explicit permutations at each height. If for arbitrarily large \(h\) **fewer than** \(\lfloor q^h\rfloor\) eigenvalues of \(C_h\) exceed \(1-0.0000075\), the canonical law is horizontally ergodic. This criterion permits all the remaining eigenvalues in that short interval to be arbitrarily close to 1.

One way to verify the criterion would be to find positive integers \(t=t(h)\) with
\[
 \operatorname{tr}\big(((I+C_h)/2)^t\big)
 <\lfloor q^h\rfloor(1-0.0000075/2)^t \tag{2}
\]
along an unbounded sequence of heights. All terms in the trace are nonnegative in the eigenbasis. Equivalently one may bound the trace of the same lazy walk on the **full unsigned** graph, since that trace contains the odd part and another nonnegative contribution. The latter trace is the expected number of fixed phases of a product of \(t\) independent moves. A move is the identity with probability \(1/2\) and each of \(g_1,g_2,g_1^{-1},g_2^{-1}\) with probability \(1/8\), counting repeated moves with multiplicity. No estimate of the required asymptotic strength is asserted here.

The [information bound](phase_information.md) lowers the threshold in (1) at the same exponential rank. A [single-length return test](reduced_returns.md) uses just reduced signed words of length \(2h\). At arbitrary ranks the [energy comparison](phase_transfer.md) supplies an unconditional lower estimate and the [cover argument](phase_edge.md) an asymptotic upper estimate. The new bounds do not decide (1).

## Encoding several ancestral labels simultaneously

Use \(\Phi\) for differentiation at the mark. Let \(B\in\{-1,0,1\}\) be the same component label as in the one-gap proof. Write \(e_B\) for its standard unit vector and put
\[
 P_d=E_\rho(e_B\mid z_d),\qquad V_d=E_\rho\|P_d-e_B\|_2^2.
\]
As before the prediction uses only the unmarked oriented type, \(V_d\downarrow0\), and
\(E_\rho\|P_{d+s}-P_d\|_2^2=V_d-V_{d+s}\). Use \(B_h=E_\rho(B\mid z_h)\) for the scalar prediction.

Fix \(0<\alpha<1\) so small that \((1-\alpha)r>b\). Write \(k=\lfloor(1-\alpha)h\rfloor\). For an \(h\)-tile at a marked point \(x\), form
\[
 Y_h(x)=\bigotimes_{i=1}^k
        u(P_{h-i}(\Phi^i x)),\qquad u(v)=v/\|v\|_2 .
\]
This unit vector is determined by the unmarked \(h\)-tile. Undoing \(i\) expansions gives the whole required precursor and the correct starting colors. In particular the last, bottom color of the \(h\)-tile plays no role in \(Y_h\). Coordinates of \(Y_h\) are indexed by the ternary label words of length \(k\).

All factors are nonnegative unit vectors. For two tensors of these factors the squared distance is at most the sum of squared distances of the corresponding factors, by \(1-\prod t_i\le\sum(1-t_i)\) on \([0,1]\). The normalization \(u\) is Lipschitz with constant \(2\sqrt3\) on the probability simplex. For fixed \(s\), let \(Y_{h+s}^{[k]}\) use the same first \(k\) indices. Then
\[
 \begin{aligned}
 E_\rho\|Y_h-Y_{h+s}^{[k]}\|^2
 &\le16\sum_{i=1}^k(V_{h-i}-V_{h+s-i})\\
 &\le16s\,V_{h-k}=o(1).
 \end{aligned} \tag{3}
\]
The factor \(16\) includes the density bound \(4/3\) for each differentiated marked law. The telescoping here avoids paying a factor \(h\) for a slowly converging prediction variance.

## The energy estimate with vector values

At the seed-2 vertices define
\[
 F_h(\phi)=\sqrt{W_h(\phi)/W_m(\phi)}\, B_h(2,\phi)Y_h(2,\phi),
\]
where \(W_h=L_h(2,\cdot)/q^h\). This is odd under the last flip. The calculation in [the phase graph note](phase_gap.md) gives
\[
 \begin{split}
 \liminf E_\phi\|F_h\|^2 &\ge 17/(33M_m),\\
 \limsup\frac14\sum_{a=1,2} E_\phi\|F_h(\phi)-F_h(g_a\phi)\|^2
 &\le \frac{95}{32c_m}(A_m-A_\infty).
 \end{split} \tag{4}
\]
To verify the extension, use \(B_hY_h\) as the smaller prediction and \(B_{h+s}Y_{h+s}^{[k]}\) as the common enclosing prediction in the pair comparison. The expected squared difference tends to zero by (3), the scalar martingale identity and \(|B_h|\le1\). The pair inequality remains valid for vectors by the same weighted least-squares identity. The length comparison and normalization are unchanged.

## Many directions are needed for this energy

The needed matrix estimate is that after an \(o(1)\) change in mean square, the operator having the coordinate functions of \(F_h\) as columns has squared norm at most \(\exp(-(b+\epsilon)h)\) for some \(\epsilon>0\). An entropy bound by itself would not guarantee this. We give the truncation explicitly.

Let \(Z=(B(\Phi x),\ldots,B(\Phi^k x))\) under \(\rho\). This is a stationary ergodic label block because the first derivative already has the invariant tilted law, a factor of the uniform trit shift. Its entropy rate is at least \(r\) by conditioning on the terminal parent as in the [one-band proof](summable_bands.md). By the finite-alphabet Shannon–McMillan–Breiman theorem, for any \(\zeta>0\) the words with probability at most \(e^{-(r-\zeta)k}\) carry probability tending to one. Call them typical.

At each unmarked \(h\)-tile let \(w\) be the sequence of largest-coordinate choices in the \(k\) predictions, breaking ties by a fixed order. The expected fraction of indices where \(Z\) differs from \(w\) is \(o(1)\). In fact the error at each index is at most \((8/3)V_{h-k}\) by the tilt and the distance of a misclassified unit vector from its prediction. Also if a word \(y\) is sampled conditionally with probabilities \(|Y_h(y)|^2\), its expected Hamming distance from \(w\), divided by \(k\), is \(o(1)\). To see this, compare with \(Z\) first. At each coordinate the chance of a difference from \(Z_i\) is bounded by \(\|u(P)-e_{Z_i}\|^2\), with expectation at most \(16 V_{h-k}\). Use the triangle inequality. These statements use the full physical sampling law before restriction to seed 2.

Choose a small fixed \(\lambda>0\). Keep only types for which, conditional on the type, the probability that \(Z\) is typical and within \(\lambda k\) of \(w\) is at least \(1/2\). The lost physical probability is \(o(1)\) by Markov. In the remaining rows of \(F_h\) keep only coordinates \(y\) at distance at most \(\lambda k\) from \(w\). These two operations preserve oddness. The bottom color flip complements the physical row, leaves its marked derivatives starting at level 1 unchanged, and preserves \(\rho\). It leaves both the conditional test and \(w\) unchanged. Call the result \(G_h\). We have
\[
 E_\phi\|G_h-F_h\|^2=o(1),
\]
since the relevant weights at seed 2 are at most \(2/c_m\) times the original physical weights. The bounds (4) persist for \(G_h\), as each permutation preserves the uniform norm.

Let \(L_j(k)\) bound the size of a ternary Hamming ball of radius \(j\lambda k\) for \(j=1,2\). Fix a column \(y\). Wherever that coordinate is retained, the type assigns conditional probability at least \(1/2\) to typical words \(Z\) at distance at most \(2\lambda k\) from \(y\). The physical probability of all such types is at most \(2L_2(k)e^{-(r-\zeta)k}\). Thus
\[
 E_\phi |G_h(\phi)_y|^2\le(4/c_m)L_2(k)e^{-(r-\zeta)k}.
\]
Let \(T_h v\) be the scalar function \(\phi\mapsto\langle G_h(\phi),v\rangle\), with the uniform probability norm on the range. Each row has at most \(L_1(k)\) retained entries. Cauchy–Schwarz within rows and the column bound yield
\[
 \|T_h\|_{\rm op}^2\le \frac4{c_m}L_1(k)L_2(k)e^{-(r-\zeta)k}
                  \le e^{-(b+\epsilon)h} . \tag{5}
\]
Here one can take \(L_j(k)\le\exp(k[H_2(j\lambda)+j\lambda\log2])\) with binary entropy \(H_2\) in nats and \(2\lambda<1/2\). Choose \(\lambda,\zeta\) sufficiently small using \((1-\alpha)r>b\).

Finally project onto the first \(\lfloor e^{bh}\rfloor-1\) eigendirections. The total squared norm of the projected columns is at most their projection rank times (5), which tends to zero. The remaining columns, after complementary projection, have total squared norm at least \(17/(33M_m)-o(1)\) and energy at least this norm times \(\delta_{h,\lfloor e^{bh}\rfloor}\). The total energy is bounded above by (4). This proves (1).

The test concerns the canonical law. Its verification would still leave a transfer problem for the specific one-sided word.

## Finite spectral counts using exact traces

At \(h=17\) the test index is \(j=985\) in dimension \(65\,536\). The [integer bounds](data/phase_bounds.csv) certify
\[
 \delta_{17,1}\ge0.0723,\qquad \delta_{17,985}\ge0.1260 .
\]
Here the two inequalities use the same list of moments. They are finite statements. In particular a small number of exceptional eigenvalues could invalidate an extrapolation of the first inequality without affecting the second test.

Let \(A=4C_h\) for \(h\ge2\). Every move toggles the top color, so ordering by that bit gives \(A=\left(\begin{smallmatrix}0&J\\J^T&0\end{smallmatrix}\right)\) with square blocks. Its eigenvalues occur in opposite pairs, including zeros. The \(n/2\) values \(z\) of the squared singular values of \(J\), counted with multiplicities, have moments \(m_t=\tfrac12\operatorname{tr} A^{2t}\).

[phase_trace.cpp](phase_trace.cpp) computes the [exact traces](data/phase_trace.csv) of \(P_t(A)^2\) for \(0\le t\le18\), where
\[
 P_0=1,\qquad P_1=x,\qquad P_2=x^2-4,\qquad
 P_t=xP_{t-1}-3P_{t-2}\quad(t\ge3).
\]
These count signed walks without immediate reversal, with each forward arrow and its paired reverse distinguished even when endpoints coincide with other arrows. The first forbidden reversal has four choices, later ones three. The two halves of the squared trace agree by the block form, since each \(P_t^2\) is even. The program uses starting columns from just one half and doubles their squared norms. There are at most \(4\cdot3^{t-1}\) walks from a vertex for \(t>0\). For \(t=18\), even the intermediate absolute bound \(16\cdot3^{16}+12\cdot3^{15}\) fits in a signed 32-bit integer. A batch of 16 columns costs at most \(16(4\cdot3^{17})^2<2^{63}\) in squared norm, and the final accumulator has 128 bits. Monicity recovers \(m_t\) successively by subtracting the contributions of earlier moments from half of each trace.

Here is the inequality used by [verify_trace.py](verify_trace.py). To certify a lower bound \(g<1\) on gap number \(j\), set \(a=16(1-g)^2\). Take a shift \(s\in\{0,1\}\), degree \(d\) with \(2d+s\le18\), a vector \(w\), and put
\[
 H_{ik}=m_{i+k+s},\quad v_i=a^i\quad(0\le i,k\le d),
 \qquad f(z)=\sum_{i=0}^d w_i z^i .
\]
Require a positive \(f(a)\), nonnegative higher Taylor coefficients of \(f(a+u)\) in \(u\), and
\[
 w^T H w< j\,a^s f(a)^2 .
\]
Indeed the left side sums \(z^s f(z)^2\) over the squared singular values. Each \(z\ge a\) contributes at least \(a^s f(a)^2\). Thus fewer than \(j\) positive eigenvalues of \(C_h\) can reach \(1-g\). If \(2j>n\) or \(m_1=0\), the lower bound 1 is immediate without the polynomial test.

The verifier tries positive scalar multiples of \(H^{-1}v\) for nonsingular \(H\). This choice minimizes the quadratic form at fixed \(f(a)\) before the Taylor constraints. The final tests use integer arithmetic after clearing denominators, irrespective of how the parameters were found. A separate literal expansion constructs the signed graph at small heights and sums the polynomial norms over **both** halves. The numerical eigenvalue routines play no role in these certificates.
