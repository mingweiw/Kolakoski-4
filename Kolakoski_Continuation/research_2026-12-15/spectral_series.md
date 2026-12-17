# A summability obstruction in the canonical two-level test

15 December 2026

Use the averaging map \(R_{h,H}\) from [the prescribed-word test](averaging.md), now with canonical pair weights \(L_\theta/3^h\). All spaces below are odd under the flip of the last entering color. Let
\[
 0\le \gamma_{h,H,1}\le\cdots\le\gamma_{h,H,2^h}\le1
\]
be the eigenvalues of \(I-R_{h,H}^*R_{h,H}\), with multiplicity. These finite numbers require only a tile dictionary. Write \(s=H-h\). This note uses no damping threshold fixed in advance.

For the particular length \(s=3\), [a direct comparison](phase_rate.md) now gives a lower bound on these eigenvalues through rank \(2^{h-1}\). Combined with the [recursive phase inequality](phase_transfer.md) this gives an unconditional test in terms of the rate of decrease of measured differences. The lower bound alone is summable at fixed rank.

## The first eigenvalue

For a nonergodic canonical law \(\rho\),
\[
 \boxed{\quad
 \sup_{\mathcal I}\ \sum_{[h,H]\in\mathcal I}\gamma_{h,H,1}<\infty .
 \quad} \tag{1}
\]
Here \(\mathcal I\) ranges over all finite collections of intervals \(1\le h<H\) with disjoint interiors. In particular
\[
 \sum_{h\ge1}\gamma_{h,h+2,1}=\infty
 \quad\Longrightarrow\quad \rho\text{ is ergodic}.
 \tag{2}
\]
Even a lower bound of order \(1/h\) would suffice. Conversely, if \(\rho\) is ergodic then the supremum in (1) is infinite. This converse uses the freedom to take long intervals.

For the proof, let \(B\) be the odd component label used in [the phase graph note](phase_gap.md), taking values \(0,\pm1\). Its squared mean \(E B^2=p\) is at least \(13/22\) on the nonergodic branch. Let \(B_h=E(B\mid z_h)\). This is a function of the unmarked \(h\)-type and \(v_h=E|B_h-B|^2\downarrow0\). In a random enclosing \(H\)-tile, \(R_{h,H}B_h\) is the best mean-square predictor of \(B_h\) from that unmarked type. In particular
\[
 \gamma_{h,H,1}(p-v_h)
 \ \le\ \|B_h\|^2-\|R_{h,H} B_h\|^2
 \ \le\ E|B_h-B_H|^2=v_h-v_H. \tag{3}
\]
The last equality uses the increasing marked-address fields. Choose \(h_0\) with \(v_{h_0}\le p/2\). Summing after \(h_0\) costs at most \(2v_{h_0}/p\), and there are at most \(h_0-1\) earlier starts. This proves (1). For (2), separate odd and even \(h\).

If \(\rho\) is ergodic, at any fixed \(h\) an odd function on \(h\)-tiles has horizontal mean zero. Its averages on the nested enclosing \(H\)-tiles tend to zero in mean square by the horizontal ergodic theorem and bounded convergence. The lengths tend to infinity almost surely, since the probability of length below \(A\) is at most \(A/q^H\), \(q=3/2\). Intervals containing the mark may be divided into two one-sided pieces to apply the ergodic theorem. Testing a fixed finite orthonormal basis shows \(\|R_{h,H}\|\to0\). One can choose successively disjoint intervals with \(\gamma_{h,H,1}\ge1/2\).

For the digit observable, without any ergodicity assumption, the canonical squared tile means \(A_h\) from [the phase graph note](phase_gap.md) obey
\[
 A_H\le(1-\gamma_{h,H,1})A_h .
\]
Thus any computed list of disjoint intervals supplies a quantitative product bound.

## Many eigenvalues at once

Let \(r\) be the backward component entropy in nats. Assume nonergodicity and fix \(0<b<r\). For observations with \(1\le k<h<H\), write
\[
 j=\lfloor e^{bk}\rfloor,\qquad d=\min(k,H-h),\qquad I=[h-k,H].
\]
There is a constant \(C_b\) such that for all sufficiently large \(k\) and \(h-k\),
\[
 \boxed{\quad
 \gamma_{h,H,j}\le C_b\left(v_h-v_H+
       \sum_{i=1}^k(V_{h-i}-V_{H-i})\right).
 \quad} \tag{4}
\]
Here \(V_a\) is the mean squared prediction error for the three-coordinate unit vector at the label \(B\), given \(z_a\). In particular \(V_a\downarrow0\). Two consequences are
\[
 \sum_{\nu}\frac{\gamma_{h_\nu,H_\nu,j_\nu}}{d_\nu}<\infty
   \quad\text{if the }I_\nu\text{ have disjoint interiors and }
               k_\nu,h_\nu-k_\nu\longrightarrow\infty, \tag{5}
\]
and for any \(0<b'<r\) and fixed \(s\ge1\),
\[
 \boxed{\quad
 \sum_{h\ge1}\frac{\gamma_{h,h+s,\lfloor e^{b'h}\rfloor}}{h}<\infty .
 \quad} \tag{6}
\]
In (6) we may take \(e^{b'}=3/2\) since the [entropy comparison](summable_bands.md) is strict. Hence divergent harmonic accumulation of the gap even at this exponentially increasing rank would prove canonical ergodicity. This allows the first several eigenvalues to be much smaller.

### Proof of (4)

Use the tensor \(Y_h\) of the first \(k\) normalized ancestral label predictions from [the spectral counting proof](phase_rank.md). Write \(Y_H^{[k]}\) for the corresponding tensor in the enclosing type. Its unit norm, invariance under the bottom flip and the prediction projection identity give
\[
 E\|Y_h-Y_H^{[k]}\|^2\le 16\sum_{i=1}^k(V_{h-i}-V_{H-i}).
\]
This inequality uses the bounded tilt \(4/3\) for derivatives and the \(2\sqrt3\) Lipschitz constant of normalization on the ternary probability simplex. It holds for variable \(s\) as well. Use the vector-valued function \(F_h=B_hY_h\), on both seeds with the physical probabilities. Coordinatewise conditional averaging and comparison to \(B_HY_H^{[k]}\) give
\[
 \|F_h\|^2-\|R_{h,H}F_h\|^2
 \le 2(v_h-v_H)+32\sum_{i=1}^k(V_{h-i}-V_{H-i}). \tag{7}
\]

The columns of \(F_h\), projected onto any subspace of dimension below \(j\), have total squared projected norm \(o(1)\) as \(k,h-k\to\infty\). Here are the details needed when \(k\) and \(h-k\) grow at unrelated rates. The true block of \(k\) ancestral labels is stationary and ergodic with entropy rate at least \(r\). Its words of probability at most \(e^{-(r-\epsilon)k}\) have probability tending to one. The expected relative Hamming error of the \(k\) coordinatewise predictions is at most \((8/3)V_{h-k}\). Sampling a coordinate with probabilities equal to squared tensor entries also gives relative Hamming error tending to zero. Fix a small \(\lambda>0\). Keep rows with at least half of their conditional true-label probability on these typical words within \(\lambda k\) of the prediction. Keep in those rows only entries within \(\lambda k\) of the prediction. The discarded mean square tends to zero. Complementing the bottom level does not change any of these restrictions.

A retained column can occur only in rows with at least half their conditional probability on typical words within \(2\lambda k\) of that column. Its squared norm is at most \(2 L_2 e^{-(r-\epsilon)k}\), where \(L_i\) bounds the size of a ternary Hamming ball of radius \(i\lambda k\). At most \(L_1\) entries survive in each row. Cauchy–Schwarz bounds the squared operator norm of the resulting column map by \(2L_1L_2 e^{-(r-\epsilon)k}\). The logarithms of the ball sizes divided by \(k\) are bounded by \(H_2(i\lambda)+i\lambda\log2\), with binary entropy in nats. Choose \(\lambda,\epsilon\) small so the squared operator bound times \(e^{bk}\) tends to zero. The rank bound for the projection of these columns, and the discarded mean-square bound, prove the assertion for the original \(F_h\).

In particular, project away the lowest \(j-1\) eigendirections of \(I-R^*R\). The remaining columns have total squared norm at least \(p-v_h-o(1)\ge p/2\) eventually. Their loss is at least this norm times \(\gamma_{h,H,j}\) and is bounded above by (7). It is important here to apply (7) to the **original** columns. No error from the Hamming truncation enters the sum of losses. This proves (4), for example with \(C_b=64/p\) after the finite starting threshold.

### Summing the error

The sum over \(i\) in (4) involves each successive decrement of \(V\) at most \(d\) times. All the decrements lie in \([h-k,H]\). This proves (5) by telescoping. For (6), choose \(b\in(b',r)\), \(k=\lceil b'h/b\rceil\). Then \(h-k\) grows linearly and \(j\ge\lfloor e^{b'h}\rfloor\). A decrement at index \(a\) in the inner sum can be used only when \(h-k\le a\le h+s\), and at most \(s\) times at each \(h\). The sum of \(1/h\) over those \(h\) is bounded by a constant depending on \(s,b,b'\), since they lie between \(a-s\) and \((a+1)/(1-b'/b)\). The scalar term telescopes after separating residues modulo \(s\). This proves (6).

## A series using the unweighted phase graph

Let \(\delta_h\) be the unweighted odd phase gap from [the phase graph note](phase_gap.md), and let
\[
 R_h^*=\frac{\max_\phi L_h(2,\phi)}{\min_\phi L_h(2,\phi)} .
\]
This ratio ignores the potentially short seed-1 types. The following comparison uses only finite averaging:
\[
 \gamma_{h,h+5,1}\ \ge\
 \frac{\delta_h}{(57/2)R_h^*+9\delta_h(1+R_h^*)}. \tag{8}
\]
In particular nonergodicity implies
\[
 \sum_{h\ge1} \frac{\delta_h}{R_h^*}<\infty .
\]
The proof follows from (1) by taking the five residue classes in (8), using \(\delta_h\le 2\) and \(R_h^*\ge1\).

For clarity, write \(W_a=L_h(a,\phi)/q^h\) with seed subscript \(a\), \(c=\min W_2\), \(M=\max W_2\), and write \(f_a(\phi)\) for the function on that seed. Both weights are bounded by \(M\), since the seed-1 word is a prefix of the seed-2 word at fixed phase. Let \(D=\|f\|^2-\|R_{h,h+5}f\|^2\). The pair comparison for \(22\) and \(212\) in the phase graph note applies to any \(f\), since (1) in the averaging note is its mean within the enclosing tile. Loss at shorter steps is at most \(D\). The harmonic weight \(W W'/(W+W')\) at two seed-2 endpoints is at least \(c/2\). Thus
\[
 \delta_h E_\phi f_2^2\le
  \frac{6+(\sqrt6+\sqrt{486/50})^2}{2c}D <\frac{19}{c}D
\]
for \(D>0\), using the triangle inequality between the \(g_2\) and \(g_1g_2\) differences. The same inequality with a non-strict last sign holds if \(D=0\).

The two-step upper words have two occurrences of \(12\), one in \(12\) and one in \(1122\). The corresponding pair constant is \(2\cdot3^2/2=9\). For that edge \(W_1\le (1+M/c)W_1W'_2/(W_1+W'_2)\). Consequently
\[
 E_\phi W_1 f_1^2
 \le 18(1+M/c)D+2M E_\phi f_2^2 .
\]
Use \(\|f\|^2=(E_\phi W_1f_1^2+E_\phi W_2f_2^2)/2\) to obtain (8).

The series conditions do not assert divergence for the actual matrices. Their conclusions are for the canonical law. The [empirical version](averaging.md) targets the specific classical word separately.
