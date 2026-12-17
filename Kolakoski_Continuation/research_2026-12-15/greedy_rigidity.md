# Repeated tiles, partial rigidity and a square sum for eigenvalues

17 December 2026 · Proposed proof for review

Assume the hypotheses on a stationary probability \(\mu\) from [the key theorem](greedy_keys.md). In particular its mean \(r\) differs from \(3/2\), and the expected absolute deviations of the means on tiles enclosing a typical site are summable over heights. Let \(e\) be any positive-mass horizontal ergodic component of \(\mu\). By [the component theorem](greedy_components.md) these components exhaust \(\mu\) and \(D^s e=e\) for some \(s\ge1\).

**Theorem.** Write \(T\) for the horizontal shift. There exist positive even integers \(d_j\), \(j\ge0\), and constants \(c,u,v>0\) such that
\[
 \begin{split}
  &u r^j\le d_j\le v r^j,\qquad
    \liminf_{m\to\infty}e(B\cap T^{-d_{ms}}B)\ge c\,e(B)
                              \quad\text{for every measurable }B,\\
  &\boxed{\qquad \sum_{m\ge1}|1-\lambda^{d_{ms}}|^2<\infty
        \quad\text{for every eigenvalue }\lambda\text{ of }T
                                 \text{ on }L^2(e).\qquad}         \tag{1}
 \end{split}
\]
The first line is partial rigidity. In particular \(e\) cannot be mixing. The integers are independent of \(\lambda\). An eigenvalue of order \(b\) requires \(b\mid d_{ms}\) for all sufficiently large \(m\). The entire sequence of distances comes from a single finite word integrated with an eventually prescribed sequence of colors.

## 1. Two copies at all heights

Use the joint hierarchy at a typical top site from [the component proof](greedy_components.md). Condition on \(e_0=e\). This law is invariant under moving the mark by one top letter. At each finite horizon it follows from the return map to the set of cuts of that height in the bottom row. Conditioning on the top component preserves the invariance. The equality of the bottom component to \(e\) at every multiple of \(s\) holds simultaneously. More precisely, at such height \(j\), the bottom row at the mark has distribution \(e\) conditioned on \(C_j\), the event of a \(j\)-cut. Indeed the component at the bottom determines the top one by \(D^j\), and on the union of the periodic cycles there is just one preimage.

There is a positive atom \(k_*\) of the limiting length-weighted key law determining \(e_0=e\), by (2) of the component proof. Its occurrence at the top mark has positive probability in the conditioned hierarchy, and \(L_j(k_*)\sim H(k_*)r^j\) with \(H(k_*)>0\). By recurrence of this event, for some \(p>0\) the same key occurs at both 0 and \(p\) with positive probability. Fix also the intervening top word \(U=x^{(0)}[0:p]\) on a positive event \(E\), and put \(\alpha=\Pr(E\mid e_0=e)>0\). The notation excludes site \(p\).

For all \(j\), on \(E\) the two \(j\)-tiles are identical and their separation \(d_j\) is the length of the expansion of \(U\) with the initial colors of \(k_*\). This is deterministic. The common next color implies \(d_j\) is even. The tiles are disjoint, so \(d_j\ge L_j(k_*)\). The expected length under \(e_0=e\) from \(p\) consecutive letters is \(p r^j\), by cut intensity at the corresponding bottom component. Hence \(d_j\le p r^j/\alpha\). We also have a finite positive limit for \(d_j/r^j\), by (5) of the key proof applied to each of these \(p\) letters and top shift invariance.

At \(j=ms\), remaining inside the two matched tiles at radius \(a\) gives equality of the corresponding cylinder tests of radius \(a\). For a cylinder event \(B\), let \(b_j\) count its occurrences with that radius wholly inside \(v_j(k_*)\). Its empirical laws converge to \(e\) along these heights by §3 of the component proof, so \(b_j/L_j(k_*)\to e(B)\). Each counted offset from a cut on \(E\) gives a site in \(B\cap T^{-d_j}B\). Thus
\[
                 e(B\cap T^{-d_j}B)\ge r^{-j}\alpha b_j .          \tag{2}
\]
To justify the count even though \(E\) uses the infinite future, sum the indicator of the intersection over the first tile at the mark and take expectation in the conditioned hierarchy. This is \(r^j\) times the probability on the left by tile partition. Restricting to \(E\) gives at least \(\alpha b_j\). This proves (2) without any assumption that \(E\) can be recovered from a finite bottom tile.

We get the first line of (1) with \(c=\alpha H(k_*)\), first for cylinder events, then for all measurable sets by approximation and shift invariance. There are arbitrarily small sets of positive probability by the [power bound](greedy_counts.md#1-qualitative-covering), so taking \(0<e(B)<c\) excludes mixing.

## 2. A square estimate centered at the eigenvalue

Let \(f\circ T=\lambda f\), normalizing \(|f|=1\) by ergodicity. Choose a cylinder function \(g\) with \(\|g-f\|_{L^2(e)}\) sufficiently small. Put \(w=g-f\). Write \(l_j=L_j(k_*)\), \(t_j=\lfloor l_j/4\rfloor\), and \(b'_j=\lceil v r^j\rceil\). Use only \(j=ms\) so large that \(t_j\) exceeds the radius of \(g\). Define
\[
 \begin{split}
  F_j(x)&=\frac1{t_j}\sum_{a=0}^{t_j-1}\lambda^{-a} w(T^a x),\\
  G_j(x)&=\frac1{2b'_j+1}\sum_{|b|\le b'_j}
                        |\lambda^{-b} F_j(T^b x)-F_j(x)|^2 .
 \end{split}
\]
Then
\[
                    \sum_j \int G_j\,de\ \le\ C\|w\|_2^2.          \tag{3}
\]
Indeed use the unitary \(u\mapsto\lambda^{-1}u\circ T\) in the [square-function argument](square_transfer.md#3-a-square-function-bound-at-matched-offsets). At a spectral point \(z\ne1\) the bound is
\(\min(4,(b'_j)^2|1-z|^2)\min(1,4/(t_j^2|1-z|^2))\).
The sum is uniformly bounded by two geometric series since both lengths are comparable to \(r^j\). At 1 the summands vanish. Comparing with a third site in the overlapping neighborhoods as in that argument also gives
\[
    |\lambda^{-d_j} F_j(T^{d_j}x)-F_j(x)|^2
                           \le4(G_j(T^{d_j}x)+G_j(x)).             \tag{4}
\]
Here each value at displacement \(b\) is first multiplied by \(\lambda^{-b}\).

On \(E\) sample a uniform offset in \([t_j,2t_j)\) from the left tile start, and let \(x\) now denote the row at that offset. Then throughout the average defining \(F_j\) the cylinder \(g\) gives exactly the same values in the two tiles. As the modulated average of \(f\) is \(f\) itself, subtraction gives the identity
\[
       \lambda^{-d_j} F_j(T^{d_j}x)-F_j(x)
                =(\lambda^{-d_j}-1)\big(F_j(x)+f(x)\big).          \tag{5}
\]
Both the left and the right offset distributions, conditional on \(E\) and \(e_0=e\), have density bounded by \(r^j/(\alpha t_j)\le C_1\) relative to \(e\). For the first use the full first tile in the counting argument of (2). For the other use the full tile at top position \(p\), whose unconditional law at its left end is the same by top shift invariance. The constant is independent of the cylinder approximation for all sufficiently large heights.

The conditional expectation of \(|F_j(x)|^2\) is at most \(C_1\|w\|_2^2\). Take the approximation so that this is at most \(1/4\). Then \(E|F_j(x)+f(x)|^2\ge1/4\) under that sampling by the triangle inequality in \(L^2\). Combining (4) and (5) yields
\[
                    |1-\lambda^{d_j}|^2\le 32 C_1\int G_j\,de .
\]
Sum by (3). This proves (1), including the order assertion since a nonidentity \(b\)-th root has a positive distance from 1 for fixed \(b\).
