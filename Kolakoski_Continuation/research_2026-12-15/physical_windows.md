# A logarithmic word theorem from forward matches alone

15 December 2026

Use \(W=221121\ldots,\ q=3/2,\ D_N=2\cdot3^N\). Define \(B_N^+\) by [comparing forward suffixes in the first \(D_N\) letters](raw_projection.md). Each pair of distinct starts costs \(\sqrt{|w|\,6^{\min(N,H(w))}}\) for the truncated common word \(w\), and we divide the sum over ordered pairs by \(D_N^2\). We obtain the following conditional conclusions.

* \(B_N^+=O(N^2/\log^2 N)\) suffices for every fixed word to have its canonical logarithmic frequency.
* \(B_N^+=O(N)\) suffices for convergence in logarithmic average of the **whole word distribution**, simultaneously up to length \(\exp(C\sqrt{\log n})\) at prefix length \(n\), for every fixed \(C\).

The asymptotic premises are open. Neither conclusion assumes horizontal ergodicity. Ordinary digit density already follows from a quadratic upper bound.

## 1. Statement

Let \(T_l(n)\) be the total variation distance between the distribution of \(l\)-letter words starting at uniform sites in \([0,n)\) of \(W\), reading through the end, and the canonical distribution \(\rho_l\). Take a nondecreasing function \(g(N)\ge1\) such that
\[
    B_N^+\le C N g(N),\qquad g(N)=O(N/\log^2 N).
\]
For \(X\ge3\) set \(N=\lceil\log_3 X\rceil+1\), \(L=\sqrt{N/g(N)}\).

**Theorem.** For any positive integer lengths \(l(n)\) satisfying
\[
         1+\log\max_{n\le X} l(n)=O\left(\frac{L}{1+\log g(N)}\right)
                                                                    \tag{1}
\]
we have
\[
           \frac1{\log X}\sum_{n\le X}\frac{T_{l(n)}(n)^2}{n}
                                     \longrightarrow 0.           \tag{2}
\]
In particular the first power also tends to zero in this average. Partial summation then gives the claimed logarithmic frequencies. Inserting an initial 1 changes the distributions at a given \(n\) by at most \(1/n\).

We prove the result using a comparison of two weightings of the *same top indices*. The comparison uses only a summable concavity loss for the length martingale. Its limit may be zero.

## 2. A finite fair estimate

Take fair bits with seed first and the filtration \(\mathcal F_j\) of the first \(j\) bits, as in [the square-sum argument](cut_squares.md). Write \(P\) for their probability, \(M_j\) for the length of the expanded tile divided by \(q^j\), and \(dQ_j=M_j\,dP\) on \(\mathcal F_j\). These latter probabilities are consistent. They refer here to the paired keys, with the final color left hidden.

For arbitrary functions \(f_j\) of \(l\) letters taking values in \([0,1]\), put
\[
 G_j=q^{-j}\big(\text{internal sum of } f_j - L_j\rho(f_j)\big),
           \qquad F_j=G_j/M_{j+1}.
\]
An extra bit is needed to know the orientation. Thus \(F_j\) is \(\mathcal F_{j+1}\)-measurable, and
\[
       |F_j|\le 3/2,\qquad
       |E_Q[F_j\mid\mathcal F_i]|\le(l-1)q^{i-j}\quad(0\le i\le j). \tag{3}
\]
Indeed \(M_{j+1}\ge(2/3)M_j\). The conditional mean under \(Q\) is \(E_P[G_j\mid\mathcal F_i]/M_i\), so [the fair boundary calculation](cut_windows.md) proves (3).

Let \(J\subseteq\{0,\ldots,k-1\}\), let \(b_j\) be real coefficients and choose **one arbitrary order** of the indices in \(J\). Let \(Z\) be the maximum absolute partial sum of \(\sum_{j\in J} b_j F_j\) in that order. For any nonnegative probability density \(a\) on \(\mathcal F_k\) relative to \(Q_k\),
\[
    E_Q a Z\le C\sqrt{(1+\log l)(1+E_Q a\log a)}
                        \left(\sum_{j\in J} b_j^2\right)^{1/2}.     \tag{4}
\]

Here are details of the maximal bound. Set \(H=\lceil\log_q l\rceil\) and \(i_j=\max(0,j-H)\). For a fixed subset of indices, the centered sum of the \(F_j\) has moment generating function bounded by
\[
             \exp\big(C u^2 (1+H)\sum b_j^2\big),\qquad u\in\mathbb R,
                                                                    \tag{5}
\]
where the sum of squares is over that subset. To see this, first use \(F_j-E_Q[F_j\mid\mathcal F_{i_j}]\). Within each residue class modulo \(H+1\) these are martingale differences in increasing \(j\), bounded by 3. Apply the conditional bounded-difference exponential inequality, obtained by bounding the exponential by its chord between the two range endpoints. Combine the classes by Hölder. More explicitly, if centered sums have exponential bounds \(\exp(u^2 s_d^2)\), the bound for their sum uses the parameter \(\sum s_d\) by Hölder with weights proportional to \(s_d\). Cauchy–Schwarz over the classes gives the factor \(1+H\) in (5).

For the remaining conditional means use their single-step increments at \(i=j-H-v\ge1\), for each fixed \(v\ge0\). By (3) the increments are bounded by \(2 q^{-v}\) and again form martingale differences in increasing \(j\). Sum their exponential parameters by the same Hölder calculation and the converging geometric series. The deterministic mean terms satisfy \(\sum_j|E_Q F_j|^2\le C(1+H)\) by (3) and the absolute bound.

For clarity, a dyadic argument gives the same tail scale for the partial sums in the prescribed order. Normalize \(\sum b_j^2=1\) and label the partial sums by the cumulative squares in that order, starting at zero. At resolution \(2^{-v}\) choose the first label in every nonempty bin, including 1 in the last bin. At resolution zero the representative is zero. Join each representative to that of its coarser bin. By (5) each centered increment on a join has tail bounded by \(2\exp(-c z^2 2^v/(1+H))\) at \(z>0\), using the coefficients between these labels. Use \(z=C x\sqrt{1+H}\sqrt{v+1}\,2^{-v/2}\), \(x\ge1\). The union bound over at most \(2^v\) joins at each resolution and then over \(v\ge1\) costs at most \(C'e^{-c' x^2}\) for \(C\) sufficiently large. These thresholds sum to \(O(x\sqrt{1+H})\). Each distinct label is eventually represented. The same estimate includes the means by their squared bound. Thus \(E_Q\exp(c Z^2/(1+H))\le C\) in this normalization. Jensen applied under \(a\,dQ\) to the exponential divided by \(a\) proves (4), also when \(a\) vanishes on some cells.

## 3. Choosing the depth of a top list

Fix \(A\ge1\) for now, and put \(d=\lceil A L\rceil\). All small errors in the next steps are uniform for prefix indices \(N/3\le m\le N\) as \(N\to\infty\), with \(A\) fixed. To avoid confusion \(D_m\) is the prefix length. We use \(n_j\) below for endpoints along one chain.

By (5) of [the projection theorem](raw_projection.md), the maximal absolute digit discrepancy on subintervals of the first \(D_m\) letters, divided by \(D_m\), is \(o(1/L)\). This uses monotonicity of \(g\) and comparability of \(m,N\). In particular the relative discrepancy on every prefix ending between \(D_m2^{-d-2}\) and \(D_m\) is \(o(1/L)\), by applying the same estimate at the individual geometric scales. Here \(d=O_A(\sqrt N)\), so the slight enlargement of the range of comparable indices is harmless.

Take \(a_*=\lfloor\lfloor m/2\rfloor/16\rfloor\). Among \(a_*/2\le k\le a_*\) there is a \(k\) satisfying both
\[
       Y_k\le C_1 g(N),\qquad
       E_P\sqrt{M_{k-d}}-E_P\sqrt{M_k}\le o(d/N).                  \tag{6}
\]
In this display \(Y_k\) uses the whole prefix \(D_m\) as in (1) of the projection theorem. Its sum is \(O(Ng(N))\). For the second quantity sum the nonnegative drops of \(E_P\sqrt{M_i}\). Each is used at most \(d\) times, and only a tail tending to zero is used. Take four times each average as a threshold to make the two good sets intersect. The chosen \(k\) grows linearly in \(N\).

Let \(t\) be the largest top index with \(n_k=S^k(t)\le D_m\) and \(n_j=S^j(t)\) for \(j\le k\). At \(n_k\) the discarded end has length less than \(2^k\). Record the actual \(k\)-bit key \(\theta_u\) for each \(0\le u<t\). The empirical probability \(\nu_j\) on these indices at stage \(j\) gives \(u\) weight \(q^j M_j(\theta_u)/n_j\). At stage \(k\), project \(\nu_k\) to keys and denote the resulting density relative to \(Q_k\) by \(a\). Since the prefix is complete at this height, \(a=3^k c/n_k\) for each pair count \(c\). Discarding the end increases densities by at most \(D_m/n_k\), and pairing orientations is conditional averaging. Therefore
\[
 \begin{aligned}
    E_P a^2 M_k^{3/2}&\le(D_m/n_k)^2 Y_k\le C g(N),\\
    E_Q a\log a&\le3\log E_Q a^{4/3}
         \le 2\log(E_P a^2 M_k^{3/2})\le C(1+\log g(N)).            \tag{7}
 \end{aligned}
\]
The middle inequality follows as in (1) of the projection theorem. It uses \(E_Q M_k^{-1}=1\).

## 4. Why the two weightings are close

We claim that
\[
                \max_{k-d\le i\le k}\|\nu_i-\nu_k\|_{\rm TV}=o(1). \tag{8}
\]
For \(x,y>0\) use
\[
       (x-y)_+^2/x^{3/2}
          \le8\left(\sqrt y+\frac{x-y}{2\sqrt y}-\sqrt x\right).
\]
Indeed the right side is \(4(\sqrt x-\sqrt y)^2/\sqrt y\). Take \(x=M_k,y=M_i\). The linear term has expectation zero by the martingale property. Consequently
\[
 \begin{aligned}
 \sum_{u<t}\left(\nu_k(u)-\frac{q^{k-i}n_i}{n_k}\nu_i(u)\right)_+
   &=E_P a(M_k-M_i)_+\\
   &\le \sqrt{8 E_P a^2 M_k^{3/2}
                      (E_P\sqrt{M_i}-E_P\sqrt{M_k})}=o(1).
 \end{aligned}                                                     \tag{9}
\]
Here (6)–(7) apply and \(g(N)d/N=O_A(1)\). The identity on the first line uses the same indices in both samples. Only the loss on the side shown is needed.

Also \(n_{i+1}/(q n_i)=1+\Delta(n_i)/(3n_i)=1+o(1/L)\) throughout these \(d\) steps, by the relative digit estimate in section 3. Indeed \(n_i\ge n_k/2^d\). Multiplying \(O_A(L)\) factors gives \(q^{k-i}n_i/n_k=1+o(1)\) uniformly. This and the equal total probability of \(\nu_k,\nu_i\) give (8). The argument does not require uniform integrability of the reciprocals of the observed tile lengths.

## 5. From the weighted comparisons to every endpoint

Fix \(l=\max_{n\le X}l(n)\). At each \(k-d\le j<k\) choose any cut \(s_j\le t\) and any test \(f_j\) as above. Its centered internal sum up to this cut divided by \(n_j\) is exactly
\[
          \frac{n_{j+1}}{q n_j}
                E_{\nu_{j+1}}\mathbf1_{\{u<s_j\}}F_j(\theta_u).
\]
By (8) and boundedness this differs by \(o(1)\) from
\(y_j=E_{\nu_k}\mathbf1_{\{u<s_j\}}F_j(\theta_u)\), uniformly over the choices. Order these indices by decreasing \(s_j\). For a fixed \(u\) the retained indices form an initial segment. Thus
\[
     \left|\sum_j b_j y_j\right|\le E_Q a Z
        \le C\sqrt{(1+\log l)(1+\log g(N))}\,\|(b_j)\|_2
\]
by (4) and (7). The Euclidean norm of the vector \((y_j)\) satisfies the same bound without the last factor.

The missed starts cost at most \(t(l-1)/n_j\le l(3/4)^j\) by the prefix expansion bound \(S(n)\ge4n/3\). Moving a cut through a tile costs at most \(2^j/n_j\). Both are exponentially small in \(N\) in our range by (1) and \(k\le m/32\). Hence choosing endpoints and total variation tests separately at each \(j\) proves
\[
  \sum_{j=k-d}^{k-1}\left(\max_{1\le n\le n_j}
                        n T_l(n)/n_j\right)^2
       \le C(1+\log l)(1+\log g(N))+o(d).                          \tag{10}
\]
The coefficient of the first term is independent of \(A\).

On \([n_{j-1},n_j]\) the ratio \(n_j/n\) and total harmonic weight are bounded by two. The chain in (10) covers at least
\([D_m(3/4)^d,D_m/3]\) for large \(N\), since \(n_{k-1}\ge n_k/2\) and \(n_{k-d}\le n_k(3/4)^d\). Starting at \(m=N\) and stepping down by \(\lfloor d\log_3(4/3)/2\rfloor\) covers \([\sqrt X,X]\) in \(O(N/d)\) such windows. These indices stay above \(N/3\) until the target interval has been covered. Projection gives \(T_{l(n)}(n)\le T_l(n)\). By (1) and (10),
\[
   \limsup_{X\to\infty}\frac1{\log X}
          \sum_{\sqrt X\le n\le X} \frac{T_{l(n)}(n)^2}{n}
             \le C'/A .
\]
Let \(A\) tend to infinity. Summing over successive square roots of \(X\) proves (2). The conclusion is about the classical sequence itself. No sampling assumption about a typical infinite row occurs in the argument.
