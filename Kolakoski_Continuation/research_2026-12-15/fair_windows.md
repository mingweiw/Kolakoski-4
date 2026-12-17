# The fair growth rate from two-letter counts

16 December 2026

We use the integrations \(v_j\) from one seed with independent **fair** starting colors. Either seed is allowed. Write \(\nu_j\) for the uniform cyclic law of \(v_j\), and set
\[
 \begin{gathered}
 L_j=|v_j|,\quad q=3/2,\quad M_j=L_j/q^j,\quad H_N=\sum_{j<N}M_j,\quad
 \lambda_j=L_{j+1}/L_j,\quad U_j=2\lambda_j-3,\quad
 V_N=\sum_{j<N}U_j^2,\\
 C_N=\frac1N\sum_{j<N}\nu_j,\qquad
 R_N=\frac1{H_N}\sum_{j<N} M_j\nu_j,\qquad
 s=\log_2 q,\qquad u=\lim_j\frac{\log L_j}{j}.
 \end{gathered}
\]
The [fair speed theorem](fair_speed.md) shows that \(u\) exists almost surely and is constant. The two averages over generations below weight **whole word laws** differently. Write \(T_l(B)\) for total variation distance between the length-\(l\) marginals of \(B\) and of the canonical row law \(\rho\).

## Conclusions

Almost surely the following assertions are equivalent:
\[
 \begin{array}{rl}
 \mathrm{(i)} & u=\log q,\\
 \mathrm{(ii)}& C_N[12]+C_N[21]\to 2/3,\\
 \mathrm{(iii)}& C_N\ \text{converges weakly to }\rho .
 \end{array}
\]
In particular it is enough to observe just the proportion of changes. Indeed
\[
             \liminf_N(C_N[12]+C_N[21])\ge q^{-1}e^{2(\log q-u)}.     \tag{1}
\]
No central value for \(u\) is assumed.

For some absolute \(C\), almost surely for all sufficiently large \(N\) and **all** \(1\le l\le N^s\),
\[
 T_l(C_N)\le C\left[
       (l/N^s)^{1/(1+2s)}+
              \sqrt{\frac{\log N}{N}(V_N+\log N)}\right].            \tag{2}
\]
For example if any fixed inverse moment of the normalized seed-2 length grows at most polynomially in \(N\), the second term is absorbed by the first almost surely. In particular every \(l=o(N^s)\) then gives vanishing total variation. This use of a growing inverse moment requires no phase-graph hypothesis.

There is a different bound for \(R_N\). On \(H_N\to\infty\), almost surely for all sufficiently large \(N\), simultaneously at \(1\le l\le H_N^s\),
\[
                     T_l(R_N)\le C(\omega)
                            (l/H_N^s)^{1/(1+2s)} .                  \tag{3}
\]
The constant here can depend on the sampled path. The [one-path theorem](one_path.md) gives sufficient conditions for this divergence and a distributional conclusion beyond the barycenter. Compare the unconditional result for [size-weighted choices](tilted_path.md). None of the almost sure conclusions singles out an individual prescribed color sequence.

## Digit changes and the speed

Use first a fair seed. Let \(\mathcal G_j\) reveal the seed and the first \(j\) colors, and let \(\mathcal G_{-1}\) be trivial. Just before revealing the last orientation, \(\lambda_j/q=1\pm |U_j|/3\) with equal probabilities. Put
\(b_j=-\tfrac12\log(1-U_j^2/9)\). Then
\[
  E(\log(\lambda_j/q)\mid\mathcal G_{j-1})=-b_j,\qquad
  E(1/\lambda_j\mid\mathcal G_{j-1})=q^{-1}e^{2b_j}.
\]
The centered differences are bounded martingale differences, so their Cesàro means vanish almost surely. Thus \(\sum_{j<N}b_j/N\to\log q-u\). Since \(U_j^2/18\le b_j\le U_j^2/16\), (i) is equivalent to \(V_N=o(N)\). In \(v_{j+1}\) the \(L_j\) runs give \(L_j-1\) internal changes and at most one more on the cyclic join. The error from using \(1/\lambda_j\) therefore tends to zero. Jensen gives (1). The canonical change rate is \(2/3\), the run-start probability. Hence (iii) implies (ii), which implies (i).

For the example after (2), the same square-root inequality as in [the one-path argument](one_path.md) gives the supermartingale estimate
\[
                     E\big[\sqrt{M_N}\,e^{V_N/72}\big]\le1 .
\]
By Markov and Borel–Cantelli, \(V_N\le72(2\log N-\tfrac12\log M_N)\) eventually almost surely. A polynomial inverse moment bound gives \(-\log M_N=O(\log N)\) from above almost surely by the same argument with a sufficiently large power of \(N\). A seed 1 delays the first 2 for a finite number of singleton steps almost surely. From that first 2 the recipe is unchanged.

## Two ways to count tile types

Fix \(d\ge1\). For \(j\ge d\) write \(P_j\) for the probability on oriented \(d\)-types obtained by counting their **physical lengths** in \(v_j\) divided by \(L_j\). Let \(p(u)=L_d(u)/(2\cdot3^d)\), \(p_*=\max p\le(2/3)^d/2\). We will use two nonnegative vectors \(A_j\) and respective factors \(m_j\).

| Case | \(A_j\) | \(m_j\) |
|---|---|---|
| Equal weights | \({\bf1}_{L_{j-d}\ge3}\min(1,M_j/M_{j-d})P_j\) | \(1\) |
| Length weights | \({\bf1}_{M_j\le B} M_j P_j\) | \(M_{j-d}\) |

Take \(B\) a fixed positive integer, using \(B=1\) in the first case. The conditional inequalities needed below are coordinatewise:
\[
 E(A_j\mid\mathcal G_{j-d-1})\le m_j p,\qquad
 \max_u E(A_j(u)\mid\mathcal G_{j-r})
       \le\begin{cases}
          (5/6)^r &\text{equal weights},\\
          (3/2)(2/3)^r M_{j-r+1}&\text{length weights}
         \end{cases}\quad(1\le r\le d).                            \tag{4}
\]
Here \(m_j\) is known at \(\mathcal G_{j-d-1}\). Under the tilted law of [the conditional type argument](tilted_path.md), the density through time \(j\) is \(M_{j+1}\) and the corrected vector is \(Z_j=(M_j/M_{j+1})P_j\). Thus the conditional fair expectation of \(M_j P_j\) at the long lag is \(M_{j-d}p\). This proves the first estimate and gives the second case of the short estimate by the same change of measure.

For the equal-weight short estimate, if \(L_{j-d}<3\) the vector vanishes. Otherwise the intervening words have no triples, and a word of length \(m\ge3\) has at least \(\lfloor m/3\rfloor\ge m/5\) twos. Thus \(L_j\ge(6/5)^r L_{j-r}\). Take the partition into \((d-r)\)-tiles at time \(j-r\). To become type \(u\), each such tile needs one particular list of the \(r\) new colors, hence probability at most \(2^{-r}\), since preceding letters permute the lists. It can increase its length by at most \(2^r\). Sum over this partition and divide by the lower bound for \(L_j\). This proves (4).

## A one-sided square estimate

Let \(Y_j=A_j-m_j p\), \(S_n=\sum_{d\le j<n}Y_j\), zero for \(n\le d\). Write \(x_+\) for coordinatewise positive parts. Use clock \(J_n=n\) in the first case, \(J_n=H_n\) in the second. On paths with \(\sup_j M_j\le B\) in the second case, and without this restriction in the first, we claim almost surely
\[
          \|(S_n)_+\|_2^2=O_B(J_n)
             \quad\left(\tfrac13\log_2 J_n\le d\le\log_2 J_n\right)  \tag{5}
\]
for large clock values. In the first case we shall also use
\(\|(S_n)_+\|_2/n\to0\) at each fixed \(d\).

Here are details of the stopping argument. For a dyadic \(K\) restrict the clock to \(J_n\le K\). We have \(\|A_j\|_1\le B\), \(m_j\le B\) on the paths of interest and \(\sum_{d\le j<n}m_j\le K\). In either case \(\sum_{d\le j<n}\|A_j\|_1\le K\). Write \(F(x)=\|x_+\|_2^2\). The scalar positive part has Lipschitz constant one, so
\[
 \begin{split}
 F(S_{j+1})-F(S_j)
   &\le 2\langle (S_{j-d})_+,Y_j\rangle+\|Y_j\|_2^2\\
   &\quad +2\sum_{\substack{1\le r\le d\\ j-r\ge d}}
      \left(\langle A_{j-r},A_j\rangle +m_{j-r}m_j p_*\right).       \tag{6}
 \end{split}
\]
Indeed use \(F(x+y)\le F(x)+2\langle x_+,y\rangle+\|y\|^2\) first. The change in positive part on the last \(d\) steps is bounded above by the sum of the \(A_i\), and below by minus the sum of the \(m_i p\). Pair the upper bound with \(A_j\), the lower with \(-m_jp\).

The sum of the squared norms on the right is at most \(4BK\), and the terms involving \(p_*\) cost at most \(2BK\) including the factor 2, since \(d p_*\le1\). For \(V_{j,r}=\langle A_{j-r},A_j\rangle\), (4) bounds its conditional expectation given \(\mathcal G_{j-r}\) by
\[
                 2B(5/6)^r\|A_{j-r}\|_1
\]
when \(M_{j-r+1}\le B\) in the length case. Only retain indices with \(J_{j-r+1}\le K\), and in the length case impose this last bound on \(M_{j-r+1}\) as well. These conditions are known when conditioning. They retain every term required up to \(J_n\le K\) on the paths of interest. Summed over the retained indices and all lags the predictable contribution is at most \(10BK\), before doubling. For each lag the conditional variance sum of the centered retained terms is \(O_B(K)\) since \(0\le V_{j,r}\le B^2\). Split by index modulo \(r\) and apply Doob's \(L^2\) inequality on each class. As in [the tilted proof](tilted_path.md), Cauchy–Schwarz over the classes and the triangle inequality over lags show that except with probability \(O_B(d^3/K)\) the sum of the maxima of these centered partial sums is at most \(K\). Infinite index ranges are handled by first taking the maximum over a deterministic finite horizon and then increasing that horizon.

For the first term of (6), retain indices with \(F(S_{j-d})\le C_B K\) and \(J_{j-d+1}\le K\), where \(C_B=40B\). The last clock condition is known since \(M_{j-d}\) is already known. Center the scalar product conditionally on \(\mathcal G_{j-d-1}\). By (4) the discarded mean is nonpositive. Before the factor 2 its conditional variance is at most
\[
   E\big[\langle(S_{j-d})_+,A_j\rangle^2\mid\mathcal G_{j-d-1}\big]
                        \le B\,m_j p_* C_B K .
\]
On the retained indices the sum of \(m_j\) is at most \(K\), even without the path restriction. Using the \(d+1\) residue classes the chance that the maximum absolute centered sum exceeds \(K\) is \(O_B((d+1)p_*)\). The same proof with threshold \(K^{3/2}\) gives probability \(O_B((d+1)p_*/K)\).

For \((\log_2 K-1)/3\le d\le\log_2 K\) both first-choice exceptional probabilities sum to a finite number over depths and dyadic clocks. Outside the exceptional events, a first crossing of \(C_BK\) by \(F(S_n)\) at \(J_n\le K\) would have retained all necessary terms. The right side of (6) summed to that time is at most \((26B+4)K<C_BK\). This proves (5) by Borel–Cantelli and \(K/2<J_n\le K\). For fixed \(d\) and equal weights, instead take the stopping level \(C_BK^{3/2}\) and long-sum threshold \(K^{3/2}\). The conditional variance sum is then \(O_B(K^{5/2}p_*)\), so the probability bound is \(O_B((d+1)p_*/\sqrt K)\), still summable over dyadic clocks. This proves the fixed-depth assertion. The length proof applies for every integer \(B\) simultaneously. A finite \(B\) suffices almost surely because \(M_j\) converges.

## The cost of clipping at equal weights

The factor \({\bf1}_{L_{j-d}\ge3}\) omits at most a fixed path-dependent number of terms, since the lengths grow almost surely. For the other factor, put \(X_j=(1-M_j/M_{j-d})_+^2\). Almost surely, for all sufficiently large \(N\) and all \(1\le d\le\log_2 N\),
\[
                 \sum_{d\le j<N} X_j
                      \le C d(V_N+\log N).                         \tag{7}
\]
To prove it let \(D_j=\min(1,\sum_{j-d\le i<j}U_i^2)\). Then
\[
           E(X_j\mid\mathcal G_{j-d-1})
                         \le C E(D_j\mid\mathcal G_{j-d-1}).
\]
Indeed on crossing cumulative squared sign one, charge at most one. Stop the log increments \(\log(1+U_i/3)\) after the first crossing, including the crossing step. The conditional mean is \(-b_i\) and the conditional variance is bounded by \(C U_i^2\). The stopped sum of squared signs is at most \(2D_j\). The squared drift sum is therefore at most \(C D_j\), and conditional orthogonality bounds the second moment of the centered sum by \(C E(D_j\mid\mathcal G_{j-d-1})\). On no crossing use \((1-e^x)_+\le|x|\) on the actual log sum. This proves the comparison.

On each residue class modulo \(d\) the variables \(X_j,D_j\) are known by \(\mathcal G_{j-1}\). For an adapted sequence \(0\le Z_i\le1\) with preceding conditional means \(e_i\), the two exponential bounds
\[
      E e^{\sum_i Z_i-(e-1)\sum_i e_i}\le1,\qquad
      E e^{(1-e^{-1})\sum_i e_i-\sum_i Z_i}\le1
\]
follow by the chords of the exponential on \([0,1]\) and successive conditioning. Apply the first to \(X_j\) and the second to \(D_j\), with threshold \(4\log N\) in each exponent. The union bound over the depths and residue classes is summable over all \(N\). Since \(\sum_j D_j\le d V_N\), this gives (7). Cauchy–Schwarz thus bounds the mass omitted per generation by \(O(\sqrt{d(V_N+\log N)/N})\), besides the finite initial omissions.

## From types to frequencies

For equal weights, (5) implies that the positive excess of the sum of clipped type masses above \(Np\), divided by \(N\), is \(O(\sqrt{2^d/N})\). Restoring the clipped mass costs the preceding bound. Allow a separate symbol for the first \(d\) generations, costing \(d/N\). The positive excess is the total variation distance now that the masses agree. For length weights use \(B\ge\sup M_j\) and \(\sum_{j=d}^{N-1}m_j=H_{N-d}\le H_N\) in (5). The first \(d\) terms cost at most \(Bd/H_N\). Coupling identical types with identical offsets costs at most an additional \((l-1)q^{-d}\) for crossing the tile boundary, just as in the tilted proof.

Choose \(d=\lfloor\log_2(l\sqrt{J_N})/(s+1/2)\rfloor\) to get (2) and (3). For \(u=\log q\), at **fixed** \(d\) both the clipped mass and the positive excess instead tend to zero by (7), the fixed-depth bound and \(V_N=o(N)\). Send \(d\to\infty\) for each fixed \(l\). This finishes the equivalence. All almost sure assertions survive conditioning on either seed.
