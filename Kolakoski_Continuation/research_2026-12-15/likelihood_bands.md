# How often can a two-count test miss a frequency error?

17 December 2026 · Proposed proof for review

Take \(K=1W=122112122\ldots\), \(q=3/2\), \(D_h=2\cdot3^h\). The [linear test](linear_counts.md) concerns a global count at depth \(N\) and a local count at depth \(k=\lfloor N/3\rfloor\). We allow a larger global count here and bound **the set of scales at which a fixed error can occur**. The estimates use no rate of convergence of canonical tile variances.

## 1. The bound and its consequences

Choose constants \(0<\alpha<\beta<\log q/\log3\). At each \(N\) choose any one integer \(\alpha N\le k\le\beta N\), ignoring finitely many initial \(N\). Use the first \(D_N\) starts of \(W\). At height \(h\) read forward until \(h\) trimmed run derivatives first leave a singleton, optionally subject to a cap as in the linear test. Write \(z_h(x)\) for the resulting string. At a uniform site \(x\), use the counts
\[
 C_h(x)=\min_{x\in I,\ 1\le |I|\le D_h}
       \frac{D_h}{|I|}\#\{y\in I:z_h(y)=z_h(x)\},
 \qquad  M=C_N,\quad J=C_k .                                      \tag{1}
\]
The intervals \(I\) of starts lie in the sample. Each comparison includes \(x\). The two intervals can be chosen separately at every site. One may simply use the whole sample globally and the aligned block locally, since the same conclusions hold for larger counts.

For a fixed word length \(w\), let \(E_N\) be the maximum total variation error of the word distribution on any prefix of \(n\) starts with \(D_N/3\le n\le D_N\), compared to the canonical law. Allow lookahead. Using \(K\), or dropping windows crossing the right edge, gives the same results.

**Theorem.** Fix \(A\ge1,\ \epsilon>0\) and choose any cutoffs \(B_N\ge1\). Then
\[
 \boxed{\quad
 \sum_{j\ge1}\ \sup_{2^j\le N<2^{j+1}}
      \frac{N}{B_N}
       \left(E_N-\epsilon-18\,\Pr\{J>A\text{ or }M>B_N\}\right)_+
       <\infty .
 \quad}                                                          \tag{2}
\]
Here \(u_+=\max(0,u)\). The theorem includes the [two calibrated ordinary strings](linear_counts.md), with the same choice of \(k\) and intervals. The constant is deliberately loose. The proof supplies no effective estimate of the sum or the start of its tail.

Suppose \(J\) and \(M/(N L(N))\) are tight, where \(L\ge1\) is nondecreasing. For every \(\delta>0\) the set \(\mathcal B_\delta\) of bands \(j\) containing **even one** index \(N\) with \(E_N>\delta\) satisfies
\[
                 \sum_{j\in\mathcal B_\delta}
                        \frac1{L(2^{j+1})}<\infty .               \tag{3}
\]
Indeed use \(\epsilon=\delta/4\) and large fixed \(A,C\) with \(B_N=CN L(N)\) to make the probability cost eventually less than \(\delta/4\).

* For \(L=1\), every fixed word has its canonical frequency. This extends the linear test to the freely chosen intervals (1).
* For \(L(N)=1+\log N\), bad bands have finite reciprocal sum. This still allows arbitrarily large isolated exceptions.
* Whenever the unrestricted series of \(1/L(2^{j+1})\) diverges, some unbounded sequence of bands has uniformly small errors for all fixed words, by a diagonal choice. In particular any existing digit density must be \(1/2\). Existence does not follow from this last assertion.

The count hypotheses in these applications are open. The series bound (2) holds without any growth assumptions.

## 2. A summable separation estimate

Use either integration convention. Fix an event of depth-\(m\) slots for a fixed \(m\). Retain the tile fractions \(F_a\), mean \(p\), variances \(V_a\downarrow V\), and the two list laws of the [linear test](linear_counts.md). Thus \(\mu_i\) couples \(s+i\) trits with their final \(i\) trits and keeps the two bit lists. The law \(\pi_i\) makes the lists independent. Their ratio is \(R_i\). In this section suppose \(V>0\).

**Lemma.** Fix \(0<c<C<\infty\). There is a \(\gamma>0\) such that
\[
       \sum_{j\ge1}\sup_{\substack{i\ge c2^j,\ s\ge1\\s+i\le C2^j}}
                      \mu_i\{R_i\le e^{\gamma i}\}<\infty .        \tag{4}
\]
Take empty suprema as zero. The bound uses an upper bound on the **whole depth**. The uniform convergence in the preceding paper holds even without it.

Here is the variance estimate behind (4). In one independent uniform trit stream write \(G_{r,a}\) for \(F_a\) read from the \(a+1\) trits ending at time \(r\), counted from one. This convention includes the trit supplying the marked digit. For \(a\le b<r\) these are nested tiles at the same mark, giving
\[
       E(G_{r,a}-G_{r,b})^2\le\tfrac43(V_a-V_b).                  \tag{5}
\]
This is the nested variance identity with the bounded digit tilt. Take a fixed power of two \(l\ge\max(m,1)\) so large that \(\tfrac43(V_l-V)<V/100\).

For \(r=l+1,\ldots,i\), consider either \(n_r=r\) or \(n_r=s+r\), and any deterministic \(l\le h_r<n_r\). Put
\[
             Z=\frac1{i-l}\sum_{r=l+1}^i
                    (G_{n_r,h_r}-G_{n_r,l})^2 .
\]
Its mean is below \(V/100\), and the suprema of its variances over the ranges in (4), including the choices of \(h_r\), are summable in \(j\). We give the details because the suprema are taken **before** summation.

Telescope each squared difference in \(a=l,2l,4l,\ldots\), replacing \(h_r\) by \(\min(a,h_r)\) at each stage. Each increment from \(a\) to \(2a\) has second moment at most \((16/3)(V_a-V_{2a})\). This follows by factoring the difference of two squares and using (5), or from zero when \(h_r\le a\). The increment at \(r\) uses at most the last \(2a+1\) trits there. Thus the covariances vanish at separations exceeding \(2a\). By Cauchy–Schwarz on the remaining pairs, the standard deviation of the **average** of this increment is at most
\[
              \sqrt{\frac{4a+1}{i-l}\,\frac{16}3 (V_a-V_{2a})}.
\]
Apply the triangle inequality in centered \(L^2\). Up to a constant depending on \(c,C\), the standard deviation of \(Z\) is bounded for large \(j\) by
\[
       \sum_{\log_2 l\le u\le j+C_1}
           2^{(u-j)/2}\sqrt{V_{2^u}-V_{2^{u+1}}} ,
\]
where \(C_1\) is fixed. The squares sum to a finite number. Indeed the weights sum to a bounded constant in each row and each column, so apply weighted Cauchy–Schwarz and telescope the variances. This is a version of the [trit window estimate](summable_bands.md) which allows different terminal depths at each time.

In the joint experiment append the fresh trits conditioned on the inner list as in §3 of the linear test. At time \(r\) the original trits give an outer statistic \(O_r\), the inner statistic \(I_r\), and their common depth-\(l\) statistic \(G^o_{r,l}\). The fresh trits give the **same** \(I_r\), since the first \(r\) inner bits are unchanged, and a new \(G^f_{r,l}\). Each of the three averages of squared differences along
\[
                    O_r,\ G^o_{r,l},\ I_r,\ G^f_{r,l}
\]
is an instance of \(Z\). For the first use the original full stream, for the second its last \(i\) trits, and for the third the fresh stream. No independence between these averages is needed. By Chebyshev the probability that any exceeds \(V/40\) has summable suprema. Else the mean of \((O_r-G^f_{r,l})^2\) is at most \(9V/40<V/3\).

Under the independent list law with the same fresh-position kernel, the probability of this last mean being at most \(V/3\) is exponentially small in \(i\) by the residue class argument in the linear test. The likelihood is unchanged by appending the common kernel. Take \(\gamma\) smaller than the exponential rate and transfer this event on \(R_i\le e^{\gamma i}\). The complementary event was just bounded by a summable sequence. This proves (4).

## 3. A lower cutoff in the likelihood calculation

For \(0<\lambda<1/4,\ C_0\ge1\), use
\[
             H_i=1+C_0\min(1/R_i,1/\lambda),\qquad
             u_{s,i}=E_{\mu_i}\log H_i .
\]
Under \(\mu\) the reciprocal likelihood is a supermartingale. Truncating it from above preserves this property by concavity. For fixed cutoffs the suprema of \(u_{s,i}\) over the ranges of (4) are summable since
\[
          u_{s,i}\le \log(1+C_0/\lambda)
                   \mu_i\{R_i\le e^{\gamma i}\}+C_0e^{-\gamma i}.
\]
The lower cutoff on \(R_i\) avoids any need to multiply the small probabilities by their own logarithms.

Let \(d=m+1\) and \(0<\eta\le1/4\). A bad pair has \(R_i>(1+\eta)R_{i-d}\). On a bad pair with \(2\lambda\le R_i\le C_0\), \(H_i/H_{i-d}\le1/(1+\eta/2)\), even if the preceding reciprocal was truncated. The argument of (9) in the linear test applies. Choose \(0<\xi<1\) with \((1-\xi+\log3/\log q)\beta<1\), and use
\[
         s=N-k,\quad b_0=\lceil\xi k\rceil,\quad b_0\le b\le k,
               \quad a=s+b,\quad i=b+1 .
\]
Then \(b_0+1-d\) is at least a fixed positive multiple of \(N\) for large \(N\). Summing the expected log drops in each residue class gives
\[
 \begin{aligned}
  \sum_{b=b_0}^k Q_{s+b}\{\text{bad},\ 2\lambda\le R_{b+1}\le C_0\}
     &\le \frac{27}{\eta^2}\sum_{i=b_0+1-d}^{b_0}u_{s,i}\\
     &\le e_j,\qquad 2^j\le N<2^{j+1},\qquad \sum_j e_j<\infty .
 \end{aligned}                                                    \tag{6}
\]
The first bound uses the factor \(3/2\) to remove the digit tilt. All fixed constants may affect the sequence \(e_j\).

In **any** depth-\(a\) tile of length \(L\), the fraction discarded for \(R_{b+1}<2\lambda\) is at most \(8\lambda/3\). To see this, write \(g\) for the next normalized length factor, between \(2/3\) and \(4/3\). For a type with \(n\) copies, each of its depth-\(b\) slots has frequency \(n/L=gR_{b+1}/D_b\) in the large tile. Sum over at most \(D_b\) slots. This estimate needs no assumption on the count at the observed site.

## 4. Applying the estimate inside the sample

We record the cost of choosing the two comparison intervals. For each marked occurrence of a particular slot passing a count test, select a witnessing interval. Cover their union by a subfamily minimal under deletion. Its overlap is at most two. Indeed among three intervals sharing one point, the intervals reaching farthest left and farthest right cover the other, with a redundant interval also in the case of a tie. Every occurrence of this slot in a witness matches the chosen string since the slot determines it. Thus the number of passing occurrences is at most the threshold times the sum of the retained lengths divided by the relevant \(D_h\).

It follows that among sites with \(M\le B_N\), each \(N\)-slot occurs at most \(2B_N\) times. Projecting gives domination by \(2B_N Q_a\) for every \(a\le N\). Among sites with \(J\le A\) in any interval of length \(L\), a given \(k\)-slot occurs at most \(2A(L+2D_k)/D_k\) times, since the witnesses extend by at most \(D_k\) on either side. Hence each \(b\)-slot occurs at most \(6AL/D_b\) times there if \(L\ge D_k\). In a complete large tile of this length, the fraction with \(J\le A\) and \(R_{b+1}>C_0\) is at most \(9A/C_0\) by the formula for \(n/L\). With the whole sample for \(L\), this argument also gives domination by \(2A Q_k\) using containment of witnesses.

Let \(\Delta\) be the largest absolute error in the chosen slot event on any prefix through \(D_N\), normalized by \(D_N\). Write \(P_N=\Pr\{J>A\text{ or }M>B_N\}\). For \(V>0\) apply the [tile discrepancy estimate](local_likelihood.md) and average over the band of \(b\)'s. The result is
\[
 \Delta\le\frac{1+2^N}{D_N}
   +6\left[\eta+P_N+\frac{8\lambda}{3}+\frac{9A}{C_0}
       +\frac{2B_N D_k}{q^{s+b_0}}
       +\frac{2B_N e_j}{k-b_0+1}\right].                          \tag{7}
\]
The penultimate term counts the slots of shorter large tiles. Its factor \(D_k/q^{s+b_0}\) is exponentially small by the choice of \(\xi\). The very first term covers site zero and the last incomplete tile. Choose \(\eta,\lambda\) small and \(C_0\) large for any fixed tolerance. The other terms after subtracting \(6P_N\) and that tolerance have summable band suprema after multiplication by \(N/B_N\), since \(k-b_0+1\) is at least a positive multiple of \(N\).

For \(V=0\), (3) of the linear test with \(2A\) in the variance term gives the assertion immediately, since the positive part is eventually zero. For ordinary readings, the fixed extra depth \(t\) and endpoint discards in §4 there contribute an arbitrarily small constant by taking \(t\) large. On the retained sites replace \(A,B_N\) by \(3^t A,3^t B_N\) in the domination bounds. To justify the interval argument apply it at the increased depth, where any retained slot specifies the reading. All occurrences of such a slot have the same available space to the right. Then project. The multipliers are constant for the entire series.

Finally choose \(m\) so that \((w-1)/q^m\) is smaller than a prescribed fraction of \(\epsilon\). Take the maximum over finitely many slot events, bound a maximum of positive parts by their sum, and use the factor three for prefixes of at least \(D_N/3\) starts. The resulting tail coefficient is 18. The fixed boundary errors for \(K\) and for lookahead can be absorbed in the tolerance. This proves (2).

The [finite checks](verify_likelihood_bands.py) use exact probabilities for the truncated reciprocal estimate, complete interval families and nested trit differences. The series assertion is analytic.
