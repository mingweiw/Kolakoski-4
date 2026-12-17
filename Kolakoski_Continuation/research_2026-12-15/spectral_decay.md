# From gaps at selected heights to rates for word frequencies

15–16 December 2026

This is a conditional result about the phase permutations. A loss of variance in the physical law controls a change of measure **at a particular range of heights**. The information from higher up in a tile can be separated from the information near the marked site. This separation gives a recurrence strong enough to propagate a rate.

Write \(q=3/2\). Let \(A_j\) be the expected square of the mean digit sign in the containing \(j\)-tile at a canonical mark, \(A_0=1\). Let \(c_m\) be the smallest length of an \(m\)-tile from seed 2 divided by \(q^m\). Let \(\delta_h\) be the odd spectral gap of the two permutations \(g_1,g_2\) at depth \(h\), with four arrows of weight \(1/4\). These are the quantities of [the phase graph proof](phase_gap.md). All logarithms are natural.

## Result

Fix \(0<\alpha\le1\). Suppose there are \(m\ge1\), \(g>0\), and a constant \(L\) such that
\[
   g>\frac{95 A_m}{32c_m},
   \qquad
   \text{for every sufficiently large }n
   \text{ some }h\in[n-Ln^{1-\alpha},n]\text{ has }\delta_h\ge g .
   \tag{1}
\]
For instance the height-28 interval certificate gives a sufficient choice \(m=120,\ g=9.0164\cdot10^{-8}\) by [the remote phase calculation](phase_tail.md). The height 120 here is used for an upper bound on \(A_m\). **We have no proof that the later gaps satisfy (1).** Setting \(\alpha=1\) allows any bounded gaps between the successful heights.

Under (1), there are positive constants \(C,\beta\) for which
\[
                             A_h\le C e^{-2\beta h^\alpha}.          \tag{2}
\]
In particular the length martingale is regular in the sense of [the moment theorem](regularity.md). There is an analogous estimate for every centered bounded function of any fixed number of address trits and the digit. Thus the canonical law is horizontally ergodic. At \(\alpha=1\), (2) gives exponential decay in height.

For a consequence for the **prescribed word** \(W=221121\ldots\), use the address multiplicity \(n_N(x)\) in its first \(D_N=2\cdot3^N\) sites, including the occurrence at \(x\), and \(\Gamma_N=D_N^{-1}\sum_x n_N(x)\).

1. Under (1) it suffices for **all canonical frequencies** that \(\log n_N(x)=o(N^\alpha)\) in probability at uniform sites in this prefix.
2. Under (1) and \(\log\Gamma_N=o(N^\alpha)\) there is \(\eta>0\) such that, for every sufficiently large prefix length \(M\), the empirical distribution of windows of length up to \(\exp(\eta(\log M)^\alpha)\) has total variation distance at most \(\exp(-\eta(\log M)^\alpha)\) from its canonical distribution. Use all \(M\) starts and read past the end, or use only complete windows. Thus at bounded gaps in (1) this comparison holds at a **positive power** of \(M\), with a power saving in the error.

These conclusions also hold for \(K=1W\). The hypotheses in the two statements are sufficient observations, separate from the spectral hypothesis. No boundedness of \(\Gamma_N\) is required.

## A comparison with an arbitrary subdivision

Let \(f\) be a function with \(|f|\le1\) of the marked \(d\)-address, **odd** under complementing the physical digit. At \(h\ge d\) let \(U_h\) be its average over all offsets of the \(h\)-tile. Thus \(U_h\) is determined by the unmarked oriented tile, and is odd under the last color flip. Put
\[
 a_h=E_\rho U_h^2,\qquad b_h=\sqrt{a_h}\quad (h\ge d),
 \qquad b_h=1\quad (0\le h<d).
\]
Averages within a larger tile are weighted by lengths, so \(E_\rho(U_j-U_h)^2=a_j-a_h\) for \(d\le j\le h\). This uses uniformity of the marked offset given the type. In particular \(b_h\) decreases. The digit sign gives \(d=0,\ a_h=A_h\).

Use the constants
\[
       C_0=\sqrt{95/(32c_m)},\qquad D_0=4C_0+\sqrt{g(2/c_m-1)} .
\]
At any successful height \(h\ge m+d\), for **every** subdivision \(m=k_0<k_1<\cdots<k_l=h\),
\[
 \boxed{\displaystyle
 \sqrt g\, b_h
 \le D_0\sqrt{b_{h-m}^2-b_{h+5}^2}
    +C_0\sum_{i=1}^l b_{h-k_i}\sqrt{A_{k_{i-1}}-A_{k_i+4}} .}
 \tag{3}
\]
It is important that the two factors in the sum refer to *opposite ends* of the list of phases. In particular \(A\) on the right is always for the digit, even for an arbitrary \(f\).

### The remote part of a tile

At a fair seed-2 phase list \(\phi\), write \(W_j=L_j(2,\phi)/q^j,\ r_j=W_j/W_m\) for \(j\ge m\). In this proof \(W_j\) denotes a normalized length. Use the increasing fields \(\mathcal F_j\) revealing colors 1 through \(j-1\), keeping the final color of the current word hidden. The \(r_j\)'s form a martingale. For \(m\le j\le h\) we have
\[
          E[r_h U_h^2\mid\mathcal F_j]\le r_j b_{h-j}^2.            \tag{4}
\]
Here and below, a phase expression for \(U_h\) uses seed 2. For \(h-j<d\) this follows from \(|f|\le1\). Otherwise the \(j\)-step word is already fixed up to the next fair color, with length \(L_j\). Expand each letter through \(h-j\) steps. That letter is fair before choosing color \(j\), and its entering phase list is uniform since previous letters permute the lower colors. Thus, with the actual descendant length as weight, each summand has the canonical law after normalization. Averaging the squared subtile means in the whole tile gives equality on the right of (4). Squaring their weighted average gives the inequality. No independence of subtiles is involved.

At \(j=m\), the loss in this Jensen inequality is the squared difference of the two means averaged on the marked tile. Restricting to seed 2 costs at most a factor 2 relative to the fair seed, and dividing by \(W_m\) costs at most \(1/c_m\). Consequently
\[
 \|F_h\|^2= E r_h U_h^2
       \ge a_{h-m}-\frac{2}{c_m}(a_{h-m}-a_h),
       \qquad F_h=\sqrt{r_h}\,U_h .                              \tag{5}
\]
The function \(F_h\) is odd under the last flip.

### The change of measure on an edge

Use either \(\psi=g_2\phi\) or \(\psi=g_1g_2\phi\). Denote quantities there by \(t_j=W_j(\psi)/W_m(\psi)\) and \(U'_h\). The permutation respects the fields \(\mathcal F_j\). Recall the two pairs of 2's in the upper strings \(22\) and \(212\) and the constants
\[
                 (s,K_s)=(1,6),\quad (5,486/50),
\]
respectively. The [two-endpoint comparison](phase_gap.md) gives
\[
 E\frac{r_h t_h}{r_h+t_h}(U_h-U'_h)^2
             \le \frac{K_s}{c_m}(a_h-a_{h+s}).
\]
The martingale calculation with \(H(r,t)=(r-t)^2/(r+t)\) in the same proof gives
\[
    E H(r_{j+1},t_{j+1})-E H(r_j,t_j)
              \le \frac{K_s}{8c_m}(A_j-A_{j+s}).
\]
In the latter inequality the increments of length are controlled by the digit, explaining the choice of \(A\).

Put \(v_j=r_j+t_j\), \(w_j=(r_j-t_j)/v_j\). Under the consistent density \(v_j/2\), \(w_j\) is a martingale starting at zero. Indeed \(v_j w_j\) and \(v_j\) are both martingales for fair phases. Therefore, for \(m\le i<j\le h\),
\[
   E v_h(w_j-w_i)^2
    = E H(r_j,t_j)-E H(r_i,t_i)
    \le \frac{sK_s}{8c_m}(A_i-A_{j+s-1}).                        \tag{6}
\]
For the last bound each single decrement occurs at most \(s\) times.

For positive \(r,t\) and reals \(u,v\), split the difference as
\[
 \sqrt r\,u-\sqrt t\,v
   =(\sqrt r-\sqrt t)\frac{ru+tv}{r+t}
       +\frac{t\sqrt r+r\sqrt t}{r+t}(u-v).
\]
The two magnitudes are at most \(|(r-t)/(r+t)|\sqrt{ru^2+tv^2}\) and \(\sqrt{2rt/(r+t)}\,|u-v|\), respectively, by Cauchy–Schwarz. For the first use \(w_h=\sum_i(w_{k_i}-w_{k_{i-1}})\) and the triangle inequality in \(L^2\). Each difference is \(\mathcal F_{k_i}\)-measurable, so (4) at both endpoints and then (6) give
\[
 \|F_h(\phi)-F_h(\psi)\|_2
 \le \sqrt{2K_s/c_m}\sqrt{a_h-a_{h+s}}
 +\sqrt{\frac{sK_s}{8c_m}}\sum_i b_{h-k_i}\sqrt{A_{k_{i-1}}-A_{k_i+4}} .
\]
Changing variables by \(g_2\), the norm on the \(g_1\)-edge is at most the sum of these two bounds. Taking the graph norm costs the factor \(\sqrt{6+(\sqrt 6+\sqrt{48.6})^2}/2<\sqrt{95}/2\) on the common terms after factoring out \(\sqrt{sK_s}\). Apply the gap to \(F_h\), use (5) and increase each local variance loss to \(a_{h-m}-a_{h+5}\). This proves (3).

## Propagating the digit bound

Take \(b_j=\sqrt{A_j}\) until the end of this section. Set \(d_0=C_0 b_m<\sqrt g\). First \(b_j\to0\). Apply (3) on the two intervals separated at \(\lfloor h/2\rfloor\) and take a limit along the successful heights. The local difference and the term from the later interval vanish by monotonicity and boundedness. The first interval contributes at most \(d_0 b_{\lfloor h/2\rfloor}\), which proves the claim.

For each sufficiently large \(H\), choose a successful height \(h\) just **before** \(H-4\), so
\[
           5\le H-h\le 5+L H^{1-\alpha}.
\]
In particular \(h/H\to1\) uniformly over these choices and \(H^\alpha-h^\alpha=O(1)\) by the mean value theorem. Below \(H\) need not be a successful height.

### A polynomial bound first

Take fixed \(\ell\ge m\) and \(m<k<h-\ell\). Use three intervals with dividing points \(k,h-\ell\) in (3). Monotonicity gives
\[
 \sqrt g\, b_H
 \le (D_0+C_0)\sqrt{b_{h-\ell}^2-b_H^2}
                   +d_0 b_{h-k}+C_0 b_\ell b_k .                  \tag{7}
\]
Choose a small \(\theta\in(0,1/2)\) with \(d_0/(1-\theta)^2<\sqrt g\). Set \(k=\lfloor\theta h\rfloor\), and choose \(\ell\) large enough that
\[
                 \frac{d_0}{(1-\theta)^2}
                      +\frac{C_0 b_\ell}{\theta^2}<\sqrt g .
\]
If \(H\) is a first violation of \(b_H\le B/(H+1)^2\), divide (7) by \(b_H\). The first term on the right is bounded by
\[
     (D_0+C_0)\sqrt{((H+1)/(h-\ell+1))^4-1}=o(1).
\]
The other two terms have upper limits at most the preceding strict bound, uniformly in \(B\). Thus a first violation cannot occur at sufficiently large \(H\). Choose \(B\) to cover the remaining finite range. We have proved \(b_j=O((j+1)^{-2})\).

### A stronger bound

Fix \(B>2\sup_j (j+1)^2 b_j\). We will obtain
\[
                b_j\le B(j+1)^{-2}\exp(-\lambda j^\alpha)       \tag{8}
\]
for sufficiently small \(\lambda>0\). This time choose a fixed large \(k>m\) and split at \(k,h-k\), dividing the middle portion into individual steps. The result is
\[
 \sqrt g\,b_H
   \le (D_0+C_0)\sqrt{b_{h-k}^2-b_H^2}+d_0 b_{h-k}
                  + C_0\sum_{j=k+1}^{h-k} b_{j-1} b_{h-j}.        \tag{9}
\]
At a first violation of (8),
\[
 \frac{b_{h-k}}{b_H}
   \le \left(\frac{H+1}{h-k+1}\right)^2
                     e^{\lambda(H^\alpha-(h-k)^\alpha)} .
\]
With \(k\) fixed this can be made arbitrarily close to 1 by first restricting to large \(H\), then taking \(\lambda\) small. Thus the first two terms in (9), divided by \(b_H\), cost at most \(d_0+o(1)\) in this order of choices.

By subadditivity of \(x^\alpha\), \((j-1)^\alpha+(h-j)^\alpha\ge(h-1)^\alpha\). For large \(H\) with \(H\le2h\), the sum after division by \(b_H\) is at most
\[
      B e^{\lambda(H^\alpha-(h-1)^\alpha)}
                   \sum_{j=k+1}^{h-k}\frac{(H+1)^2}{j^2(h-j+1)^2}
          \le \frac{32B}{k}\,e^{\lambda(H^\alpha-(h-1)^\alpha)} .
\]
Indeed at least one of \(j,h-j+1\) is at least \((h+1)/2\). Choose \(k\) so \(64C_0 B/k<(\sqrt g-d_0)/2\), then a lower cutoff for \(H\) and an upper bound on \(\lambda\) so the exponential here is at most 2 and the first two costs fit within the remaining margin. Finally decrease \(\lambda>0\) to cover the finite initial range, possible by the strict choice of \(B\). This excludes every first violation, proving (8).

## All address observables

Return to the original odd \(f\). With \(B,\lambda\) as in (8), there are \(C_1,\beta>0\) independent of \(f,d\) with
\[
                     b_H\le C_1 e^{-\beta H^\alpha}
                                          e^{\beta d^\alpha}.    \tag{10}
\]
To see this let the subdivision in (3) begin with \([m,k]\) for fixed \(k>m\) followed by unit steps up to \(h\). At a first violation above \(d\), compare to \(b_H\). The first term has ratio at most
\[
            D_0\sqrt{\exp(2\beta[H^\alpha-(h-m)^\alpha])-1}.
\]
The initial interval contributes at most \(d_0\exp(\beta[H^\alpha-(h-k)^\alpha])\). For the remaining sum use the previous bounds for \(b_{h-j}\), valid also below \(d\) if \(C_1\ge1\), and (8). This gives at most
\[
      C_0 B e^{\beta (H^\alpha-(h-1)^\alpha)}
                 \sum_{j>k} e^{-(\lambda-\beta)(j-1)^\alpha}.
\]
Choose \(\beta\le\lambda/2\), take \(k\) large, then decrease \(\beta\) as needed. All three terms together are strictly less than \(\sqrt g\) at large \(H\) with \(h\ge d+m\). If \(h<d+m\), the difference \(H^\alpha-d^\alpha\) is bounded above by a constant independent of \(d\). Choosing \(C_1\) large covers this case and the finite initial range. This proves (10). We may require \(\beta\le1\).

For a centered function with \(|f|\le1\), split into its odd and even parts by flipping the digit only. Each part is centered. If \(d=0\), the even part vanishes. Otherwise the even part is a function of the trits alone. Sum it on each complete run to obtain a function of the parent \((d-1)\)-address. At parent digit 1 use the singleton value, at digit 2 the sum of the first- and second-child values. The resulting function has mean zero since its expectation is \(q\) times the old one. It has magnitude at most 2. Its mean on the \((H-1)\)-tile is multiplied by \(L_{H-1}/L_H\) on descending to the \(H\)-tile. In the length-weighted squared norm the cost of this descent is at most \(1/q\), since \(L_{H-1}\le L_H\). Apply (10) at each step and sum by the triangle inequality. As \((H-i)^\alpha\ge H^\alpha-i^\alpha\), we get, uniformly in \(0\le d\le H\),
\[
              \|U_H(f)\|_{L^2(\rho)}
                       \le C_2 e^{C_3 d-\beta H^\alpha}.          \tag{11}
\]
For example \(C_3=4\) suffices. The exponent \(\beta\) is independent of the address depth. Ergodicity follows also directly from (11). The integral of a fixed centered address function on a shift-invariant event equals that of its tile mean there, by stationarity across the offsets. The address fields generate the row modulo null sets. For instance, a length-\(n\) window meets an internal \(d\)-cut with probability at most \((n-1)q^{-d}\), and the same estimate holds in reverse.

## Applying (11) to an arbitrary prefix

Fix \(D_{N-1}<M\le D_N\). Apply the estimate first to \(W[0:M]\) and a centered \(d\)-address function. Each complete \(N\)-tile contributes its tile mean times its length. Omitting the terminal partial tile costs at most \(2^N/M\). With respect to uniform \(N\)-addresses, the density of the complete part divided by \(M\) is bounded by \(3\) times the full \(D_N\)-prefix multiplicity. Its squared norm is therefore at most \(9\Gamma_N\). Cauchy–Schwarz and (11) give a bound on the empirical mean of
\[
                 3 C_2\sqrt{\Gamma_N}e^{C_3d-\beta N^\alpha}
                                      +2^N/M .                    \tag{12}
\]
Alternatively truncate the complete-part density at \(3R\), giving the same bound with \(\Gamma_N\) replaced by \(R\) and an additional \(3\Pr_{x<D_N}\{n_N(x)>R\}\). For the truncation, the density has integral at most one and the excess is supported where the full count exceeds \(R\). In particular the first conclusion follows for each fixed \(d\) using \(R=e^{\beta N^\alpha}\).

Apply the estimate to the indicator of **any set** of \(d\)-addresses minus its canonical probability. No sum over individual addresses is needed to bound total variation. For ordinary windows, the \(d\)-address fixes the word unless it runs off the end of the containing tile. Maximal coupling therefore costs at most the address distance plus the canonical probability \((n-1)q^{-d}\) of a possible overrun. More precisely this quantity bounds that probability by a union bound. Take \(d=\lfloor\kappa N^\alpha\rfloor\) with \(0<\kappa<\min(1,\beta/(2C_3))\), and \(n\le\exp(\kappa(\log q)N^\alpha/2)\). Under the moment condition in statement 2 both terms decay at least as \(\exp(-cN^\alpha)\) for some \(c>0\). The first conclusion without a rate follows by taking \(d\) large after the prefix limit for fixed \(n\). Inserting the initial 1 or dropping starts that cross the prefix boundary costs at most \(O(n/M)\). This proves both assertions.

The trit law and the physical weights here are canonical. No claim that the empirical address multiplicity assumptions hold is used in deriving (2) or (11). In particular the finite gap tables cannot be substituted for the asymptotic quantifier in (1).

## An explicit test that would settle the order of smooth complexity

The following stronger hypothesis has a separate benefit. Use only the odd gap of the **unweighted** graphs.
\[
                     \delta_h\ge 1/20\qquad\text{for all }h\ge200 . \tag{13}
\]
In particular, no assumption on counts in the prescribed sequence enters this test for the full smooth language. The starting height cannot be silently replaced by an unknown threshold in the numerical estimates that follow.

Under (13) one has
\[
 \begin{aligned}
   \sqrt{A_h} &\le \frac{e^{-h/15000}}{8000(1+h/100000)^2}
                                                   &&(h\ge100),\\
   \sup_h E_{\rm fair}(X_h^{-2}+X_h^4)&<\infty,
                         && X_h=L_h(2,\phi)/q^h,\\
   \Psi(t)&=t\log q &&(-2\le t\le4),\\
   P(n)&=\Theta(n^\gamma), &&\gamma=\log3/\log q.
 \end{aligned}                                                     \tag{14}
\]
In fact \(P(n)/(n+3)^\gamma\) then has the positive continuous one-periodic profile in [the counting theorem](dilation.md), with argument \(\log_q((n+3)/6)\). The [oscillation estimate](oscillation.md) proves it is nonconstant under this same hypothesis, with liminf below \(0.05008\) and limsup above \(0.0513523\). The error in the profile formula is \(O(n^{-c})\) for some \(c>0\), by [the rate argument](thin_gap.md). Replacing the pressure statement by just an equality of exponents would lose the constant-factor bounds in (14).

For the classical word, (13) together with
\[
                        \Gamma_N=O(\exp(N/32000))
\]
suffices for total variation error \(O(M^{-1/100000})\) for **all** window lengths up to \(M^{1/100000}\) at every large prefix length \(M\). Even this growth condition on the multiplicities is unproved.

### Verification of the rate

In (3) take \(m=100\), \(c=49/100\le c_m\), \(g=1/20\). Use
\[
     \lambda=1/15000,\qquad B=1/8000,\qquad K=100000,\qquad J=10000,
     \qquad E(x)=B e^{-\lambda x}(1+x/K)^{-2}.
\]
With \(\epsilon=1/8192,\ C=10356958/8192\), the [height-28 complete-tile estimate](phase_tail.md) gives \(|\Delta|\le\epsilon L+C\) for every tile at height at least 28. Starting at \(l_{30}=95689\) iterate \(l_{j+1}=\lceil(q-\epsilon/2)l_j-C/2\rceil\). Then \(l_m=199637055115630075\) is a lower bound on the seed-2 length, and the bounds increase thereafter. In particular
\[
 c_m\ge l_m/q^m\ge c,\quad
 A_m\le\epsilon^2+(2\epsilon C+C^2)/q^m<E(2m+4)^2,\quad
                     \epsilon+C/l_m<E(2m+4).
\]
This proves the first bound in (14) for \(m\) through \(2m+4\), by monotonicity of \(A_h\). It also supplies a uniform bound on \(|U_h|\) **at seed 2** for \(h\ge m\). Thus in each term of (3) for the digit we may replace \(b_{h-k_i}\) by \(E(h-k_i)\) below the starting range \(h-k_i<m\). This follows by using the uniform bound in (4).

Retain (5) on the left side of (3), before taking a separate square root for the lost norm. Also use the actual \(K_s\) in the first, local term of the edge comparison. Since \(6+(\sqrt 6+\sqrt{486/50})^2<38\), one obtains
\[
 \sqrt{g\,[b_h^2-u(b_{h-m}^2-b_h^2)]_+}
 \ \le\ D\sqrt{b_h^2-b_{h+5}^2}+C_0'\,T,\qquad
 D^2=19/c,\quad (C_0')^2=95/(32c),\quad u=2/c-1 ,                \tag{15}
\]
where \(T\) is the sum in (3), with the replacement just described.

Suppose \(H=h+5>2m+4\) is the first violation of the desired bound. Then \(h\ge200\) and \(h-m\ge m\). In (15) take steps of length \(J\) beginning at \(m\), shortening only the last step. A summand in \(T\) is at most \(E(x)E(y)\) with \(x=k_{i-1},\ y=h-k_i,\ h-J\le x+y\le h\). Dividing by \(E(h)\), it is at most
\[
  B e^{\lambda J}(1+J/K)^2
                 \big((1+x/K)^{-1}+(1+y/K)^{-1}\big)^2 .
\]
The sum of \((1+x/K)^{-2}\) over the steps is at most \(1+K/J\), by comparison with the integral. For \(y\) in reverse order it is at most \(2+K/J\), allowing one short step. Hence
\[
        T\le S E(h),\qquad
        S=2B e^{\lambda J}(1+J/K)^2(3+2K/J)<0.013552.
\]
Here \(\sqrt{A_x-A_{k_i+4}}\le\sqrt{A_x}=b_x\) uses \(x\ge m\) and the earlier cases of the bound.

Put \(\mu=\lambda+2/K\). The rational comparisons in [verify_decay.py](verify_decay.py) give
\[
           \sqrt{g(1-u(e^{2m\mu}-1))}
                      > D\sqrt{10\mu}+C_0' S.                     \tag{16}
\]
If \(b_{h-m}\le E(h-m)\), then \(b_{h-m}/E(h)\le e^{m\mu}\) and \(b_{h+5}/E(h)>e^{-5\mu}\). To justify the comparison even if \(b_h<E(h)\), square (15), bounding the right by
\[
       (D^2/p)(b_h^2-b_{h+5}^2)
                      +((C_0')^2/(1-p))\,T^2
\]
with \(p=D\sqrt{10\mu}/(D\sqrt{10\mu}+C_0'S)\). This uses the optimal split for the upper bounds at \(b_h=E(h)\). On moving the \(g(1+u)b_h^2\) term to the right the coefficient of \(b_h^2\) is positive, as \(D^2>g(1+u)\). We may therefore use \(b_h\le E(h)\) in that rearranged inequality. Now \(1-e^{-10\mu}\le10\mu\) contradicts (16).

### Moments, complexity and transfer

From the same complete-tile bound and \(L_{j+1}=(3L_j+\Delta_j)/2\), there are constants \(c_*,C_*>0\) with
\[
              c_*(1-\epsilon/3)^j\le X_j\le C_*(1+\epsilon/3)^j .
\]
For the lower bound one starts with \(l_{30}>C/(1-\epsilon)\), the fixed point of the lower affine recursion. At seed 2 and \(j\ge1\), the next length ratio divided by \(q\) is \(1\pm U_j/3\), conditionally on the information before choosing the final color. For \(t=-2,4\), Taylor's formula on \([2/3,4/3]\) gives
\[
 E X_{j+1}^t-E X_j^t
     \le C_t E X_j^t U_j^2
     \le 2C_t A_j\max_\phi X_j(\phi)^{t-1}.
\]
Both upper bounds are summable because \(3\log(1/(1-\epsilon/3))<2\lambda\) and \(3\log(1+\epsilon/3)<2\lambda\). Thus the moments are bounded. All intermediate moments have a uniform upper bound by interpolation. Jensen applied to a power or its inverse bounds them away from zero. This proves the pressure formula in (14). Since \(2>\log 2/\log q\), [the short-tile theorem](weak_tails.md) and [the profile theorem](dilation.md) now give the remaining assertions.

For any odd address observable bounded by 1 at depth \(d\), the same induction using (15) gives
\[
                 b_H\le e^{\lambda(d+204-H)} .
\]
This bound is trivial through \(d+204\), including the convention \(b_i=1\) below \(d\). For a first violation take \(h=H-5\) and the same subdivision. Relative to \(e^{\lambda(d+204-h)}\), the \(x,y\) term in \(T\) is at most \(B e^{\lambda J}(1+x/K)^{-2}\) by the digit estimate and the earlier cases for the observable. Hence the total relative bound is at most \(B e^{\lambda J}(1+K/J)<S\). The same squared inequality works with \(\lambda\le\mu\). Descending the even parts as in (11) gives an upper bound \(2^{d+1} e^{\lambda(d+204-H)}\) for centered functions bounded by 1. Indeed the successive sup norms grow by at most two per step.

Finally take \(d=\lfloor N/18000\rfloor\) in (12). The verified comparisons
\[
 \frac1{64000}+\frac{\log 2+\lambda}{18000}
                  +\frac{\log 3}{100000}<\lambda,\qquad
              \frac{2\log 3}{100000}<\frac{\log q}{18000}
\]
give the stated total variation bound, including the possible overrun and the partial end tile. The proof of the explicit test uses the search through height 28, the minimum at 30, and a separate assumption at **every** height from 200 onward. The [checker](verify_decay.py) uses rational bounds on exponentials, logarithms and sums of square roots. It also tests (4) and the identity underlying (6) by literal expansions at small heights. It does not assume a computed eigenvector gives a lower bound.

A separate [information comparison](phase_information.md) improves the numerical threshold when the gap hypothesis is a **lower limit** on every sufficiently large level. It uses that hypothesis to prove regularity first, then [the rate argument with inverse moments](thin_gap.md).
