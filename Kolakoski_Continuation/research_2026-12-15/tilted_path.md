# An unconditional single-path theorem with growing word lengths

16 December 2026

Take \(q=3/2\), and write \(s=\log_2 q=0.58496\ldots\). The sampling rule in this note can be executed starting from one digit. It is important to choose the color with the stated probabilities. Neither equal probabilities nor a prescribed constant color give this rule.

## Sampling and conclusions

Choose the initial digit \(a\) with probability \(a/3\) and put \(v_0=a\). Given \(v_j\), let \(x,y\) be its two alternating run integrations and \(S(v)\) the sum of the digits of \(v\). Choose \(v_{j+1}=x\) or \(y\) with probabilities
\[
                        \frac{S(x)}{3S(v_j)},\quad
                        \frac{S(y)}{3S(v_j)}.                      \tag{1}
\]
The two words are complementary of length \(S(v_j)\). Write \(\lambda_j=S(v_j)/|v_j|\) and \(a_j=q/\lambda_j\). A cylinder law \(\nu_j\) comes from reading \(v_j\) cyclically with a uniform start, equivalently taking the periodic extension with a uniform shift.

Let \(\rho\) be the canonical stationary law and \(\sigma\) its distribution on horizontal ergodic laws. Write \(\tau(de)=(\lambda(e)/q)\sigma(de)\), where \(\lambda(e)=1+e[2]\). These probabilities are defined independently of the sampling experiment.

**Theorem 1.** Almost surely, in the space of probabilities on stationary row laws,
\[
 \frac1N\sum_{j<N}\delta_{\nu_j}\ \longrightarrow\ \tau,\qquad
 \frac1N\sum_{j<N}a_j\,\delta_{\nu_j}\ \longrightarrow\ \sigma.    \tag{2}
\]
Convergence means convergence against continuous functions. In particular the correcting weights have mean tending to one. This proves a version of the [one-path result](one_path.md) **without** a divergence hypothesis by changing the sampling law.

**Theorem 2.** Put
\[
                    B_N=\frac{\sum_{j<N}a_j\nu_j}{\sum_{j<N}a_j}.
\]
There is an absolute \(C\) such that with probability one, for all large \(N\) simultaneously at all lengths \(1\le l\le N^s\),
\[
 \boxed{\displaystyle
        \|(B_N)_l-\rho_l\|_{\rm TV}
              \le C\left(\frac{l}{N^s}\right)^{1/(1+2s)} .}         \tag{3}
\]
Consequently the empirical mixture gives vanishing total variation error at **every** length \(l=o(N^s)\). The subscript \(l\) means projection to a block of \(l\) consecutive digits. Here \(N\) counts integrations. This theorem grants neither a comparable approximation for a single terminal word nor a claim about the path of all 2's. In particular horizontal ergodicity is unnecessary in both theorems.

## A representation by trits

Take independent uniform trits \(t_i\) for \(i\in\mathbb Z\). Interpret a trit as a singleton, a first child of a double, or a second child of a double. Write \(A(t)=1,2,2\), respectively. At time \(j\) construct a mark \(x_j\) with digit \(A(t_j)\) and ancestor trits \(t_{j-1},t_{j-2},\ldots\) in that order. Its law is
\[
                 d\widehat\rho(x)=(x_0/q)\,d\rho(x).
\]
Use [the marked coding and component formula](../background/985.md). The process is stationary and ergodic in \(j\) as a function of the trits. The marked derivative of \(x_j\) is \(x_{j-1}\).

Take \(v_j\) to be the containing tile of depth \(j\) at \(x_j\), with its offset forgotten. The ordered integrations use the seed \(A(t_0)\) and colors uniquely determined by the successive marked digits and positions. Passing from \(j\) to \(j+1\) integrates the entire tile. For a fixed history through time \(j\), the number of lists \(t_0,\ldots,t_j\) producing it is \(S(v_j)\). Indeed the history fixes the oriented type. Each offset corresponds to a unique list of \(j\) ancestry trits and the marked digit. The final \(t_j\) has as many choices as that digit. This includes \(j=0\). The history probability is thus \(S(v_j)/3^{j+1}\), and division by the preceding probability gives (1). Given this history the marked offset has probability proportional to its digit. The finite law on histories is the [forward size-weighted law](fair_speed.md) with likelihood \(M_{j+1}\), including the final orientation.

## Proof of Theorem 1

For \(\widehat\rho\)-almost every \(x\), the periodic law of the containing \(m\)-tile converges weakly as \(m\to\infty\) to the horizontal component \(e(x)\). Indeed \(\widehat\rho\) and \(\rho\) are equivalent. The tiles grow without bound almost surely and the two one-sided ergodic averages apply to every sequence of intervals containing the mark. The cyclic boundary changes a fixed cylinder frequency by at most the cylinder length divided by the tile length.

Take a bounded continuous test \(F\) of a stationary law. At a mark \(x\), let \(b_m(x)\) be \(F\) of the periodic \(m\)-tile law and \(b(x)=F(e(x))\). For any \(k\), the limsup of
\[
                   \frac1N\sum_{j<N}|b_j(x_j)-b(x_j)|
\]
is at most \(E_{\widehat\rho}\sup_{m\ge k}|b_m-b|\) by the ordinary ergodic theorem in trit time. This tends to zero by bounded convergence. The time average of \(b(x_j)\) tends to \(\int F(e)\,d\tau(e)\) by the same theorem. A countable dense set of continuous tests suffices. This proves the first assertion of (2). Apply it also to \(qF(e)/\lambda(e)\), continuous since \(\lambda(e)\ge1\), to get the second.

Taking \(F=\log\lambda\) gives the forward speed \(\int\log\lambda\,d\tau\) directly. The proof also yields convergence of the empirical distribution of any fixed number of consecutive laws \((\nu_j,\ldots,\nu_{j+r})\) to that of \((e(x_0),\ldots,e(x_r))\) in this stationary trit construction. Use uniform continuity of a continuous test on the product.

## Conditional estimates for a finite depth

Fix a depth \(d\ge1\). For \(j\ge d\), partition \(v_j\) into its actual \(d\)-tiles. Define a vector on the \(2^{d+1}\) oriented unmarked types by
\[
 Z_j(u)=a_j\frac{\text{length covered by copies of }u\text{ in }v_j}{|v_j|},
 \qquad
 p(u)=\frac{L_d(u)}{2\cdot3^d},\qquad
 p_*=\max_u p(u)\le\tfrac12(2/3)^d.
\]
Here \(L_d(u)\) is the length of that type. Write \(\mathcal G_i\) for the history of chosen digits and colors through time \(i\), with \(\mathcal G_{-1}\) trivial. Then
\[
 \begin{aligned}
   E(Z_j\mid\mathcal G_{j-d-1})&=p,\\
   E(Z_j(u)\mid\mathcal G_{j-r})&\le \tfrac32(2/3)^r
                         &&(1\le r\le d).                         \tag{4}
 \end{aligned}
\]
To see the first identity, condition on \(\mathcal G_j\). At \(x_j\) the conditional expectation of \(q/x_j(0)\) times the indicator of type \(u\) is precisely \(Z_j(u)\). The digit weight of the mark cancels. The latter marked experiment uses just \(t_{j-d},\ldots,t_j\), independent of the earlier history in the first line. Its unconditioned expectation is the canonical type probability.

For the second line keep all trits through \(t_{j-r}\) fixed. These fix the \((d-r)\)-tile of the ancestor and the marked offset there. In a proposed type \(u\) the last \(r\) integrations have specified colors. Starting at the fixed offset, the number of possible descendant offsets after \(r\) steps is at most \(2^r\), each supplying a single list of the \(r\) new ancestry trits if compatible with the known trit at the first step. More precisely, the first child offset is already specified by \(t_{j-r}\), leaving at most \(2^{r-1}\) possible offsets. For each such choice the terminal trit has at most two choices. Thus at most \(2^r\) of the \(3^r\) new lists work. Since \(q/x_j(0)\le3/2\), conditioning down to the given history proves the bound. Equivalently every earlier \((d-r)\)-tile has to accept one prescribed suffix of colors after the preceding letters act by a permutation. Each new color has conditional probability at most \(2/3\).

## A uniform bound for the sum of squared errors

Set \(Y_j=Z_j-p\), \(S_m=\sum_{d\le j<m}Y_j\), with \(S_m=0\) for \(m\le d\). For the Euclidean norm, almost surely for all large \(N\) and all integers
\[
            \tfrac13\log_2 N\le d\le \log_2 N,\qquad
                        \|S_N\|_2^2\le C_0 N                       \tag{5}
\]
with an absolute constant. We give the maximal estimate to avoid a logarithmic loss in (3).

Let \(K\) be a power of two. Consider \(K/2<N\le K\) and one of the possible depths \((\log_2 K-1)/3\le d\le\log_2 K\). Expand \(\|S_m\|^2\) for every \(m\le K\). There are diagonal terms, pairs with lag \(1\le r\le d\), and the remaining sum \(2\sum_{d\le j<m}\langle S_{j-d},Y_j\rangle\). Since \(\|Y_j\|_1\le5/2\), the diagonals cost at most \(25K/4\).

For a short pair \(V_{j,r}=\langle Y_{j-r},Y_j\rangle\), \(j\ge d+r\), discard both nonpositive cross terms in the product. By (4),
\[
             E(V_{j,r}\mid\mathcal G_{j-r})
                  \le(9/4)(2/3)^r+p_* .
\]
Summing over the lags costs at most \(6K\) before the factor two, since \(d p_*\le1\). For each \(r\), center by this conditional expectation. On each residue class of \(j\bmod r\) these bounded centered terms are martingale differences. The \(L^2\) norm of the maximum absolute partial sum over all \(j\) for this lag is at most \(C\sqrt{rK}\), by Doob's inequality on each class and Cauchy–Schwarz over the classes. Thus the probability that the sum over lags of these maxima exceeds \(K\) is \(O(d^3/K)\).

For the long pairs keep \(\langle S_{j-d},Y_j\rangle\) only if \(\|S_{j-d}\|^2\le32K\), a condition in \(\mathcal G_{j-d-1}\). The resulting term has conditional mean zero and conditional second moment at most \(48 K p_*\). Indeed for \(u=S_{j-d}\) the variance is bounded by the second moment of \(\langle u,Z_j\rangle\), and
\[
                \langle u,Z_j\rangle^2
                         \le \tfrac32\sum_b u(b)^2 Z_j(b).
\]
Apply (4). Split into \(d+1\) residue classes and use Doob and Cauchy–Schwarz as before. The probability that the maximum absolute partial sum of the retained terms exceeds \(K\) is \(O((d+1)p_*)\).

Both probabilities are summable over the dyadic \(K\) and the indicated depths. Outside these exceptional events, at a first \(m\le K\) with squared norm exceeding \(32K\), all the long terms used so far would have been retained. But the squared norm is at most \((25/4+2\cdot6+2+2)K<32K\). This contradiction and Borel–Cantelli give (5) with \(C_0=64\).

## Passing to windows

By (5) and Cauchy–Schwarz, the error in the sum of the type masses through \(N-1\), relative to \(Np\), has \(\ell^1\) norm at most \(\sqrt{2^{d+1} C_0N}+d\). The first \(d\) words contribute at most \(3d/2\) extra mass. The normalization in \(B_N\) is at least \(3N/4\), and its difference from \(N\) is bounded by these same errors. Thus the depth-\(d\) type distribution is within \(O(\sqrt{2^d/N}+d/N)\) in total variation of \(p\), allowing a separate symbol for the first \(d\) generations. Within a tile, offsets are uniform on both sides. In a maximal coupling, a matched type and offset determine the entire length-\(l\) block unless its end goes beyond the tile. Under \(p\) the probability of this event is at most \((l-1)q^{-d}\). Therefore
\[
                 \|(B_N)_l-\rho_l\|_{\rm TV}
                  \le C_1\big(\sqrt{2^d/N}+d/N+l q^{-d}\big).
\]
Choose \(d=\lfloor\log_2(l\sqrt N)/(s+1/2)\rfloor\). Throughout the stated range this is among the depths in (5) for large \(N\). Balancing the first and last terms gives (3). In particular the bound counts the types before choosing an offset, which is essential to the exponent.

## Checks and related results

[verify_paths.py](verify_paths.py) uses literal expansions with marked offsets to check the trit multiplicities and both conditional inequalities in (4). Through \(j=10\) it checks 265,719 trit lists and 36,879 conditional comparisons. For the corresponding results under fair starting colors see [the fair-window bounds](fair_windows.md).

See also [conditional trit probabilities](ray_offsets.md). The position in a growing tile, divided by its length, converges almost surely to a uniform coordinate independent of the full revealed history.
