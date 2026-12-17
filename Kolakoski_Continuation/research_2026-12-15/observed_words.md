# From two observed sums to growing word lengths

15 December 2026

Assume the two bounds
\[
     \boxed{\quad
      \sup_N\frac{\sum c^2}{4\cdot2^N}<\infty,\qquad
      \sup_N\frac{\sum cL^2}{D_N q^N}<\infty .
      \quad}                                                       \tag{1}
\]
Here \(c,L\) are the paired counts and lengths at complete \(N\)-tiles in the classical prefix of length \(D_N=2\cdot3^N\), \(q=3/2\). These are \(A_N,R_N\) of [the observed digit theorem](observed_moments.md). We prove that **the same two assumptions** suffice for the logarithmic conclusions of [the square-sum test](cut_squares.md), with a possibly larger power. This removes the need to bound the second moment of lengths over all the fair keys, including those missed in the observed prefix.

Let \(T_l(n)\) be the total variation distance between the canonical law of the first \(l\) letters and the law of the \(l\) letters beginning at a uniform site in \(W[0:n]\), reading on through the end. This distance lies in \([0,1]\).

**Theorem.** Under (1) there is a finite \(r>1\) such that for all \(0<\lambda<1,\ X\ge2,\ l\ge1\),
\[
              \sum_{X^\lambda\le n\le X}\frac{T_l(n)^r}{n}
                       \le C_\lambda(1+\log l).                    \tag{2}
\]
Consequently for **every** positive integer sequence \(l(n)=n^{o(1)}\),
\[
        \frac1{\log X}\sum_{n\le X}\frac{T_{l(n)}(n)}n\longrightarrow0 .
                                                                    \tag{3}
\]
In particular every fixed word has its canonical logarithmic frequency. The same conclusions hold in \(1W\). The [change of measure argument](physical_powers.md) below gives the explicit choice \(r=3\) under (1). The hypotheses remain open. The result leaves room for exceptional individual scales in ordinary word frequencies. The digit separately has an ordinary limit under (1).

## 1. Controlling the physical laws at the intermediate endpoints

We use the notation of [the digit calculation](observed_moments.md). Fix \(N\), put \(t=t_N\), \(m_i=S^i(t)\) and use the same list of \(t\) top letters for \(0\le i\le N\). Let \(P\) be fair independent bits, seed first. On the first \(i\) bits, denoted by \(\mathcal F_i\), the normalized tile length \(M_i=L_i/q^i\) is known and the orientation is still fair. Set \(dQ_i=M_i\,dP\) on \(\mathcal F_i\). These probabilities are consistent. In what follows \(E_Q\) means integration under the common extension and \(C\) may change from line to line. By the positive-length argument in the digit calculation there is \(0<\epsilon\le1\) with
\[
           \sup_i E_P M_i^{1+\epsilon}<\infty,\qquad
           M_i\longrightarrow M>0\quad P\text{-almost surely}.    \tag{4}
\]

Write \(a_N=c/2,\ a_i=E_P[a_N\mid\mathcal F_i]\) for this fixed top list, and
\[
        e_i=E_Q a_i=E_P a_N M_i=\frac{m_i}{2^{N+1}q^i}.
\]
In particular \(e_N\to1\) and \(e_0=t/2^{N+1}\) is bounded above by \(\sqrt{A_N}\) and below by \(e_N^2/R_N\). Here \(a_i\) for \(i<N\) is a marginal of this list. It is generally different from the end statistic for \(D_i\).

We claim
\[
          E_Q (a_i/e_i)^{3/2}\le C,\qquad
          0<c_*\le e_i\le C,\qquad
          e_i\to1\text{ uniformly for }N\ge i\to\infty .           \tag{5}
\]
First, \(a_i/e_i\) is the empirical density relative to \(Q_i\) at a uniform site of \([0,m_i)\). It is also the density on the first \(i\) trits relative to the uniform trit law. In fact those trits identify the pair and an offset in it, and all its offsets have equal multiplicity. This includes the empty trit list for \(i=0\).

Choose the least \(K\ge1\) with \(D_K\ge m_i\). For \(i<N\) we have \(m_i\ge m_N/2^{N-i}\), so \(K+1\ge i\). This holds at \(i=N\) as well. The complete prefix at depth \(K+1\) contains \([0,m_i)\), since \(D_{K+1}-2^{K+1}\ge D_K\). Its length is at most \(9m_i\) when \(K>1\), and the same constant works at \(K=1\) since \(t_N\ge2\) for \(N\ge1\). Its trit density at full depth has bounded \(3/2\)-moment by (7) of [the digit calculation](observed_moments.md). Project to the first \(i\) trits and use conditional Jensen. Restriction to our smaller interval increases each density by a factor of at most nine. This proves the first estimate of (5). It is here that we need the bounds at other prefix lengths.

By (4) and Hölder, for \(H\ge1\),
\[
   E_Q a_i\mathbf1_{\{M_i>H\}}
        \le C e_i\,Q(M_i>H)^{1/3}\le C e_i H^{-\epsilon/3}.         \tag{6}
\]
Choose \(H\) large enough to absorb this part of \(e_i\). The rest is at most \(H e_0\). For the lower bound take \(b>0\) so small that
\[
    E_P a_i\mathbf1_{\{M_i<b\}}
          \le\sqrt{A_N P\{\inf_j M_j<b\}}< e_0/2
\]
uniformly, possible by (4). Thus \(e_i\ge b e_0/2\). Finally truncate each of \(M_i,M_N\) at \(H\). For the truncated difference use Cauchy–Schwarz against \(a_N\) under \(P\) and bounded convergence, uniformly by the almost sure Cauchy criterion. For the two tails use (6), since \(E_P a_N M_i\mathbf1_{\{M_i>H\}}=E_Q a_i\mathbf1_{\{M_i>H\}}\). Letting \(H\) increase proves \(E_P a_N|M_N-M_i|\to0\) uniformly as claimed.

## 2. An estimate for changing the number of revealed choices

For any interval \(I\) of top indices in \([0,t)\), form \(a_{N,I}\) using only the visits from \(I\), with the **same** divisor 2. Set \(a_{i,I}=E_P[a_{N,I}\mid\mathcal F_i]\). These are nonnegative and additive in \(I\), and \(a_{i,I}\le a_i\). They satisfy
\[
       \|a_{i,I}\|_{L^{3/2}(Q)}\le C,\qquad
       E_Q a_{i,I}\le C(|I|/t)^\tau,\qquad
       \tau=\epsilon/(3+\epsilon)>0 .                             \tag{7}
\]
Indeed the last expectation is at most \(C(H|I|/t+H^{-\epsilon/3})\) by (6) and \(E_P a_{i,I}=|I|/2^{N+1}\). Balance the two terms for a nonempty interval.

For \(b\le d\le N\) and \(Y=a_{d,I}-a_{b,I}\), put \(\delta=\|Y\|_{L^2(P)}\). Then
\[
           E_Q|Y|\le C\delta^\beta,\qquad
           \beta=\frac{2\epsilon}{3-\epsilon}.                    \tag{8}
\]
To see it, split at \(M_d=H\). By Cauchy–Schwarz the part below is at most \(C\delta H^{(1-\epsilon)/2}\), using (4). The part above is at most \(C H^{-\epsilon/3}\) by (7) and (4). Balance them at \(H=\delta^{-6/(3-\epsilon)}\) if \(0<\delta\le1\). The other cases follow directly.

For a pair of indices define
\[
       B(b,d)=\max_{0\le s\le t} E_Q|a_{d,[0,s)}-a_{b,[0,s)}| .
\]
We need a simultaneous bound for a list of pairs \((b_j,d_j)\). Suppose each step \(k\) belongs to at most \(h\) of the intervals \((b_j,d_j]\). For every \(r>2/\beta\),
\[
                   \sum_j B(b_j,d_j)^r\le C_r h .                 \tag{9}
\]
Pad the top indices with zeros to the next power of two and take dyadic subintervals \(I\) at resolution \(u\), with \(|I|\le2^{1-u}t\). For intervals meeting the padding take the intersection with the original indices. The \(P\)-martingale differences in a fixed \(I\) are orthogonal. Therefore
\[
 \sum_{I\text{ at }u}\sum_j
    \|a_{d_j,I}-a_{b_j,I}\|_{L^2(P)}^2
       \le h\sum_{I\text{ at }u} E_P a_{N,I}^2\le h A_N .
\]
The last step uses nonnegativity and additivity. Let \(x_{u,j}\) be the maximum of \(E_Q|a_{d_j,I}-a_{b_j,I}|\) at this resolution. Equation (8) gives \(\sum_j x_{u,j}^{2/\beta}\le C h\). Equation (7) gives \(x_{u,j}\le C2^{-u\tau}\). Every initial interval is a disjoint union using at most one dyadic subinterval per resolution. Hence \(B(b_j,d_j)\le\sum_u x_{u,j}\). The triangle inequality in \(\ell^r\) proves (9), since the geometric series with terms \(2^{-u\tau(1-2/(\beta r))}\) converges.

## 3. Applying the estimate to all sets of words

For each \(j<N\) choose any test \(f_j\) of \(l\) letters with values in \([0,1]\). In the fair tile at \(j\) let \(G_j\) be its internal sum minus \(L_j\rho(f_j)\), all divided by \(q^j\). The [fair calculation](cut_windows.md) gives
\[
    |G_j|\le M_j,\qquad G_j\text{ is }\mathcal F_{j+1}\text{-measurable},
    \qquad |E_P[G_j\mid\mathcal F_b]|\le(l-1)q^{b-j}M_b
             \quad(0\le b\le j).
\]
It works simultaneously for an arbitrary set of words because a start crossing a join changes a \([0,1]\)-test by at most one. At any cut \(s\), the internal centered sum on the corresponding tiles divided by \(2^{N+1}q^j\) equals \(E_P a_{j+1,[0,s)}G_j\).

Put \(H=\lceil\log_q l\rceil\). For \(j<H\), absolute normalized sums are bounded by \(e_j\). For \(j\ge H\) first subtract the marginal at \(b=j-H\). To bound the difference use
\[
       E_P M_j |Y|=E_Q|Y| \quad\text{if } Y\text{ is }\mathcal F_j\text{-measurable}.
\]
For the difference at \(j+1\), which may use the next bit, the equality is replaced by \(E_P M_j|Y|\le(3/2)E_Q|Y|\) since \(M_{j+1}\ge(2/3)M_j\). Thus we use the factor \(3/2\) in the bound below. Expand the remaining marginal as its value at zero plus the previous single-step differences. This yields
\[
 \max_s|E_P a_{j+1,[0,s)}G_j|
 \le \tfrac32 B(j-H,j+1)+ C l q^{-j}
        + \sum_{i=1}^{j-H} q^{i-(j-H)} B(i-1,i).                   \tag{10}
\]
Here the earlier terms use conditional expectation on \(\mathcal F_i\) and \(l\le q^H\). By (9) the first terms have sum of \(r\)-th powers \(O_r(1+H)\). The second terms have bounded sum of \(r\)-th powers for \(j\ge H\). For the last terms use (9) with overlap one and the summable geometric kernel.

Completing the starts crossing joins costs at most \(C\min(1,l q^{-j})\) after normalization. The cost of shifting any endpoint to a preceding cut is bounded by \(2^j/(2^{N+1}q^j)\), with bounded sum over \(j<N\). Choose the maximizing endpoint and set of \(l\)-words separately at each \(j\). We obtain
\[
    \sum_{j<N}
       \left(\max_{1\le n\le m_j}\frac{n T_l(n)}{2^{N+1}q^j}\right)^r
           \le C_r(1+\log l).                                    \tag{11}
\]
The conversion to (2)–(3) is as in [the square-sum calculation](cut_squares.md), §6. In detail \(n\in[m_{j-1},m_j]\) costs a bounded factor in the denominator by (5), and has bounded total harmonic weight. For \(N=\lceil\log_3 X\rceil+1\) these intervals with \(1\le j<N\) cover \([X^\lambda,X]\) for any fixed \(\lambda>\log_3 2\) below one and large \(X\), since \(t\le C2^N\) and \(m_{N-1}\ge m_N/2\). Iterate finitely many windows for smaller \(\lambda\). For (3) use \(l=\max_{n\le X}l(n)\) with \(\log l=o(\log X)\) in (2), project to the shorter laws, apply Hölder and sum over successive square roots of \(X\). Partial summation gives the fixed-word assertion. Starting with an extra 1 changes the empirical probabilities by at most \(1/n\). Restricting to internal starts costs \(O(l/n)\) where \(l\le n\), negligible in (3).
