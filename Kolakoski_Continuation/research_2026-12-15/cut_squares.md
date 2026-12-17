# A square-sum digit test and growing word lengths

15 December 2026

Here are two conditions on finite distributions. Together they imply **ordinary half-density**, with a square-summable error on geometric scales. They also give an estimate simultaneously for all words of a given length. Under the conditions the empirical distribution of words up to any subpolynomial length approaches the canonical distribution in logarithmic average. The estimates use no horizontal ergodicity assumption.

## 1. The two numbers

Use the prefix of length \(D_N=2\cdot 3^N\) in \(W=221121\ldots\), with \(q=3/2\). Keep its first \(t=t_N\) complete \(N\)-tiles, so \(m_j=S^j(t)\), \(S(n)=\sum_{u<n}W_u\), and \(D_N-2^N<m_N\le D_N\). Use the [choices description](cut_windows.md), pairing the two actual orientations that differ in their last color. There are \(2^N\) keys with counts \(c_N(\theta)\), and lengths \(L_N(\theta)\).

Write \(P\) for fair bits, with the seed first. Define \(M_j=L_j/q^j\) along this sequence of integrations, \(M_0=1\). The length is known on \(\mathcal F_j\), the first \(j\) bits. The fair terminal color gives a mean-one martingale \(M_j\). Define \(a_N=c_N/2\). The two numbers in the square-sum test are
\[
     A_N=E_P a_N^2=\frac{\sum c_N^2}{4\cdot2^N},\qquad
     V_N=E_P M_N^2=\frac{\sum L_N^2}{2^N q^{2N}}.                  \tag{1}
\]
The first sums over unmarked counts at **actual cuts**, with missing keys assigned count zero. The second is a fair length experiment over **all keys**. For instance if a Poisson distribution of mean two were exact for the counts, the first number would be \(3/2\). No distributional model is used in the proof.

For a positive length \(l\), let \(T_l(n)\) be the total variation distance between the distribution of the \(l\)-letter word beginning at a uniform site of \(W[0:n]\) and the canonical word probabilities \(\rho_l\). Read the actual continuation at the right end. The distance is the supremum of the absolute error of a probability over subsets of the words, hence at most one. Ordinary counts confined to the prefix change the normalized values by \(O(l/n)\) for \(l\le n\).

**Theorem.** Suppose \(A_N\) and \(V_N\) are bounded over all \(N\). Then the following hold, with \(\Delta(n)=\#_2(W[0:n])-\#_1(W[0:n])\).

1. There is the square summability
\[
      \sum_{N\ge1}\left(\max_{n\le D_N}\frac{|\Delta(n)|}{D_N}\right)^2
           <\infty,\qquad
      \sum_{n\ge1}\frac1n\left|\frac{\Delta(n)}n\right|^2<\infty.      \tag{2}
\]
In particular ordinary half-density holds.
2. For every fixed \(0<\alpha<1\), uniformly in \(X\ge2\) and positive integer \(l\),
\[
        \boxed{\quad
        \sum_{X^\alpha\le n\le X}\frac{T_l(n)^2}{n}
                    \le C_\alpha(1+\log l).
        \quad}                                                      \tag{3}
\]
The constant can depend on the moment bounds. Thus if \(l(n)=n^{o(1)}\),
\[
        \frac1{\log X}\sum_{1\le n\le X}\frac{T_{l(n)}(n)}{n}
                            \longrightarrow 0.                     \tag{4}
\]
In particular every fixed word has its canonical frequency in logarithmic average. For fixed \(l\) the squared sum through \(X\) is \(O_l(1+\log\log X)\) as \(X\to\infty\).

Both claims transfer to \(1W\). The hypotheses are asymptotic and remain unproved. In (3) individual exceptional scales are possible. We do not infer ordinary frequencies for every word from this estimate.

There is a more general version. Use any fixed \(1<p\le2\), \(r=p/(p-1)\), and assume
\[
       \sup_N E_P a_N^r<\infty,\qquad \sup_N E_P M_N^p<\infty.       \tag{5}
\]
Then (2) still holds, (3) holds with \(T_l^r\) on the left, and (4) holds as stated. By [the positive-length criterion](regularity.md), for the second bound in (5) to hold at *some* \(p>1\) it is enough that a positive fraction of fair tiles reach a fixed positive multiple of \(q^N\) along one unbounded subsequence. In that application a sufficient hypothesis on the actual cuts is boundedness of every fixed positive integer moment of \(a_N\), each with its own bound.

## 2. Why the digit gives a summable tail

Let \(U_j\) be the absolute mean sign of the fair tile at height \(j\), with signs \(+1,-1\) for digits 2,1. Given \(\mathcal F_j\) the next two lengths have normalized ratios \(1\pm U_j/3\). At exponent 2 this gives
\[
                  E_P M_j^2 U_j^2=9(V_{j+1}-V_j).
\]
For a prefix ending anywhere before \(D_N\), the sum of the absolute discrepancies on the complete \(N\)-tiles is bounded by the corresponding sum over all \(t_N\) tiles. The omitted end costs at most \(2^N\). Hence the following bound is finite and unconditional for every \(N\),
\[
  \boxed{\quad \max_{n\le D_N}\frac{|\Delta(n)|}{D_N}
      \le \frac{2^N}{D_N}+3\sqrt{A_N(V_{N+1}-V_N)}.\quad}          \tag{6}
\]
Indeed the contribution of the complete tiles is at most \(E_P a_N M_N U_N\). This proves the first series in (2) by Cauchy–Schwarz and telescoping. It even allows unbounded factors if the series of the products \(A_N(V_{N+1}-V_N)\) converges. The intervals \([D_N/3,D_N]\) give the second series and the ordinary limit.

For (5), the conditional mean multiplier of \(M_j^p\) is at least \(1+c_p U_j^2\) with \(c_p>0\) by the positive lower bound on the second derivative on \([2/3,4/3]\). Consequently \(\sum_j E_P M_j^p U_j^2<\infty\). Use
\[
 (E_P a_N M_N U_N)^2
 \le \|a_N\|_r^2\,(E_P M_N^p)^{2/p-1}\,E_P M_N^p U_N^2,
\]
by Hölder and the comparison of the \(p\)- and 2-norms under the probability proportional to \(M_N^p\). This proves (2).

## 3. Controlling the lengths at every intermediate stage

Use (5) throughout, so \(p=r=2\) is included. On the same key space the first \(j\) integrations of the actual top letters give exactly the first \(m_j\) digits. Therefore
\[
      R_{N,j}:=\frac{m_j}{2^{N+1}q^j}=E_P a_N M_j,\qquad
      R_{N,N}=m_N/D_N\longrightarrow1.                             \tag{7}
\]
By \(L^p\) martingale convergence, \(\sup_{N\ge j}\|M_N-M_j\|_p\to0\). Hölder in (7) gives \(R_{N,j}\to1\) uniformly for \(N\ge j\to\infty\). In the square case the finite bound is
\[
               |R_{N,j}-R_{N,N}|\le\sqrt{A_N(V_N-V_j)}.             \tag{8}
\]

We will use a little more integrability on the fair lengths. Set \(V=\sup_h E_P M_h^p\). At each history through \(i\le N\), the multiplier \(M_N/M_i\) is the mean of the subsequent normalized lengths of its \(L_i\) letters. Each has the ordinary fair distribution at height \(N-i\), by the hidden terminal color and the permutation argument of [the conditional calculation](cut_windows.md). Jensen gives
\[
               E_P[M_N^p\mid\mathcal F_i]\le V M_i^p.               \tag{9}
\]
This implies \(\sup_N\|M_N\|_s<\infty\) for some \(s>p\). In fact let \(M^*=\max_{i\le N}M_i\). At first crossing of \(z\ge1\) the overshoot factor is at most \(4/3\), so (9) gives
\[
   E_P[M_N^p\mathbf1_{\{M^*>z\}}]\le V(4z/3)^p P(M^*>z).
\]
Multiply by \(\eta z^{\eta-1}\) and integrate from 1 to infinity. The result is
\[
      E_P M_N^{p+\eta}\le V+
       V(4/3)^p\frac{\eta}{p+\eta} E_P (M^*)^{p+\eta}.
\]
Doob's maximal inequality bounds the final moment by
\(((p+\eta)/(p+\eta-1))^{p+\eta}E_P M_N^{p+\eta}\).
Take \(\eta>0\) small enough to absorb the term, and put \(s=p+\eta\). For \(p<2\) we can and do take \(s\le2\).

## 4. A bound for sums of fair word tests

At each \(0\le j<N\) choose an arbitrary function \(f_j\) of the next \(l\) digits with values in \([0,1]\). These functions may be different at every height. In the finite word obtained after \(j\) steps let
\[
    G_j=q^{-j}\big(\text{sum of }f_j\text{ on internal starts}
                                  -L_j\rho(f_j)\big).
\]
The same calculation as (4) in [the entropy proof](cut_windows.md) gives
\[
 \begin{aligned}
    |G_j|&\le M_j,\qquad G_j\text{ is }\mathcal F_{j+1}\text{-measurable},\\
    |E_P[G_j\mid\mathcal F_i]|&\le(l-1)q^{i-j}M_i \quad(0\le i\le j).
 \end{aligned}                                                     \tag{10}
\]
Only the bounded number of boundary-crossing starts enters this estimate. Define \(H=\lceil\log_q l\rceil\). For arbitrary real coefficients \(b_j\) we claim
\[
         \left\|\sum_{j<N} b_j G_j\right\|_s
          \le C_{p,V} (1+H)^{1/r}\left(\sum_{j<N}|b_j|^p\right)^{1/p}.       \tag{11}
\]

We give the martingale details. For any finite sequence of martingale differences \(Y_i\),
\[
        \left\|\sum_i Y_i\right\|_s
              \le C_s\left(\sum_i\|Y_i\|_s^p\right)^{1/p}            \tag{12}
\]
for our choices of \(p,s\). For \(1<s\le2\) expand \(|x+y|^s\) to first order with remainder bounded by \(C_s|y|^s\), using the Hölder derivative. The first-order term has conditional mean zero. Sum and use \(p\le s\). For \(s>2\) we have \(p=2\). For a preceding partial sum \(X\) and the next difference \(Y\), the first derivative of \(\|X+tY\|_s^2\) at zero vanishes and the second derivative is at most \(2(s-1)\|Y\|_s^2\). This follows by differentiating the expectation of \(|X+tY|^s\), dropping the nonpositive squared first-derivative term after taking the \(2/s\) power, and applying Hölder. A zero norm is covered by continuity or by direct evaluation at a zero vector. This gives (12) by induction.

Put \(i_j=\max(0,j-H)\). The centered terms
\[
                   G_j-E_P[G_j\mid\mathcal F_{i_j}]
\]
form martingale differences along each residue class of \(j\) modulo \(H+1\), with norms bounded by \(2\sup_i\|M_i\|_s\). Apply (12) within classes, then sum over classes by Hölder at cost \((1+H)^{1/r}\).

For the remaining conditional means, split off \(E_P G_j\), of magnitude at most \(\min(1,l q^{-j})\). The sequence of these bounds has \(r\)-norm \(O_p((1+H)^{1/r})\). Expand the residual into differences of conditional expectations from \(\mathcal F_i\) to \(\mathcal F_{i+1}\), \(0\le i<i_j\). For a fixed lag \(k=j-i\ge H+1\) they form martingale differences. Their norms are at most \(C_{p,V}l q^{-k}\) by (10). Apply (12) and sum geometrically over \(k\). This proves (11).

## 5. Why an arbitrary order of prefix endpoints is allowed

For every fixed permutation of the indices, (11) also bounds the \(s\)-norm of the **maximum absolute partial sum in that order**, at the additional cost of a constant depending only on \(p,s\). This matters because a different prefix may maximize the error at each height.

Normalize \(\sum |b_j|^p=1\). Label the successive partial sums by cumulative \(|b_j|^p\) along the permutation, starting at zero. For two labels \(x\le y\) the \(s\)-norm of the difference is at most the constant on the right of (11) times \((y-x)^{1/p}\), by zeroing the unused coefficients. At each dyadic resolution \(2^{-a}\) on \([0,1]\), choose the first label in each nonempty bin, including 1 in the last bin. At resolution zero the representative is 0. At step \(a\ge1\) the maximum over representatives of the difference to the parent representative has \(s\)-norm at most
\[
        C_{p,V}(1+H)^{1/r} 2^{a/s} (2^{1-a})^{1/p}.
\]
Use the sum of \(s\)-th powers over at most \(2^a\) differences. These bounds sum since \(s>p\). Every distinct label is eventually a representative, and repeated labels have identical sums. This proves the maximal assertion, with a constant independent of the permutation. There is no maximum over different permutations inside the norm.

## 6. Transferring the maximum to the physical prefixes

At each \(j<N\) choose a cut \(s_j\in\{0,\ldots,t\}\) and a test \(f_j\) as in section 4. The contribution from the internal counts on the individual top letters, normalized by \(2^{N+1}q^j\), after centering, is
\[
            y_j=2^{-N-1}\sum_{u<s_j}G_j(\theta_u).
\]
These are evaluations on the actual keys. For arbitrary coefficients \(b_j\), order the \(j\)'s by decreasing \(s_j\). For any fixed \(u\) the indices retained in the sum are an initial segment of this same order. Consequently
\[
  \left|\sum b_j y_j\right|
    \le E_P\left[a_N\max_{\text{initial segments }I}
                       \left|\sum_{j\in I} b_j G_j\right|\right]
    \le C_{p,V}\|a_N\|_r (1+H)^{1/r}\|(b_j)\|_p .                   \tag{13}
\]
Use Hölder and the maximal inequality, with \(s>p\). By duality this bounds the \(r\)-norm of \((y_j)\), uniformly over every choice of the tests and cuts.

The missing starts at tile joins cost at most \(\min(t(l-1),m_j)\) per height. After normalization this is bounded by \(C\min(l q^{-j},1)\) using (5), (7) and \(t/2^{N+1}=E_P a_N\). Their total \(r\)-th power is \(O_{p,V,\sup\|a_N\|_r}(1+H)\). Finally a cut through a tile costs at most \(2^j/(2^{N+1}q^j)\) in normalized error and these terms have bounded \(r\)-sum. A centered sum of \(f_j\) changes by at most one per site. At every height we may therefore choose an arbitrary endpoint \(n\le m_j\), the preceding cut \(s_j\), and an indicator attaining total variation there. This proves
\[
      \boxed{\quad
     \sum_{j=0}^{N-1}
        \left(\max_{1\le n\le m_j}
                    \frac{n T_l(n)}{2^{N+1} q^j}\right)^r
                       \le C(1+\log l).
      \quad}                                                       \tag{14}
\]
The estimates concern simultaneous tests of arbitrary sets of words. There is no factor equal to the size of the language.

By (7), for all \(j\) above a fixed cutoff \(j_0\) the denominator is at most \(2m_j\), uniformly for \(N\ge j\). On \([m_{j-1},m_j]\) the factor \(m_j/n\) costs at most two. Also \(m_{j_0}\le C2^N\) for fixed \(j_0\), and \(m_{N-1}\ge(D_N-2^N)/2\). With \(N=\lceil\log_3 X\rceil+1\) these intervals therefore cover \([X^\alpha,X]\) for \(\log_3 2<\alpha<1\) and large \(X\). Each interval costs at most two in harmonic weight. This proves (3) with power \(r\) for these \(\alpha\), and finitely many successive windows give every fixed \(0<\alpha<1\).

For \(l(n)=n^{o(1)}\), put \(L(X)=\max_{n\le X}l(n)\). Then \(\log L(X)=o(\log X)\) and \(T_{l(n)}(n)\le T_{L(X)}(n)\) by projection. Use (3) with this fixed \(L(X)\) in each window, followed by Hölder, to get \(o(\log X)\) for the first-power sum over \([X^{1/2},X]\). Sum the estimates for successive square roots as in [the fourth-power proof](cut_windows.md) to get (4). For fixed \(l\) the number of such windows is \(O(1+\log\log X)\). This completes the proof.

## 7. A sharper finite estimate for the chain of actual endpoints

At a fixed \(N\), let \(c_i(z)\) be the marginal count of the **first** \(i\) bits of the keys among the original \(t_N\) top letters. In particular \(c_0=t_N\). Define
\[
   a_i^{(N)}=E_P[a_N\mid\mathcal F_i]=2^{i-N-1}c_i,\qquad
   A_i^{(N)}=E_P[(a_i^{(N)})^2]
                  =2^{i-2N-2}\sum_z c_i(z)^2 .
\]
Only at \(i=N\) must \(A_i^{(N)}=A_N\). The two martingales on the *same* fair bit space give
\[
 \begin{aligned}
 R_{N,i+1}-R_{N,i}
    &= E_P[(a_{i+1}^{(N)}-a_i^{(N)})(M_{i+1}-M_i)],\\
 |R_{N,i+1}-R_{N,i}|^2
    &\le (A_{i+1}^{(N)}-A_i^{(N)})(V_{i+1}-V_i).
 \end{aligned}                                                     \tag{15}
\]
The cross terms disappear by conditioning. As \(m_{i+1}=S(m_i)\), summing with Cauchy–Schwarz yields a bound on the **sum of absolute errors**,
\[
    \boxed{\quad
      \sum_{i=k}^{N-1}\frac{|\Delta(m_i)|}{3\cdot2^{N+1}q^i}
       =\sum_{i=k}^{N-1}|R_{N,i+1}-R_{N,i}|
       \le\sqrt{(A_N-A_k^{(N)})(V_N-V_k)} .
    \quad}                                                         \tag{16}
\]
In particular under the square-moment hypotheses the sum of the absolute relative digit discrepancies \(|\Delta(m_i)|/m_i\) on this tail tends to zero uniformly in \(N\ge k\), by (7). The calculation of the increments in (15) tests the orientation conventions. A count obtained by descending the *last* integrations in a full physical prefix would have different marginals.

## 8. Measurements and a second route

The [joint table and method](cut_windows.md) give bounds for \(A_N,V_N\) through height 31. For example \(A_{31}=12{,}884{,}607{,}268/(4\cdot2^{31})<1.499966\) and \(V_{31}<1.283395\). From the successive numbers of letters at every stage of this single list, the left side of (16) with \(N=31,k=0\) is at most \(0.000001429625\). The [verifier](verify_cut.py) checks (8), (15) and all tails of (16) in rational arithmetic for the [recorded lists](data/cut_profile.csv).

The [observed digit](observed_moments.md) and [observed word](observed_words.md) proofs replace the all-key moment \(V_N\) by the second length moment in the actual complete prefix. The power in the logarithmic window estimate then depends on the regularity of the length law. That alternative makes no assumption about how representative the list of visited keys is.
