# Cubic and quadratic estimates for all sets of words

16 December 2026 · Proposed proof for review

Two measurements on one prefix give the **same power for long-word errors as for the digit**. The distinction is the range of summation. For the digit the sum extends over all scales. For words we can control each window \([X^\lambda,X]\) separately. Even with the hypotheses below this leaves room for isolated exceptions to ordinary word frequencies.

## 1. Observations and consequences

Use \(W=221121\ldots,\ S(n)=\sum_{i<n}W_i,\ q=3/2,\ D_N=2\cdot3^N\). Set \(t_N=\max\{t:S^N(t)\le D_N\}\). Group these \(t_N\) top letters by the seed and the first \(N-1\) entering colors, with count \(c\) and length \(L\) after \(N\) integrations. Define
\[
 A_N=\frac{\sum c^2}{4\cdot2^N},\qquad
 R_N=\frac{\sum cL^2}{D_Nq^N},\qquad
 H_N(p)=\sum\frac{L}{3^N}(c/2)^p,\qquad G_N=H_N(2).
\]
Let \(\rho_l\) be the canonical distribution of a word of length \(l\). Let \(T_l(n)\) be its total variation distance from the observed distribution at a uniform start in \([0,n)\), reading beyond the prefix as needed.

**Theorem.** Fix \(1<p\le2,\ r=p/(p-1)\). Suppose
\[
        \sup_N H_N(p)<\infty,\qquad \liminf_N R_N<\infty .          \tag{1}
\]
In the second condition any other test implying [regularity of lengths](regularity.md) will do. Then
\[
 \sum_{N\ge1}\left(\max_{n\le D_N}
                \frac{|2S(n)-3n|}{D_N}\right)^r<\infty,\qquad
            2S(n)-3n=o(n/(\log n)^{1/r}).                           \tag{2}
\]
For each \(0<\lambda<1\), \(X\ge3\), and \(l\ge1\), put \(k=\lceil\log_3 X\rceil+1\) and
\[
                  F(k)=1+\max_{1\le N\le k}\log^+(t_N/2^{N+1}).
\]
Then \(F(k)=o(k^{1/p})\) and
\[
      \boxed{\quad
           \sum_{X^\lambda\le n\le X}\frac{T_l(n)^r}{n}
                      \le C_\lambda(1+\log l)F(k).
      \quad}                                                       \tag{3}
\]
The constants can depend on the hypotheses and on \(p\). In particular, if \(\log l(n)=O((\log n)^{1/r})\), then
\[
              \frac1{\log X}\sum_{n\le X}\frac{T_{l(n)}(n)}n
                       \longrightarrow0.                          \tag{4}
\]
If \(t_N=O(2^N)\), (4) holds for every \(l(n)=n^{o(1)}\).

Here are two applications to [the observed digit tests](observed_moments.md).

* Bounded \(A_N,R_N\) give (3) with **\(r=3\)** and \(F(k)=O(1)\). Indeed \(H_N(3/2)\le\sqrt{A_NR_N}\) and \(t_N/2^{N+1}\le\sqrt{A_N}\). This makes the exponent in [the earlier result](observed_words.md) explicit and removes its dependence on a separate length exponent.
* Bounded \(G_N\) with \(R_N\) bounded just on a subsequence gives **\(r=2\)**. This includes (4) for \(l(n)\le\exp(C\sqrt{\log n})\) with any fixed \(C\). If the top count is also \(O(2^N)\), the quadratic bound in (3) has no \(X\)-dependent loss.

The observations are open asymptotic tests. The conclusions transfer to \(1W\) by a one-site shift. For counts confined to the first \(n\) letters the extra variation is at most \((l-1)/n\) when \(l\le n\). In (3) one can simply charge all \(n<l\) at unit cost.

## 2. Regularity and the digit

On the fair bit tree with probability \(P\), let \(M_i=L_i/q^i\) be the length martingale and \(Q\) its tilt. At height \(i\) the seed and first \(i-1\) colors are exposed and the orientation is still hidden. Thus \(M_0=1\), and \(Q\) assigns probability \(L/3^i\) to the key at height \(i\). Write \(a_N=c/2,\ e_N=S^N(t_N)/D_N\). Then
\[
     E_Q a_N=e_N\to1,\qquad
     E_Q a_N^p=H_N(p),\qquad E_Q a_N M_N=R_N .
\]
On the good subsequence choose a large constant \(B\) so that \(E_Q a_N\mathbf1_{M_N>B}\le R_N/B\le1/4\). Hölder gives \(Q\{M_N\le B\}\ge c_*>0\) there. This bounds \(E_P\min(1,M_N)\) below by \(c_*/B\) for \(B\ge1\), proving regularity. In particular
\[
  \sup_i E_Q \log M_i<\infty,\qquad
  \sup_i E_Q M_i^\epsilon<\infty\quad\text{for some }\epsilon>0 .
\]
With \(U_i\) the absolute mean sign of the fair tile at height \(i\), \(K_i=E_Q U_i^2\) is nonincreasing and summable. Hence \(iK_i\to0\). For the digit, discard one partial tile and bound the absolute discrepancies of the complete ones. This yields
\[
       \max_{n\le D_N}\frac{|2S(n)-3n|}{D_N}
         \le 2^N/D_N+E_Q a_N U_N
         \le 2^N/D_N+H_N(p)^{1/p}K_N^{1/r},
\]
using \(r\ge2\). This proves (2) and does not use the word argument.

## 3. One top list at many different heights

Fix \(N\), put \(t=t_N,\ m_i=S^i(t)\), and take \(0\le i\le N\). For \(0\le s\le t\) put
\[
 a_{N,s}=\tfrac12\#\{\text{visits to the key by the first }s
                          \text{ top indices}\},\qquad
 a_{i,s}=E_P[a_{N,s}\mid\mathcal F_i],\qquad
 a_i=a_{i,t},\qquad e_i=E_Qa_i=\frac{m_i}{2^{N+1}q^i}.
\]
These \(a_i,e_i\) use this one list throughout. In particular \(e_0=t/2^{N+1}\). We claim
\[
   \sup_{N\ge i\ge0} E_Q(a_i/e_i)^p<\infty,\qquad
                    e_j\le C e_i\quad (0\le i\le j\le N).          \tag{5}
\]

For the first estimate use the trits read **upward from the physical site**. Their first \(i\) entries are equivalent to the height-\(i\) key and an offset in that tile. On the prefix \([0,m_i)\), the density on these trits relative to the uniform law is \(a_i/e_i\), constant over all offsets of each key. Indeed each of its \(2^{N-i}\) refinements was averaged with equal weight under \(P\), and each visit to the key gives one visit to every offset.

Choose the least \(k\ge1\) with \(D_k\ge m_i\). Since \(m_i\ge m_N/2^{N-i}\), we have \(k+1\ge i\). The complete prefix at depth \(k+1\) contains our interval because \(D_{k+1}-2^{k+1}\ge D_k\). Its length is at most \(9m_i\), using \(t\ge2\) when \(k=1\). By (1) its density at full depth has bounded \(p\)-moment, as the normalization factor \(S^{k+1}(t_{k+1})/D_{k+1}\) is bounded below. Project to the first \(i\) trits and use conditional Jensen. Restricting the interval then increases any density by at most nine. This proves the first part of (5).

Now sample a site uniformly in \([0,m_j)\). At depth \(j-i\) let the enclosing tile have normalized length \(Y=L/q^{j-i}\). Its law comes from projecting those \(j\) trits to their first \(j-i\) entries. The just-proved moment bound and the \(Q\) upper tail for \(M_{j-i}\) give \(\Pr(Y\le B)\ge1/2\) for one fixed \(B\). The interval contains exactly \(m_i\) complete tiles at that depth, so
\[
                  e_i/e_j=E(1/Y)\ge 1/(2B).
\]
This is the one-sided comparison in (5).

The number of ranges needed below is small. In fact
\[
       |\log(e_N/e_0)|\le C\sum_{i<N}|2S(m_i)-3m_i|/m_i
                          =o(N^{1/p}).
\]
The chain \(m_i\) increases by a factor at least \(4/3\) at every step. For this lower bound on \(W\) remove \(m_i\bmod 3\) initial twos and group the rest in triples. Thus each interval \([D_k/3,D_k]\) contains only boundedly many chain entries. The \(r\)-th powers of the summands have total tending to zero by (2) since \(m_0\ge m_N/2^N\to\infty\). Apply Hölder. As \(e_N\to1\), taking running maxima proves \(F(k)=o(k^{1/p})\).

## 4. Varying the word test and its endpoint

Partition the indices \(0,\ldots,N\) by the dyadic range of \(\max_{i\le j\le N}e_j\) at index \(i\). The maximum is nonincreasing and bounded below by \(e_N\). By (5) there are at most \(C(1+\log^+ e_0)\) consecutive groups, and within one group \([u,z]\) of range \([D,2D)\) we have
\[
                   c D\le e_i\le2D .
\]
Here \(D\) denotes a dyadic scale, unrelated to \(D_N\). For \(u\le b<d\le z\) put
\[
       B(b,d)=D^{-1}\max_s E_Q|a_{d,s}-a_{b,s}|.
\]
The [ordered-count lemma](ordered_cuts.md) gives
\[
                \sum_j B(b_j,d_j)^r\le C h                        \tag{6}
\]
whenever the step intervals have overlap at most \(h\). Indeed use \(X_i(v)=(a_{i,v}-a_{i,v-1})/D\) there. The moment bound follows from (5), and the relative entropy from time \(u\) to \(z\) is bounded by \(E_Q\log M_z\). This is the step that permits both the endpoint and the set of words to vary.

Write \(H=\lceil\log_q l\rceil\). At each \(u\le j<z\) choose a function \(f_j\) of \(l\) letters taking values in \([0,1]\). On the fair tree let \(G_j^*\) denote the internal sum of \(f_j\) in the \(j\)-tile minus \(L_j\rho_l(f_j)\), divided by \(q^j\). The [fair boundary estimate](cut_windows.md) gives
\[
 \begin{aligned}
 |G_j^*|&\le M_j,\qquad G_j^*\text{ is }\mathcal F_{j+1}\text{-measurable},\\
 |E_P(G_j^*\mid\mathcal F_i)|&\le (l-1)q^{i-j}M_i
                                              \quad(0\le i\le j).
 \end{aligned}
\]
It applies to arbitrary sets of words since a crossing start costs at most one. For the first \(s\) top indices the sum of the individually centered internal counts divided by \(m_j\) is \(E_P[a_{j+1,s}G_j^*]/e_j\).

Charge \(j<u+H\) at unit cost. For \(j\ge u+H\), subtract \(a_{j-H,s}\) from \(a_{j+1,s}\). The part subtracted is expanded into \(a_{u,s}\) and single-step differences through \(j-H\). This yields
\[
 \frac{\max_s|E_P[a_{j+1,s}G_j^*]|}{e_j}
 \le C\left(B(j-H,j+1)+lq^{u-j}
          +\sum_{i=u+1}^{j-H}q^{i-(j-H)}B(i-1,i)\right).           \tag{7}
\]
For the first difference use \(M_j\le(3/2)M_{j+1}\), since it may use the terminal orientation. For all earlier terms take the indicated conditional expectation and use \(M_i\,dP=dQ\) on \(\mathcal F_i\). The term at \(u\) uses \(E_Q a_{u,s}\le e_u\).

By (6) the first terms on the right of (7) have \(r\)-th power sum \(O(1+H)\). The second terms are bounded by a geometric series starting at at most one. The final sequence is a convolution with a summable geometric kernel, so has bounded \(r\)-norm by (6) with overlap one.

For an endpoint anywhere up to \(m_j\), move to the preceding \(j\)-cut. This costs at most \(2^j/m_j\) after normalization. The sum of these costs is bounded since \(m_j\ge c\,2^{N+1}q^j\) by (5) at the final index. Reinstating all starts crossing joins costs at most \(\min(1,tl/m_j)\le\min(1,l(3/4)^j)\) with sum \(O(1+\log l)\). Choose at every \(j\) the endpoint and indicator attaining the maximum. Charge the last index of each group at unit cost, as its orientation could leave the group. Summing gives
\[
 \sum_{j=0}^N \left(\max_{1\le n\le m_j}\frac{nT_l(n)}{m_j}\right)^r
       \le C(1+\log l)(1+\log^+ e_0).                               \tag{8}
\]

## 5. From the chain to the harmonic sum

For \(N=\lceil\log_3 X\rceil+1\) we have \(m_N\ge X\) and \(m_0=2^{N+1}\exp(o(N^{1/p}))\). Thus for fixed \(\log_3 2<\lambda<1\) the chain covers \([X^\lambda,X]\) for all large \(X\). Each interval \((m_{j-1},m_j]\) has bounded harmonic weight and \(m_j/n\le2\) there. Apply (8). Iteration through finitely many such windows gives (3) for any smaller fixed positive \(\lambda\).

For (4), use \(l=\max_{n\le X}l(n)\) and project to the shorter words. The right side of (3) is \(o(\log X)\) under either stated condition. Hölder yields the same little-oh bound for the first-power sum on \([X^\lambda,X]\). The remaining terms cost at most \(\lambda\log X+O(1)\). Let \(\lambda\) decrease to zero.

At the cubic endpoint the statement gives a concrete restriction on exceptions. For any fixed \(l,\eta>0\), with \(l\) integral, only \(O_\lambda((1+\log l)\eta^{-3})\) disjoint doubling intervals in \([X^\lambda,X]\) can contain an \(n\) with \(T_l(n)\ge\eta\). Use (8) directly, as a chain interval meets only a bounded number of disjoint doubling intervals. This count is uniform in \(X\). It does not show that the last exceptional interval is finite.
