# A finite set of return lengths forces algebraic integrality

16 December 2026 · Proposed proof for review

Use \(W=221121\ldots\), \(K=1W\), \(S(p)=\sum_{i<p}W_i\), and let \(P(n)=P_W(n)\) count the different length-\(n\) words occurring anywhere in \(W\).

**Theorem.** Suppose
\[
   \liminf_{n\to\infty}P(n)/n<\infty,\qquad
                       S^t(n)/n\longrightarrow\Lambda             \tag{1}
\]
for an integer \(t\ge1\). Then \(\Lambda\) is an algebraic integer and every conjugate has modulus at most \(\Lambda\).

In particular **a rational ordinary digit frequency implies \(P(n)/n\to\infty\)**, since at \(t=1\) the mean \(1+f\) would be a rational number strictly between 1 and 2. Adding the initial 1 changes \(P(n)\) by at most one. No uniform estimate over translated intervals, recurrence or bound on the rate of convergence in (1) is necessary.

## 1. Matching phases cost subexponentially many choices

Use the key
\[
              (W_p,c(p),c(S(p)),\ldots,c(S^{h-1}(p))),
             \qquad c(p)=2-(p\bmod2).
\]
Write \(Q_h\) for the number of distinct such keys over all \(p\ge0\), and \(B_h\) for the number starting with 2. The first hypothesis in (1) implies
\[
                             Q_h=\exp(o(h)).                      \tag{2}
\]
Indeed the [factor exponent theorem](classical_complexity.md), (1)–(3) there, gives \(d_W=0\) and hence \(b(0)=\lim h^{-1}\log B_h=0\). Also \(Q_h\le3 B_h\). Each 1 is followed within one or two steps by a 2 and the phase moves through that many 1's are permutations on the \(h\) bits.

Here is also the shorter route using only the reconstruction estimate of that proof. One has \(B_{j+k}\le B_j B_k\) for \(j\ge3\) by taking a 2 in the expanded word and transporting the next \(k\) colors to it, an injective map for each fixed initial key. Thus the exponential rate exists. If positive, stop each infinite key starting with 2 when its expanded length first reaches \(n/4\). The lengths are then less than \(n/2\), and all heights lie between \(\log_2(n/4)\) and \(O(\log n)\) by uniform growth from 2. Even at the lowest stopping height there are \(n^{\epsilon}\) or more distinct prefixes for some \(\epsilon>0\), each extending to the cut. Some one height thus has \(\gg n^{\epsilon}/\log n\) stopped keys. By [bounded reconstruction, §5](classical_complexity.md), \(M\) stopped keys at one height give \(P(n)\gg n(M-4)\) for \(M>4\). This contradicts (1).

## 2. A common finite list for all return displacements

Choose integers \(N_i\to\infty\) with \(P(N_i)\le C N_i\) for a fixed positive integer \(C\). At some
\(k_i\in[\lfloor N_i/2\rfloor,N_i-1]\) one has \(P(k_i+1)-P(k_i)\le2C\), by summing differences. Use the directed graph of length-\(k_i\) words, with one edge per length-\((k_i+1)\) word joining its prefix to its suffix. Every vertex has one or two outgoing edges. There are at most \(2C\) branching vertices.

From each branch take one of its two edges and continue as long as the next edge is forced. This must reach a branch, possibly the same one. A directed cycle without branches would trap the actual word after the occurrence of any one of its vertices, contrary to [absence of fifteenth powers](macro_repeats.md). Thus there are at most \(D=4C\) paths of this kind and their lengths in edges are at most \(P(k_i)+1\). Pad the list \(L_{i1},\ldots,L_{iD}\) of lengths with zeros.

Every displacement \(u>0\) between equal \(k_i\)-words is the length of a closed walk. Rotate it to start at a branch and split it at all branch visits. This writes
\[
               u=\sum_{l=1}^D a_l L_{il},\qquad
               a_l\in\mathbb Z,\quad 0\le a_l\le1+14u/k_i.          \tag{3}
\]
Indeed all visits to one vertex in the original half-open segment of \(u\) starts have mutual distances greater than \(k_i/14\) by the same power bound. Rotation changes no counts of outgoing edges.

Pass to a subsequence on which \(L_{il}/N_i\to\ell_l\) for every \(l\). **This list will stay fixed for all depths.** The coefficients in (3) are controlled even if some of the limiting lengths are zero.

## 3. Integrating matched blocks

Fix any positive integer \(m\). Among the first \(C Q_{tm} N_i+1\) positions, two have the same length-\(N_i\) word and the same key through \(tm\) colors. Their displacement \(d_i\) satisfies
\[
                         N_i/14<d_i\le C Q_{tm}N_i.
\]
Pass to a further subsequence with \(d_i/N_i\to z_m\). For \(j=0,\ldots,m\), apply \(S^{tj}\) to both ends of both copies. The expanded words are equal since their first colors agree at every level and the digits determine the lengths. By (1), their lengths divided by \(N_i\) tend to \(\Lambda^j\) and their displacement divided by \(N_i\) tends to \(z_m\Lambda^j\). Indeed the error in \(S^{tj}(p)=\Lambda^j p+o(N_i)\) is uniform on \(0\le p\le (C Q_{tm}+1)N_i\) for this **fixed** \(m\). For all large \(i\) each copy has length at least \(k_i\).

Use (3) on the first \(k_i\) sites of each expanded pair, then take a further subsequence fixing the finitely many bounded integer coefficients for this \(m\). This gives
\[
 \begin{aligned}
     z_m\Lambda^j&=\sum_{l=1}^D a_{mjl}\ell_l\qquad(0\le j\le m),\\
      1/14\le z_m&\le C Q_{tm},\qquad
      0\le a_{mjl}\le1+28C Q_{tm}\Lambda^j.                       \tag{4}
 \end{aligned}
\]
Changing \(m\) can change both the subsequence and \(z_m\). It leaves the same \(\ell_l\) on the right.

## 4. Arithmetic of the list

The rational span of the \(\ell_l\) has dimension at most \(D\). Taking \(m=D\) in (4) and dividing a dependence by \(z_m>0\) shows that \(\Lambda\) is algebraic of degree at most \(D\).

For the rational case alone write \(\Lambda=p/q\) in lowest terms. Choose a rational vector space basis of this span, scaling the basis vectors by a common rational factor so every \(\ell_l\) has integer coordinates. Some nonzero coordinate of \(z_m\) is \(O(Q_{tm})\) in magnitude, yet divisible by \(q^m\) by (4) at \(j=m\). Equation (2) forces \(q=1\).

For the full assertion take the number field \(F=\mathbb Q(\Lambda)\) and a basis of the **\(F\)-span** of the \(\ell_l\) over \(F\). Again scale the basis so that the coordinates of all \(\ell_l\) lie in its ring of integers. Select one nonzero coordinate \(c_m\) of \(z_m\). By (4) both \(c_m\) and \(\Lambda^m c_m\) are algebraic integers. Uniformly over the finitely many embeddings \(\iota:F\hookrightarrow\mathbb C\),
\[
              |\iota(c_m)|\le\exp(o(m)),\qquad
              |\iota(\Lambda^m c_m)|\le\Lambda^m\exp(o(m)).
\]
The norm of \(c_m\) has absolute value between 1 and \(\exp(o(m))\), so each \(|\iota(c_m)|\) is at least \(\exp(-o(m))\). Taking roots gives \(|\iota(\Lambda)|\le\Lambda\). If \(\Lambda\) were nonintegral there would be a prime ideal at which it has negative integral valuation. Then \(c_m\) would be divisible by the \(m\)-th power of that prime ideal, implying absolute norm at least \(2^m\), impossible. This proves the theorem.

The [finite-cycle argument](finite_cycles.md) supplies some \(t\) in (1) automatically under the first hypothesis. The [geometric repetition argument](macro_repeats.md) deals separately with arbitrary morphic presentations, whose complexity need not be linear.
