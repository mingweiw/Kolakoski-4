# If the ordinary limit were biased, how many words could occur early?

17 December 2026 · Proposed proof for review

Use \(W=221121\ldots,\ S(n)=\sum_{j<n}W_j,\ q=3/2\) and the entire infinite list \(\Theta(p)=(S^i(p)\bmod2)_{i\ge0}\). Let
\[
    T(N,L)=\#\{(W[p:p+L],\Theta(p)):0\le p<N\},\qquad 1\le L\le N .
\]
The next \(L\) letters are included even if the last ones lie past \(N\). The number \(T(N,1)\) counts the distinct infinite **keys**. For \(L>1\) equality of two records means that the two blocks agree and all their corresponding cuts have identical lists, since each update through a digit is deterministic. Every pair of such copies stays equal through every further run integration.

Write \(1+d_W\) for the [exponent of all word counts in the classical language](classical_complexity.md). Let \(d\) denote the full smooth parameter, so \(0\le d_W\le d\).

**Theorem.** Suppose there is a noncentral mean with a power bound on the ordinary prefix errors,
\[
        |S(n)-rn|\le C n^\alpha\quad(n\ge1),\qquad
               r\ne q,\quad 0<\alpha<1.                            \tag{1}
\]
No bound on all intervals of a given length is assumed. Then for every \(D>d_W\), with \(\beta=\alpha D/(1-\alpha)\),
\[
 \boxed{\quad T(N,L)\ \ll_{r,C,\alpha,D}\
   \begin{cases}
      N^{\alpha(1+D)},& L\le N^\alpha,\\
      L(N/L)^\beta,& N^\alpha\le L\le N .
   \end{cases} \quad}                                               \tag{2}
\]
In particular if \(\alpha<1/(1+d_W)\), we have \(T(N,L)=o(N)\) **for every \(L=o(N)\)**. Among the first \(N\) starting positions a proportion tending to one then have arbitrarily many other copies of their \(L\)-word with exactly the same infinite list. This implication is uniform along all choices of \(L\) in that range.

The [certified exponent](complexity.md) gives \(1/(1+d)>0.36907024\). Thus, if the infinite lists are all distinct, any estimate
\[
                         S(n)=rn+O(n^{0.36907024})
\]
would force \(r=3/2\). The same holds assuming only that the limsup exponent of the number of different infinite lists in the first \(N\) positions is one. The estimates do not establish a power bound or resolve infinite equality of lists. The implication concerns a hypothetical **error in counts**, before division by \(n\). A prefix estimate for \(K=1W\) is equivalent to (1) with a changed constant.

## 1. The complementary pairs test on its own

Let \(\omega\) be the [growth exponent of the longest complementary pair](split_rate.md) and \(A(N)\) count the distinct infinite lists among \(1,\ldots,N\). Put \(\tau=\limsup \log A(N)/\log N\). Without (1),
\[
       \boxed{\qquad
       \omega\ge\min\left(\frac{\log u}{\log v},
                           \frac{\tau}{1+d_W}\right)
                \ \ge\ \frac{\tau}{1+d} .
                   \qquad}                                        \tag{3}
\]
Here \(u,v\) are the numerical growth bases used in that note, so \(\log u/\log v>0.99994\). The second comparison uses \(d\ge\log2/\log(3/2)\).

It suffices to consider \(\omega<\lambda<\log u/\log v\). Two equal words of length \(L=\lceil N^\lambda\rceil\) starting by \(N\) must have the same infinite list for all sufficiently large \(N\). Otherwise take their first disagreement at bit \(j+1\) starting the numbering at 1. Through \(j\) integrations the words stay equal. The next integration supplies complementary words of length at least \(c L u^{j+1}\), since at least \(L/5\) original letters are 2. The endpoint is at most \(C' N v^{j+1}\). For \(\omega<\lambda'<\lambda\) this exceeds the allowed complementary length bound at that endpoint in the following sense,
\[
            \frac{c L u^{j+1}}{(C' N v^{j+1})^{\lambda'}}
              \ \longrightarrow\ \infty
\]
uniformly in \(j\), a contradiction. Thus \(A(N)\le P_W(L)=L^{1+d_W+o(1)}\). Let \(\lambda\downarrow\omega\), obtaining (3). At fixed \(r\ne q\), inequality (2) of [the split test](split_rate.md) also bounds the upper exponent of \(E_r(N)\) from below by (3).

## 2. A common error bound at every depth

For the rest of the proof assume (1). The mean \(r\) lies in \([4/3,5/3]\) by the absence of triples. There is a constant \(B\) such that **for all** \(j\ge0\), \(p\ge1\),
\[
                   |r^{-j}S^j(p)-p|\le Bp^\alpha .                 \tag{4}
\]
Indeed, with \(x_i=r^{-i}S^i(p)\), (1) gives
\[
            |x_{i+1}-x_i|\le(C/r)\,r^{-(1-\alpha)i} x_i^\alpha .
\]
While \(x_i\le 2p\) the whole sum is at most \(B_0p^\alpha\) for a fixed \(B_0\). For large \(p\) this precludes a first crossing of \(2p\). For the remaining \(p\), monotonicity of \(S^i\) and comparison with one fixed larger argument give a common upper bound on \(x_i\), so the same geometric summation applies. At \(p=0\) the assertion is immediate. Thus on any fixed range \(0\le a\le b\le c M\),
\[
       \left|r^{-j}(S^j(b)-S^j(a))-(b-a)\right|
                            \le B_c M^\alpha .                      \tag{5}
\]
The constant depends on \(c\) but not on \(j\) or the position of the interval inside that range.

Two equal words of length \(k\ge K_0 M^\alpha\) starting by \(2M\), ending by \(4M\), have identical infinite lists, for a sufficiently large constant \(K_0\). In fact if they first split at the integration numbered \(j\ge1\), their two complementary images would have length at least \(r^j(k-B_4 M^\alpha)\) by (5) and endpoints at most \(C_1 r^j M\) by (4). Their discrepancies require
\[
       |r-q|\, r^j(k-B_4 M^\alpha)\le 2C(C_1 r^j M)^\alpha .
\]
This is impossible for \(K_0\) large, uniformly in \(j\). In particular a word of length \(\lceil K_0 N^\alpha\rceil\) at a start below \(N\) determines every shorter word there and the full list, for large \(N\). This proves (2) for \(L\le N^\alpha\), by \(P_W(k)\ll_D k^{1+D}\). Increasing the constant in the chosen word length proves the same order for \(L\le C_2 N^\alpha\) with any fixed \(C_2\).

## 3. Lifting words of an intermediate size

We give the counting details for large \(L\). A direct bound using the maximum number of offsets in a single tile would lose a power in this argument.

Fix \(K\) larger than \(K_0,2 B_4,10\). For \(L\ge K N^\alpha\), choose the largest nonnegative integer \(j\) for which
\[
             L/r^j\ge K M^\alpha,\qquad M=N/r^j .
\]
Then
\[
       K M^\alpha\le L/r^j<K r^{1-\alpha} M^\alpha,\qquad
       M\asymp (N/L)^{1/(1-\alpha)} .                              \tag{6}
\]
If \(N/L\) stays below a sufficiently large fixed constant we may use \(T(N,L)\le N\). Thus we may suppose \(M\) is large enough for every bound below. Set \(\ell=\lceil L/r^j\rceil\), so \(\ell\asymp M^\alpha=o(M)\).

For a start \(p<N\) take \(a\) with \(S^j(a)\le p<S^j(a+1)\). By (4), \(a<2M-1\) for large \(M\), using \(\lfloor2M\rfloor\) or \(\lfloor2M\rfloor-1\) as an upper test. Starts with \(a<\ell\) number at most \(S^j(\ell)\ll L\). For the other starts take **all** \(\ell\) possible driver words of length \(4\ell\) starting at
\[
                       b=a-\ell+1,\ldots,a .
\]
All end by \(4M\). Each of their \(j\)-step images contains \([p,p+L)\). Indeed the left endpoint is no later than \(S^j(a)\) and the right endpoint is beyond \(S^j(a+1)+L\) by (5), since the unused driver length to the right of \(a+1\) is at least \(3\ell\). Each image has length \(O(L)\) by (5) as well. By §2 each such driver word determines its entire list, so the image and the infinite lists at all image offsets are determined. To see the last assertion, delete the first \(j\) parities at the image start and then update through its successive digits.

The \(\ell\) driver words supply at least \(\ell/15\) different values. No equal words of length \(4\ell\) at distance at most \(4\ell/14\) are possible, by the [power bound](macro_repeats.md#1-a-uniform-bound-on-powers). Thus a given word can appear at most 15 times among these starts. For each distinct bottom record choose a representative. It is supplied by at least \(\ell/15\) different pairs of a driver word and an image offset, and each such pair determines only one bottom record. Therefore
\[
          T(N,L)\ \ll\ L+L\,P_W(4\ell)/\ell
                 \ \ll_D\ L \ell^D
                 \ \ll_D\ L (N/L)^{\alpha D/(1-\alpha)}
\]
by (6). The range between \(N^\alpha\) and \(K N^\alpha\) follows from §2 since the two bounds are comparable there. This proves (2).

## 4. How many copies must remain?

Choose \(D>d_W\) so that \(\alpha(1+D)<1\), possible in the stated range. With \(U=\max(L,N^\alpha)\), (2) reads
\[
                     T(N,L)/N\ll (U/N)^{1-\beta}.
\]
The proportion of starts with fewer than \(z\) representatives of their own record is at most \(zT(N,L)/N\). One may even ask for copies in the same subinterval of a partition into \(k\) intervals, at the extra cost of a factor \(k\), by counting the record and interval together. For example, with \(L=o(N)\), take both \(k\) and \(z\) of order \((N/U)^{(1-\beta)/3}\). Almost all starts then have a growing number of copies at distances \(o(N)\), with the entire phase list identical.

These conclusions concern the actual positions in a prefix. All uses of a limiting exponent in the proof are upper bounds on **distinct words**, independent of their frequencies.
