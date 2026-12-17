# How many shortest exact circles are there?

16–17 December 2026 · Proposed proof and finite calculation

[The circular sampling theorem](circular.md) gives a minimum length \(D_h=2\cdot3^h\) for the exact canonical frequencies of all words of length \(n\), where \(h\) is the maximum derivative height at that length. Write \(C(n)\) for the number of shortest such circles and \(T_h\) for the number constructed from Euler circuits of the phase graph. We identify rotations only.

**Theorem 1.** With natural logarithms,
\[
 \boxed{\quad \lim_{h\to\infty} 2^{-h}\log T_h
        =\log2-\frac12\sum_{j\ge1}\frac{p_\infty(j)}{j}
        \ >\ 0.693132 .\quad}                                      \tag{1}
\]
Here \(p_\infty(j)\) is the probability that an independent fair word of \(2j\) input digits restores an independent fair **infinite** list of run colors. The right side is at most \(\log2\). Equality holds precisely if every nonempty positive input fixes a null set of infinite lists under the fair measure. This last question, related to the [random driver census](random_census.md), remains open. The numerical lower bound uses an integer enumeration at 20 color bits. In particular at least \(2^{0.999978\cdot2^h}\) different shortest circles exist for every sufficiently large \(h\).

**Theorem 2.** As \(n\to\infty\), with \(L=D_h\) the minimum sample size,
\[
                  \boxed{\qquad \log C(n)\asymp L/n .\qquad}      \tag{2}
\]
More precisely, with \(H_m\) the conditional entropy in nats of the next digit given the preceding \(m\) digits under the canonical law,
\[
 0\le L H_{n-1}-\log C(n)
       \le C\,2^h\log\left(1+\frac{L}{n2^h}\right).                 \tag{3}
\]
For example \(\log C(n)\sim L H_{n-1}\) whenever \(L/(n2^h)\to\infty\). The hypotheses determining exactly when *all* shortest circles come from the basic tour construction are studied further in [the graph with protected vertices](circle_graph.md).

These counts concern optimal finite samplers for the full smooth language. The constants do not describe frequencies of words in the classical sequence.

## 1. Counting tours and taking the limit

We use the directed matrix-tree theorem and the last-exit proof of the BEST theorem. For a balanced strongly connected directed multigraph, let \(\tau\) be any diagonal cofactor of its out-Laplacian. It counts spanning trees directed toward the deleted vertex. With all arrows distinguished, the number of Euler circuits modulo rotation is
\[
                         \tau\prod_v(d_v-1)! ,                     \tag{4}
\]
where \(d_v\) are outdegrees. Indeed fix one first arrow. At every vertex except its tail the last departures form a tree toward that tail. A directed cycle in these last departures is impossible by following the strictly increasing departure times. Given the tree, order the remaining departures at each vertex, keeping the chosen first arrow first at its tail. Following the orders cannot stop early. Balance forces a stop at the initial vertex, and any unused outgoing edge would leave an unused last edge and hence an unused chain to that vertex. This proves (4). The same argument applies to loops.

Put \(N=2^h\) and use \(h\ge1\). The one-letter phase transition \(P_h\) averages the two digit permutations on \(N\) states. All outdegrees are two and the Laplacian is \(2(I-P_h)\). Since the first color toggles, write
\[
              P_h=\begin{pmatrix}0&A\\ B&0\end{pmatrix},\qquad
              K_h=AB,\qquad M=N/2 .
\]
Thus \(K_h\) reads two independent input letters on the \(M\) states with first color 1. Its moves are \(X^a Z^b\) in text order, \(1\le a,b\le2\), with the usual shorter digit operators \(X,Z\). The two diagonal blocks of \(P_h^{2j}\) have the same trace. Hence
\[
      p_h(j)=M^{-1}\operatorname{tr} K_h^j
            =N^{-1}\operatorname{tr}P_h^{2j}\downarrow p_\infty(j).
\]
The decrease follows by testing successively more bits on the same input.

Deleting one vertex in the first class and eliminating the second class gives \(T_h=2\) times the corresponding cofactor of \(4(I-K_h)\). Since a balanced Laplacian has equal cofactors, this is equivalently
\[
                       T_h=\frac{2^N}{N}\det{}_\perp(I-K_h),        \tag{5}
\]
where the determinant is on vectors of zero sum. For example \(T_1=2,\ T_2=4,\ T_3=32,\ T_4=9216\). Also \(T_0=1\) by direct inspection.

### A uniform bound on the tail

We give explicit constants for convergence and for the numerical lower bound. On the \(M\)-state suffix let \(E(f)\) be the normalized symmetric graph energy of [the recursive comparison](phase_transfer.md). For \(h\ge2\) its \(i+1\)-st eigenvalue in increasing order is at least
\((i/M)^\alpha/182\) for \(1\le i<M\), with \(\alpha=\log_2(7/5)<1/2\). The [two-letter calculation](phase_walks.md#3-why-independent-positive-letters-suffice) gives
\[
                  \|f\|^2-\|K_h f\|^2\ge E(f)/36.
\]
Indeed the variance of four equal-weight images includes \(1/16\) times the two squared differences between moves \(11,12\) and \(11,21\). Their sum dominates \(4E(f)/9\). These norm comparisons are unaffected by using counting measure on both sides.

Consequently the \(i\)-th singular value on zero-sum vectors in decreasing order is at most \(\exp(-\sqrt{i/M}/13104)\). This uses the minimum-maximum principle for \(I-K_h^*K_h\) and \(\sqrt{1-u}\le e^{-u/2}\). By the Schatten Hölder inequality applied to \(j\) copies of the restricted operator,
\[
 \begin{aligned}
 |p_h(j)-1/M|
   &\le M^{-1}\sum_{i=1}^{M-1}
                       \exp(-j\sqrt{i/M}/13104)\\
   &\le \int_0^1\exp(-j\sqrt{x}/13104)\,dx
    \le 2(13104/j)^2.                                            \tag{6}
 \end{aligned}
\]
At \(M=1\) the centered trace is zero. In particular all eigenvalues on the complement of the constants are inside the unit disk, and the log determinant on that space can be expanded in traces, including complex conjugate pairs. From (5),
\[
 N^{-1}\log T_h
    =\log2-\frac{\log N}{N}
                  -\frac12\sum_{j\ge1}\frac{p_h(j)-1/M}{j}.
\]
Equation (6) permits the limit term by term. This gives the identity in (1). Odd numbers of letters can never restore the first bit. Since every specified finite input has positive sampling probability, the equality characterization follows.

### Finite enumeration

At \(h=20\) put \(k=10,\ M=2^{19}\). The [exact return table](data/positive_traces.csv) gives
\[
 s=\sum_{j=1}^{20}p_{20}(j)/j<0.000002818,\qquad
 U=M^{-1}\|K_{20}^{10}\|_{\rm HS}^2
    =\frac{1651723000688}{576460752303423488}.
\]
The subscript denotes the Hilbert–Schmidt norm, the square root of the sum of squares of the entries. A useful threshold has been crossed. Removing the constant part, the squared norm of this tenth power is \(MU-1<r^2\) for \(r=0.709\). This also bounds the square of its operator norm on the centered space.

For \(j=20+a\), split the centered trace into powers \(10,a,10\). Cauchy–Schwarz for the two outside factors gives
\[
 p_\infty(j)\le p_{20}(j)
        \le 1/M+(U-1/M)r^{\lfloor a/10\rfloor}.
\]
Indeed each full group of ten steps in the middle contracts by at least the indicated factor, and the remaining steps have norm at most one. Summing the second term divided by \(20+a\), \(a\ge1\), gives less than \(0.000000823\). Sum through \(a=299\) and then bound the denominator below by 320 in the geometric tail. With \(J=13{,}420{,}000\), sum the constant term to \(J\) and apply (6) thereafter. Thus
\[
 \log2-\lim_h 2^{-h}\log T_h
  \le\tfrac12\{s+M^{-1}\log(J/20)+0.000000823+(13104/J)^2\}
       <0.0000151 .
\]
For (1) use \(\log2>0.69314718\). The arithmetic with the unrounded geometric sum and a rational upper bound on the logarithm is checked exactly by [the verifier](verify_circles.py).

For each starting phase, [the enumeration](positive_traces.cpp) counts forward paths through \(k\) steps of two letters and records the histogram of endpoints at step \(k\). Its squared norm before division counts ordered collisions. The inner product with the analogous **backward** histogram at step \(i\) counts loops at step \(k+i\). This visits only \(O(M4^k)\) paths at the last layer in each direction, even at \(2k\) steps. The denominator for the collision calculation is \(M4^{2k}\). Small graphs and the arithmetic of the bound have a [separate check](verify_circles.py).

The [folded implementation](positive_pairs.cpp) computes the 20-bit row. Flipping either of the last two colors commutes with each input transition. The preceding outputs do not depend on the last color, and flipping the penultimate color changes the penultimate word to its complement of the same length. Thus four starting phases give identical return and collision counts. During the walk the full endpoint is still used when comparing two paths. Both programs agree on all rows at 10, 14 and 18 bits and on the first 18 returns at 20 bits.

## 2. The full circular count

Make the directed graph whose vertices are smooth \((n-1)\)-words, with one arrow for each smooth \(n\)-word from its prefix to its suffix. Give this arrow multiplicity \(m_w=L p(w)\), and use \(d_v=L p(v)\) at vertices. The graph is balanced by consistency, and strongly connected since the [exact circle](circular.md) visits all arrows. The construction includes \(n=1\) with one empty vertex.

Circuits project to circular words and conversely. Windows overlap in the required \(n-1\) letters, and every projected circle is primitive by the lower bound on \(L\). There are therefore exactly \(\prod_w m_w!\) ways to distinguish the arrows of a projected circle up to cyclic rotation. Thus
\[
              C(n)=\frac{\tau\prod_v(d_v-1)!}{\prod_w m_w!}.        \tag{7}
\]
For computation it suffices to keep the set \(\mathcal B\) of vertices allowing both next letters. Starting at a branch, continue along each choice to the next branch. A path cannot be trapped in a cycle of nonbranches by strong connectivity. Keep the multiplicity of its first arrow on the resulting short graph and let \(\tau_*\) be its tree count toward one fixed branch. In a tree of the original graph rooted there each nonbranch has one possible successor and \(d_v\) choices of outgoing copy. The assignments at branches reach the root exactly when their shortened arrows do. This proves
\[
 C(n)=\tau_*\prod_{v\in\mathcal B}
                  \frac1{d_v}\binom{d_v}{m_{v1}}.                  \tag{8}
\]
In particular \(1\le\tau_*\le\prod_{v\in\mathcal B} d_v\). This upper bound just counts choices of outgoing arrows. No independence of consecutive windows is used. [The table](data/circles.csv) gives both counts at selected sizes. The [program](count_circles.py) only needs one exact circle to build the word graph with all multiplicities.

### Size of the logarithm

Write \(b=|\mathcal B|\), and let \(H(t)\) be binary entropy in nats. The elementary estimates
\[
       dH(k/d)-\log(d+1)\le\log\binom dk\le dH(k/d)
\]
follow by evaluating the binomial law with parameter \(k/d\) at its mode \(k\). Since \(\sum_{\mathcal B}d_vH(m_{v1}/d_v)=L H_{n-1}\), (8) yields
\[
 0\le L H_{n-1}-\log C(n)
             \le2\sum_{\mathcal B}\log(1+d_v)
             \le2b\log(1+L R_{n-1}/b) ,                            \tag{9}
\]
where \(R_m\) is the probability of a choice of next digit after \(m\) letters.

There are at most \(6\cdot2^h\) branches. Indeed every nonempty right-special word is a suffix of its [unique completion](completion.md) of equal probability, since a forced right flank would exclude branching. Each completion has height at most \(h\), since the height is read from the power of three in the denominator. There are at most \(3\cdot2^j\) bispecial words of height \(j\), including the empty word at height zero. At one fixed suffix length a given completion contributes at most one word. This proves the bound, including \(n=1\).

Now [the next-digit estimates](next_digit.md) give \(3/(n+3)\le R_{n-1}\le5/(n+3)\), and the two branching entropies are bounded below by \(H(1/3)>0\). Thus \(H_{n-1}\asymp1/n\). The last bound in (9) increases with \(b\), proving (3). If \(x=L/(n2^h)\) is large enough, \(\log(1+x)/x\) is small and (3) gives the lower bound in (2). On the remaining bounded range of \(x\), (1) and \(C(n)\ge T_h\) give it. The other direction follows from the upper bound in (9).
