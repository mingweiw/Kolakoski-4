# One score on maximal matching stretches

15 December 2026

A maximal match is a consecutive stretch of equal letters on one diagonal of the comparison of a string with itself. Compare only distinct positions, allowing overlap. We charge a stretch **once**, even if it contains a large number of shorter matches. A linear bound in the prefix parameter below implies all of the following for the classical Kolakoski word.

* Ordinary half-density, with discrepancy \(o(n/\sqrt{\log n})\) and a square-summable error on geometric scales.
* Every canonical word frequency in logarithmic average, with **simultaneous total variation convergence for subpolynomial word lengths** in that average.
* Retention of mass in the [fair length martingale](regularity.md), hence canonical almost sure digit balance.

The linear bound is an open condition. The score uses only the raw letters of one prefix. It does not require cuts, identification of actual addresses, comparisons with a different word, or auxiliary measurements on unused tiles.

## 1. The statistic and theorem

Write \(W=221121\ldots,\ q=3/2,\ m=D_N=2\cdot3^N\). In \(W[0:m)\), for every pair of distinct starts \(x,y\) with equal letters, use the pair only if \(x=0\), \(y=0\), or the preceding letters differ. Read their longest common prefix \(w\), stopping at the first mismatch or at the boundary. Count ordered pairs. Write \(l=|w|\) and \(H=H(w)\) for its trimmed derivative height to length at most one as in [the raw test](raw_matches.md). Put
\[
 \begin{aligned}
  j&=\min(H,N),\qquad f(z)=1+\lfloor\log_2^+ z\rfloor,\quad
                 \log_2^+ z=\max(0,\log_2 z),\\
  a_N(l,H)&=(9/2)^j\,2^{H-j},\\
  g_N(l,H)&=l\,3^j f(l/q^j),\\
  C_N&=\frac1{m^2}\sum_{\text{maximal matches}}(a_N(l,H)+g_N(l,H)).
 \end{aligned}                                                     \tag{1}
\]
The powers are chosen to estimate collisions at cuts and at physical sites, respectively. Multiplying the first sum by \(2^N\) makes both sums integral. No interpolation between observed heights is used.

**Theorem.** Assume \(C_N=O(N)\) as \(N\to\infty\). Let \(\Delta(n)\) count twos minus ones in \(W[0:n)\), and let \(T_l(n)\) be the total variation distance between the law of \(l\) letters at a uniform start in that prefix and the canonical \(l\)-letter law. Read through the end of the prefix. Then
\[
 \begin{split}
  &\sum_N\left(\max_{n\le D_N}|\Delta(n)|/D_N\right)^2<\infty,\qquad
                      \Delta(n)=o(n/\sqrt{\log n}),\\
  &\sum_{X^\alpha\le n\le X}\frac{T_l(n)^r}{n}
                       \le C_\alpha(1+\log l)
      \qquad(0<\alpha<1,\ X\ge2,\ l\ge1)
 \end{split}                                                       \tag{2}
\]
for some finite \(r>1\). In particular
\[
            \frac1{\log X}\sum_{n\le X}\frac{T_{l(n)}(n)}n\to0
                  \quad\text{whenever }l(n)=n^{o(1)}.              \tag{3}
\]
These conclusions hold for \(1W\) as well. For fixed words partial summation gives their canonical logarithmic frequencies. This leaves open ordinary convergence for longer words.

## 2. Charging branching tiles

Fix \(N\). At depth \(k\) use all complete \(k\)-tiles of the prefix. Write \(c_\theta,L_\theta\) for the count and length of an **oriented** type, \(M_\theta=L_\theta/q^k\). A branching type has seed 2. Define
\[
  A_k=\frac{(9/2)^k}{m^2}\sum_\theta c_\theta^2,\qquad
  G_k=\frac{3^k}{m^2}\sum_\theta c_\theta^2 L_\theta f(M_\theta).
\]
A superscript \(2\) in parentheses restricts the sum to branching types. The dependence on \(N\) is implicit. We will prove
\[
       \sum_{k=1}^{\lfloor N/8\rfloor}(A_k+G_k)\le C(C_N+1).        \tag{4}
\]

First take two different complete copies of one oriented branching \(k\)-type at their left endpoints. They determine an ordered pair on one diagonal, inside a unique maximal match \(w\). The two positions need not begin that match. For \(k\ge8\), this gives \(H(w)>k-8\). In fact the first eight integrations of seed 2 give at least 14 letters. The tile therefore contains at least 14 different \((k-8)\)-tiles. Any word of height at most \(k-8\) touches at most seven of these by [the endpoint estimate](word_entropy.md). In every case \(k\le H+7\).

Fix the maximal match of length \(l\) and height \(H\). At any \(k\), the matched first copies are disjoint inside \(w\), and the second positions are determined by the diagonal. At most \(7\cdot2^{(H-k)_+}\) such first copies are possible, since \(w\) touches at most seven \(H\)-tiles and each has at most two children at each step. Hence
\[
 \sum_{k\le\min(N,H+7)} (9/2)^k\,7\cdot2^{(H-k)_+}
                              \le C a_N(l,H).
\]
For \(G_k\), use disjointness to sum the lengths of the first copies to at most \(l\). Since \(L_\theta\le l\),
\[
             f(M_\theta)\le f(l/q^j)+1+(j-k)_+ .
\]
Sum \(3^k\) times this bound up to \(\min(N,H+7)\). The geometric sum, including the linear factor in \(j-k\), costs at most \(C\,3^j f(l/q^j)\). This proves the asserted bounds for all off-diagonal contributions.

For the diagonal contributions to \(A_k^{(2)}\), use at most \(m\) complete copies and restrict to \(k\le N/8\). The total is \(O(1)\). For \(G_k^{(2)}\) keep every \(k\le N\), use \(\sum_\theta c_\theta L_\theta\le m\), and \(f(M_\theta)\le1+k\) since \(L_\theta\le2^k\). The total is \(O(N)\). Thus
\[
       \sum_{k\le N/8} A_k^{(2)}+\sum_{k\le N}G_k^{(2)}
                                    \le C(C_N+N).                 \tag{5}
\]

## 3. Recovering both seeds

For \(A_k\) send every seed-1 visit to the next seed 2 in the top list. There are at most two terminal exceptions, and the distance is one or two. At distance \(i\) the entering phase of that seed 2 is obtained by reading \(i\) copies of 1, a permutation of the lists of \(k\) colors. Thus the vector of counts for seed 1 is bounded coordinatewise by two permuted copies of the vector for seed 2 plus an error of total mass at most two. Cauchy–Schwarz gives
\[
                    A_k\le 7A_k^{(2)}+12(9/2)^k/m^2 .
\]
This argument does not compare neighboring lengths.

For \(G_k\) first restrict to sites of the complete \(N\)-tiles. Write \(Q_k\) for the uniform law on the \(D_k=2\cdot3^k\) oriented addresses, each address including its offset. Let \(r_k\) be the density of the retained sites in this law with **original** divisor \(m\). Thus on each type \(r_k=D_k c_\theta^*/m\), with \(c_\theta^*\) the retained count. Its squared norm with weight \(f(M_k)\) is twice the retained \(G_k\). Projection between depths is conditional expectation, since the extra trits are independent uniform under \(Q\).

Starting at \(k\), use the first branching seed at some height \(h\in[k,N]\). A seed 1 at level \(i\) is exactly a singleton trit at level \(i\). For \(h>k\), the event of first success at \(h\) therefore has conditional \(Q\)-probability at most \(3^{-(h-k-1)}\) given the \(k\)-address. For \(h=k\) use one. The length of a containing tile cannot decrease, so \(f(M_k)\le(2+h-k)f(M_h)\). Project \(r_h\) restricted to first success back to depth \(k\). Conditional Cauchy–Schwarz bounds its norm in \(L^2(f(M_k)dQ_k)\) by
\[
              C\sqrt{(2+h-k)\,3^{-(h-k)}}\sqrt{G_h^{(2)}}.
\]
The coefficients are summable in \(h-k\). The triangle inequality in the address space and then in the square sum over \(k\) bounds the sum of squared norms by \(C\sum_{h\le N}G_h^{(2)}\). We can sharpen the diagonal error in (5) at this point. Split the input to this convolution into the square roots of the off-diagonal and diagonal terms, using \(\sqrt{x+y}\le\sqrt x+\sqrt y\). The off-diagonal part costs \(O(C_N)\) after squaring. Through \(h\le N/2\) the sum of diagonal terms is \(O(N3^{N/2}/m)\). Above that height the kernel uses only indices \(h-k\ge3N/8\) so its sum decays exponentially, more than absorbing the \(O(N)\) total diagonal bound.

If there is no success the enclosing \(N\)-tile has the same length as the \(k\)-tile and hence at most \(2^k\) sites. The number of complete \(N\)-tiles is \(O(m(3/4)^N+1)\), since an interval of \(t\) driver letters grows to at least \((4/3)^N(t-3)+3\) by the absence of triples. The originally omitted final incomplete tile has at most \(2^N\) sites. For these two exceptional sets combined, bound the squared weighted norm by the mass fraction times \(D_k(1+k)\), using the trivial density bound \(D_k\). This costs at most
\[
                 C(1+k)3^k(2^k(3/4)^N+2^N/m).
\]
The sum over \(k\le N/8\) decays exponentially, since \(6^{1/8}(3/4)<1\) and \(3^{1/8}(2/3)<1\). This proves (4).

It follows in particular that \(C_N\ge c N\) for all sufficiently large \(N\). Indeed \(2G_k\) bounds the squared norm of the density at a complete prefix, which is at least \((1-2^k/m)^2\) by Cauchy–Schwarz. This lower bound works on any smooth interval with its hierarchy, allowing two incomplete ends. Thus the proposed linear order is the smallest possible up to constants.

## 4. Passage to physical and cut laws

Assume now \(C_N=O(N)\) over all \(N\). Set \(b=\lfloor N/8\rfloor\). Choose \(k\) in \([b/4,b/2]\) with \(A_k+G_k=O(1)\), possible by (4) at large \(N\). Pair the two final orientations at this height, writing \(c\) for their combined count. At fair cuts let \(P\) denote the probability on keys of \(k\) bits, seed first, and \(M_i=L_i/q^i\) the normalized length given the initial \(i\) bits. Put \(dQ_i=M_i\,dP_i\). Define
\[
    a_k=3^k c/m,\qquad a_i=E_P[a_k\mid\mathcal F_i],\qquad
    B=m/q^k .
\]
Here \(a_k\) denotes a density on keys, distinct from the match weight \(a_N(l,H)\) in (1). If \(t\) is the number of complete \(k\)-tiles, write \(n_i=S^i(t)\), \(0\le i\le k\). Directly from the counts,
\[
 \begin{split}
  & E_P a_k^2\le 2 A_k,\qquad E_Q a_k^2 f(M_k)\le 2 G_k,\\
  & e_i=E_Q a_i=\frac{n_i}{B q^i},\qquad e_k=n_k/m=1-o(1).
 \end{split}                                                       \tag{6}
\]
In particular \(e_k^2\le 2G_k E_Q[1/f(M_k)]\). In the singular branch of [the regularity dichotomy](regularity.md), \(M_k\to\infty\) almost surely under \(Q\), making this impossible. Thus for some \(0<\epsilon\le1\),
\[
          \sup_i E_P M_i^{1+\epsilon}<\infty,\qquad
                       M_i\to M>0\quad P\text{-almost surely}.      \tag{7}
\]
The logarithmic factor in (1) provides this step. It could be replaced by any nondecreasing unbounded \(f\ge1\) with \(f(2x)\le f(x)+1\) and \(f(1)=1\).

We record why intermediate endpoints satisfy the uniform estimates required for growing words. For each prefix \(D_N\) the **whole** physical address density relative to \(Q_i\) on oriented addresses has bounded \(L^2\) norm simultaneously for \(i\le b/2\). Indeed at heights \(h\in[b/2,b]\) the sum of its squared norms is \(O(N)\) by (4) and the trivial incomplete-tile error \(D_h 2^h/m\) at each height. Choose one bounded norm and project down by conditional Jensen. Pairing orientations also decreases the norm.

For \(n_i\) in the selected list, \(n_i\ge n_k/2^k\). Take the least \(D_K\ge n_i\). Then \(K\ge N-k\log_3 2-O(1)\), hence \(\lfloor K/8\rfloor/2\ge i\) for all large \(N\), since \(k\le N/16\) and \(n_i\ge n_k/2^{k-i}\). More explicitly the stronger inequality
\(K\ge N-(k-i)\log_3 2-o(1)\) gives \(\lfloor K/8\rfloor\ge2i\) by integrality of \(K\) and \(N\ge16k\). Restricting to \(n_i\) increases densities by at most three. At a complete endpoint the density on trits is \(a_i/e_i\), constant on each offset of a paired key. Therefore
\[
                 \|a_i/e_i\|_{L^2(Q_i)}\le C
                                \quad(0\le i\le k).               \tag{8}
\]
Also \(e_0=E_P a_k\le\sqrt{2A_k}\) is bounded below. In fact \(Q_k(M_k>H)\le C H^{-\epsilon}\) by (7), and (6) bounds the contribution above \(H\) to \(e_k\) by \(C H^{-\epsilon/2}\). Below \(H\) the contribution is at most \(H e_0\). Choose a large fixed \(H\).

## 5. Frequencies

For the digit, the absolute mean digit sign \(U_i\) on the enclosing tile has \(\sum_i E_Q U_i^2<\infty\) by (7) and [the length theorem](regularity.md). For every \(b/4\le i\le b/2\), use the physical density bound for \(D_N\) above. A prefix of length at most \(D_N\) is a union of complete \(i\)-tiles up to one piece of length at most \(2^i\). Hence
\[
 \left(\max_{n\le D_N}|\Delta(n)|/D_N\right)^2
                \le C E_Q U_i^2+C\,4^i/D_N^2 .
\]
Average over the indicated \(i\). The resulting bound is \(o(1/N)\), and the sum over \(N\) is finite since each \(i\) is used at comparable \(N\) with total weight \(O(1)\). This proves the first line of (2).

For the word estimate use [the intermediate-endpoint proof](observed_words.md), equations (5)–(11), with height \(k\), cut divisor \(B\) in place of \(2^{N+1}\), and \(n_i\) in place of \(m_i\). To specify the substitution, the required ingredients are exactly the \(P\)-martingale \(a_i\) with bounded terminal \(L^2(P)\) from (6), \(e_0=t/B\) bounded above and below, (7), and the \(L^{3/2}(Q_i)\) bound implied by (8). They give \(e_i\) bounded above and below, the same dyadic interval estimates for partial lists, and
\[
       \sum_{i<k}\left(\max_{n\le n_i}
              \frac{n T_l(n)}{B q^i}\right)^r
                   \le C_r(1+\log l)\qquad
                   (r>(3-\epsilon)/\epsilon).
\]
The endpoint rounding error \(2^i/(B q^i)\) here still has bounded sum because its largest value is at most \(2^k/m\). The estimate controls the logarithmically weighted sum on \([n_0,n_{k-1}]\), using \(n_i/n_{i-1}\le2\). For \(N=\lceil\log_3 X\rceil+1\) the upper endpoint exceeds \(X\) for large \(X\). The lower one is \(O(m/q^k)\) and \(k\ge N/32-O(1)\). Thus this interval contains \([X^\lambda,X]\) for any fixed \(1-\log_3(q)/32<\lambda<1\) and sufficiently large \(X\). Finitely many repetitions at powers of \(X\) give (2). Projection of longer words, Hölder and partial summation give (3) just as in the cited proof. Prepending 1 changes the empirical distribution at any length by at most \(1/n\).

## 6. Calibrating the score on two independent canonical strings

For a mathematical comparison, take two independent samples of length \(m=D_N\) from the canonical stationary law \(\rho\). Compare starts in the first with starts in the second by the same rule (1), here allowing equal numerical indices in the two samples. Denote this score by \(C_N^{\rm ind}\). With \(I_h=E_P M_h\log M_h\) for the literal fair-seed martingale,
\[
              \boxed{\quad E C_N^{\rm ind}
              =\frac{5}{3\log 2}\sum_{h=1}^N I_h+O(N).\quad}       \tag{9}
\]
In fact the contribution of \(a_N\) alone equals \((7/18)N+O(1)\). In particular \(E C_N^{\rm ind}=O(N)\) is equivalent to [length regularity](regularity.md), since \(I_h\) is nonnegative and nondecreasing. In general
\[
                     E C_N^{\rm ind}/N^2\to 5J/(6\log 2).
\]
The independent comparison differs from the off-diagonal self-comparison even in its finite distribution. We use no independence hypothesis for \(W\).

### Exact masses away from the edges

At one pair of starts in independent bilateral rows, a nonempty maximal match \(v\) with a mismatch at each end has probability
\[
                 \sum_{a,b=1,2}\rho[avb]\rho[\bar a v\bar b],
                         \qquad \bar a=3-a.
\]
Both extensions at each end must be possible. By [the extension bijection](renyi.md), \(v\) descends by padded integrations from either the empty word or a singleton. Each step permutes the choices independently at the two ends and costs a factor \(1/9\) in the sum. At the empty word the sum is \(2(1/6)^2+2(1/3)^2=5/18\). At each singleton it is \(2(1/6)^2=1/18\), since exactly two of its three enclosing pairs have their opposite also legal. Thus at height \(h\ge1\) the total probability is exactly
\[
               \frac7{18}(2/9)^h .
\]
There are \(2^h\) empty-root words and \(2^{h+1}\) singleton-root words. The length distributions in these families are \(B_h,C_h^{\rm pad}\) of [the two length trees](renyi.md), with respective initial lengths 0 and 1. The two singletons at height zero contribute \(1/9\) in probability.

For \(1\le h\le N\) the expected \(a_N\) contribution is \(7/18\), and the expected \(g_N\) contribution is
\[
 \tfrac5{18} E[X_h f(X_h)]+\tfrac19 E[Y_h f(Y_h)],
       \qquad X_h=B_h/q^h,\quad Y_h=C_h^{\rm pad}/q^h.             \tag{10}
\]
Both calculations are for unrestricted space on the right. For \(h>N\) the first contribution decays geometrically with ratio \(4/9\). The second is \(O((1+h)3^{N-h})\), using \(f(l/q^N)=O(1+h)\) and the mean lengths \(4(q^h-1)\), \(5q^h-4\), obtained from the padded recursion. In particular the total second contribution beyond the cutoff is \(O(N)\).

### The logarithmic factor

For \(Z_h=X_h,Y_h\), respectively, write \(b=4,5\). Then
\[
                     E[Z_h f(Z_h)]=(b/\log2)I_h+O(1).
\]
Indeed \(zf(z)-(z\log z)/\log2=O(1+z)\) for all \(z>0\). Replacing \(Z_h\) by \(Z_h+4/q^h\) changes the expected \(z\log z\) by a bounded amount, by the mean value bound \(O((1+h)q^{-h})\) using \(q^{-h}\le Z_h\le C2^h\) for \(h\ge1\).

The shifted variable divided by \(b\) is a mixture of mean-one lengths. Each of the two newly added sites at time \(i\ge1\) has weight \(q^{-i}/b\). The singleton at time zero, if present, has weight \(1/b\). A site's length multiplier has the law of \(M_{h-i}\), using 1 for future births. This is [the finite-entropy mixture](mixture.md). The first two letters at time one from the empty word are individually fair. No independence of the sites is required. The Jensen loss for \(x\log x\) is at most the entropy of the weights, an absolute constant. Since the increments of \(I_h\) are bounded and the weights have finite mean time, the weighted average of the delayed entropies is \(I_h+O(1)\). Restoring the factor \(b\) proves the estimate. Inserting it into (10) gives \(5/(3\log2)\) as claimed.

### Edges of finite samples

For the interior calculation including both mismatches, a word of length \(l\) is counted at a fraction \((m-l-1)_+^2/m^2\) of the possible start pairs. At \(h\le N\), \(l\le C2^h\) by the padded recursion. The error from this fraction is \(O(N^2 2^N/m)\) in total. At \(h>N\) the bound by the unrestricted contribution suffices.

There are at most \(2m\) possible starting pairs against the left boundary, and by reversal the same estimate applies to right boundary endpoints. Reversal preserves heights and the canonical probabilities. In one such comparison the probability that the common word reaches height \(h\) is at most \(3^{-h}\). Condition on the first row and take its shortest prefix reaching that height. The second row must match that word, of mass at most \(3^{-h}\). If the available part is too short the event is impossible. Any word of height \(h\) touches at most seven \(h\)-tiles, so its length is at most \(7\cdot2^h\). Using these bounds for \(h\le N\) and \(h>N\) separately gives expected boundary cost after normalization \(O((q^N+N2^N)/m)\). In the latter range both tails use \(2/3<1\). This justifies (9) with the stated precision for the first contribution.

## 7. Counting maximal matches of the classical word

[The ordered counts](data/maximal.csv) retain both length and full derivative height, including heights above \(N\). The [summary](data/maximal_summary.csv) gives the two integer numerators in (1) and upward roundings with error less than \(10^{-12}\). Selected rows are rounded here.

| \(N\) | Sites | Ordered stretches | Longest | Greatest \(H\) | \(C_N\) | \(C_N/N\) |
|---:|---:|---:|---:|---:|---:|---:|
|2|18|88|6|2|3.117284|1.558642|
|4|162|5992|27|5|10.941806|2.735451|
|6|1458|472872|92|7|19.184746|3.197458|
|8|13122|38281240|507|12|30.029995|3.753749|
|10|118098|3099875578|2121|15|38.337742|3.833774|
|12|1062882|251049894040|4602|17|48.241335|4.020111|
|14|9565938|20334885173974|9511|19|57.976138|4.141153|

[The counter](raw_pairs.cpp) orders the complete suffixes. The common length of any two is the minimum of the adjacent common lengths between their ranks. Assign it to the **rightmost** edge attaining that minimum. A monotone stack gives the left and right rank intervals whose crossing pairs are assigned to that edge. Their product counts unordered pairs. Subtract the two products for equal preceding letters, retaining pairs against the left boundary, then double the result. All the pairs have the same common word. Following the two ends through parent coordinates computes its height. This also handles overlaps, ties in the suffix tree and hits at the final letter.

[The checker](verify_maximal.py) counts left- and right-extensions of every repeated word independently through \(N=9\), and walks every diagonal literally through \(N=6\). At all 14 levels the sum of the lengths equals the number of off-diagonal equal-letter pairs. Subtracting the number of off-diagonal equal-bigram pairs from that same count gives the number of stretches. The slowly increasing last column neither bounds the statistic uniformly nor excludes a larger eventual order.
