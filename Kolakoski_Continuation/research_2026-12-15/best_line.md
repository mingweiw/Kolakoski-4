# No bounded balance, even with a different slope at each length

16 December 2026 · Proposed proof for review

Let \(V=W=221121\ldots\) or \(V=K=1W\). Put \(S_V(n)=\sum_{0\le i<n}V_i\), \(q=3/2\), and define
\[
 \begin{aligned}
 R_N(r)&=\max_{0\le i\le j\le N}
       |S_V(j)-S_V(i)-r(j-i)|,\qquad R_N^*=\inf_{r\in\mathbb R}R_N(r),\\
 B_N&=\max\left\{\left|\#_2 u-\#_2 v\right|:
             u,v\text{ factors of } V[0:N],\ |u|=|v|\right\}.
 \end{aligned}
\]
The best maximum error in approximating the prefix **count of twos** by an arbitrary affine function on \(0,\ldots,N\) is \(R_N^*/2\). Indeed take its slope to be \(r-1\) and center the residual range. All logarithms without subscripts are natural.

**Theorem.** For both words,
\[
 \boxed{\qquad
   \liminf_{N\to\infty} \frac{R_N^*}{\log\log\log N}>0.31111075,\qquad
                   R_N^*\le B_N\le 2R_N^* .
       \qquad}                                                     \tag{1}
\]
In particular **neither word is finitely balanced**. The number of different counts of twos among the length-\(l\) factors, maximized over \(l\le N\) in the prefix, is \(B_N+1\). A sliding window changes the count by at most one at a step.

For a fixed slope the results are stronger. At \(r=q\), the [discrepancy theorem](unbounded.md) gives \(\liminf R_N(q)/\log\log N>0.31111075\). At every fixed \(r\ne q\),
\[
                        R_N(r)\gg_r(\log N)^{0.5849587}.            \tag{2}
\]
These lower bounds allow the ordinary frequency of twos to be \(1/2\). They do not prove or disprove that limit.

The proof splits according to the existence of a finite substitution following the runs. Without such a substitution we prove a quantitative bound on how late complementary pairs may first appear. With such a substitution, a repeated state supplies many independent choices of a starting position. Their total range forces a logarithmic bound unless the slope is a Pisot number. A small exact calculation excludes those numbers in the required interval.

## 1. Balance and the best line

Write \(U_l,L_l\) for the largest and smallest sums of \(l\) consecutive digits in the prefix. Then \(B_N=\max_{1\le l\le N}(U_l-L_l)\) and
\[
              R_N^*=\max_{1\le s,t\le N}\frac{tU_s-sL_t}{s+t}.
\]
Indeed \(R_N(r)\le A\) exactly when the intervals \([(U_l-A)/l,(L_l+A)/l]\) all contain \(r\). This proves the formula, attainment and the second inequality in (1). To prove \(R_N^*\le B_N\) use the subtractive Euclidean algorithm. For \(s>t\),
\[
             tU_s-sL_t\le t B_N+tU_{s-t}-(s-t)L_t .
\]
For \(t>s\) split the minimum at length \(s\) instead. At equality use \(s(U_s-L_s)\le sB_N\). Induction gives the upper bound \((s+t-\gcd(s,t))B_N\) for the numerator.

It suffices to work with \(W\). All interval deviations in its first \(N-1\) digits also occur in the first \(N\) digits of \(K\), at every slope. Below \(S=S_W\) and \(c(p)=2-(p\bmod 2)\). Run integration maps \([i,j)\) to \([S(i),S(j))\), with first color \(c(i)\).

## 2. A finite horizon for finding complementary pairs

Say a substitution follows the runs if the state word is fixed under it, and a state at \(p\) codes to \(a=W_p\) and is replaced by the \(a\) successive states starting at \(S(p)\). This is the [compatibility condition](finite_keys.md). Here no equivalence with arbitrary morphicity is needed.

Let \(d\) be the [smooth complexity parameter](complexity.md), so the full language has exponent \(1+d\). For every fixed \(u>d\) there is \(C_u<\infty\) with this property.

**Finite horizon lemma.** If no finite substitution follows the runs, then for every \(m\ge 2\) the first \(\lceil\exp(C_u m^u)\rceil\) digits of \(W\) contain

* two identical length-\(m\) words at an odd displacement, and
* a pair of complementary words of length at least \(m\).

The use of \(d\), in place of \(1+d\), matters for (2).

**Proof.** Integrate a seed 2 through a list of colors until its length first reaches \(m\). Let \(D_m\) be the number of possible stopped lists, keeping the full final color. All stops occur by a common \(H=O(1+\log m)\), by the geometric lower bound for a seed 2 in [§2 of the complexity proof](complexity.md). With fair independent colors write \(L_j\) for its length after \(j\) integrations. The internal vertices of this binary tree are precisely the lists with \(L_j<m\), since lengths never decrease. Consequently
\[
 D_m=1+\sum_{j\ge0}2^j\Pr(L_j<m)
        \le 1+m^u\sum_{j\ge0}2^j E L_j^{-u}=O_u(m^u).
\]
The final series converges by \(\Psi(-u)<-\log 2\). This only counts potential color lists. There is no assumption on their probabilities in \(W\).

Label every position by its triple of raw digits and its first \(H\) entering colors
\[
            W[p:p+3],\qquad c(p),c(S(p)),\ldots,c(S^{H-1}(p)).
\]
Given any initial string of colors here, the corresponding string at \(p+1\) is determined by reading \(W_p\) through the decoders. This is a permutation, one color at a time, because the change to the next color depends on the length of the row already obtained. Thus each label admits at most two successor labels, the only new raw digit being \(W_{p+3}\).

Choose \(J=18D_m+2\). Suppose every occurrence of a length-\(m\) word wholly in the first
\[
                         N_0=2^H(2^J+3)+m
\]
digits has the same parity as all its other occurrences there. Consider positions \(p<S^J(1)\le2^J\). A triple contains a 2. Take its first 2, at \(p+e\) with \(e\in\{0,1,2\}\), and record its stopped list along with the original triple. This record determines the entire label at \(p\) **and** the next color \(c(S^H(p))\). Indeed invert the updates through the \(e\) preceding digits to recover the colors at \(p\) up to the stop. The expanded triple then has length at least \(m\), so its first \(m\) digits determine its starting parity by hypothesis. This gives the next color, and one can repeat through height \(H\). Every triple and its expansions used here are inside the stated prefix because \(S^j(p+3)\le2^H(2^J+3)\) for \(j\le H\). The same argument at the full height shows that the label alone determines the next color on these positions.

There are at most \(6D_m\) labels and at most \(12D_m\) adjacent pairs. Each label determines the labels of its \(W_p\) children. Their raw triples fit in the expansion of the parent triple, whose length is at least \(W_p+2\). The colors at the first child are the shifted list using the extra color, and at a second child use one update.

Take the nested sets of labels and of adjacent pairs at positions in the initial segments of lengths \(S^j(1)\) for \(0\le j\le J\), counting pairs fully in the segment. Some step adds neither a label nor a pair. The substitution seen on this step therefore preserves its entire set of labels and pairs, including all joins of adjacent images. Start at the label of 0 and iterate. Its image begins in itself and has length two. In the limit the first colors alternate across all adjacent pairs, beginning in 2, since this holds for every observed pair. A label with digit \(a\) and first color \(b\) emits exactly \(a\) copies of digit \(b\). The coded limit therefore has itself as run lengths and starts with 2, hence is \(W\). This gives a finite substitution following the runs.

The contrapositive supplies an odd-displacement pair within \(N_0\). Integrating its two occurrences gives complementary words of equal length at least \(m\), contained within \(2N_0\). This proves the lemma.

In this case, for all large \(N\) and simultaneously for all real \(r\),
\[
              R_N(r)\ \ge\ c_u |r-q|(\log N)^{1/u}.                 \tag{3}
\]
Take \(m\) a sufficiently small constant times \((\log N)^{1/u}\), rounded down. The means of the two complementary words add to 3, so one has distance at least \(|r-q|\) from \(r\).

For the numerical choice \(u=1.70952231\) it suffices to use the small [height-12 interval bound](data/bound12.csv) with \(Q=240\) in (9)–(11) of [the complexity proof](complexity.md). The inequality in (11) is strict, and \(1/u>0.5849587\). This gives (2) in this case.

If \(R_N^*=O(\log\log\log N)\) along any sequence, take a minimizing \(r_N\) and put \(n=\lfloor(\log N)^{1/2}\rfloor\). By (3), \(n|r_N-q|=o(1)\). Hence
\[
 R_N^*\ge R_n(q)-o(1),\qquad \log\log n=\log\log\log N+O(1).
\]
The [lower bound at \(q\)](unbounded.md) gives (1).

## 3. Branching in a finite substitution

Suppose there is a finite substitution \(\theta\) following the runs. In this case we prove
\[
                              R_N^*\gg\log N .                     \tag{4}
\]
Only states in the fixed word will be used. Some state \(x\) occurs twice in \(\theta^p x\) for some \(p>0\). Indeed the total number of walks of length \(j\) from the initial state, counting one edge per occurrence in an image, is \(S^j(1)\), which grows exponentially. For instance \(S(n)\ge4n/3\) by the two initial twos and the absence of triples. If each strongly connected component were a simple cycle or an isolated vertex without a loop, walks would grow at most polynomially by specifying the transitions between components and times spent in them. In any other component two distinct internal outgoing edges at one vertex give two closed walks there with different first edges. Take the walks in either order to obtain the same length \(p\).

Fix the two copies of \(x\). Let \(U\) be the block in \(\theta^p x\) from the first chosen copy through just before the second. Set \(a_j=|\theta^j U|\). The sum of the digits of \(\theta^j U\) equals \(a_{j+1}\). Also \(a_{jp}\ge 2^j\).

If \(x\) occurs at position \(P\), then \(\theta^{kp+t}x\) lies inside the prefix whenever \((P+1)2^{kp+t}\le N\). Choose \(k\asymp\log N\) making this true for \(0\le t<p\). Inside this block choose either copy of \(x\) at each descent by \(p\) levels, ending at the beginning of an image \(\theta^t x\). The two choices with \(ip+t\) steps of expansion still to apply have prefix deviations differing by
\[
                       a_{ip+t+1}-r a_{ip+t}.
\]
This contribution is independent of all other choices. Indeed at each descent one adds the expanded prefix up to the chosen copy, then enters the same state \(x\). Thus the range of prefix deviations at these starts is the sum of the absolute differences for \(i=0,\ldots,k-1\). Summing over \(t\) gives
\[
                      \sum_{j<kp}|a_{j+1}-r a_j|\le p R_N(r).       \tag{5}
\]

Suppose (4) fails along a sequence with \(R_N(r_N)=o(\log N)\). Then \(r_N-S(N)/N\to0\). After passing to a subsequence we have
\[
             r_N\longrightarrow r\in[1199/800,1201/800]
\]
by the [height-12 stack bound](stack_bound.md) with \(Q=400\).

The lengths \(a_j\) satisfy a monic integer recurrence by the incidence matrix of \(\theta\). Take their minimal monic recurrence over the rationals, of degree \(b\). Its polynomial divides the characteristic polynomial, hence has algebraic integer roots, closed under conjugation. Let \(A\) be the companion matrix advancing the column \(v=(a_0,\ldots,a_{b-1})^\top\). This column is cyclic. Otherwise the first \(b\) iterates are dependent over the rationals, and applying all further powers and taking first coordinates gives a shorter recurrence. At least one eigenvalue has modulus greater than 1 by the exponential lower bound.

From (5) some \(b\) consecutive errors all tend to zero along the subsequence, by averaging over disjoint groups of \(b\). If their first index is \(j\), then \(A^j(A-r_N I)v\to0\). For any eigenvalue \(\lambda\) of modulus at least 1 choose a nonzero left eigenvector \(l\). Cyclicity gives \(lv\ne0\), so
\[
                  |\lambda|^j |\lambda-r_N|\,|lv|\longrightarrow0 .
\]
It follows that **every** such eigenvalue equals \(r\). In particular \(r\) is a Pisot number, a real algebraic integer greater than one with all its other conjugates strictly inside the unit disk. Section 4 excludes it. This proves (4), and finishes (1) and (2) in the remaining case.

## 4. A small Pisot exclusion with integer coefficients

Suppose \(r\) in the above closed interval is Pisot. Let \(P\) be its monic minimal polynomial of degree \(b\). Its nonzero constant coefficient has magnitude at most \(r<2\), hence equals \(\pm1\). It is not reciprocal up to sign. Otherwise roots pair with their inverses and there can be only one pair, since there are no unit-circle roots. But \(2<r+1/r<3\) cannot be an integer. Put
\[
 x=1/r,\quad f(z)=\frac{P(0)P(z)}{z^bP(1/z)}=\sum_{j\ge0}u_j z^j,\qquad
 F(z)=\frac{x-z}{1-xz}f(z).
\]
The Taylor coefficients of \(f\) are integers and \(u_0=1\). Its only pole in the unit disk is at \(x\), and it has modulus one on the circle. Thus \(F\) is analytic on the closed disk with modulus at most one.

For a list \(u_0,\ldots,u_k\), let \(A,B\) be lower triangular Toeplitz matrices of size \(k+1\) with first columns
\[
               A_j=xu_j-u_{j-1},\quad B_j=[z^j](1-xz),
                      \qquad u_{-1}=0 .
\]
Then \(BB^\top-AA^\top\) must be positive semidefinite. Indeed multiplication by \(F\) followed by truncation is a contraction on coefficient vectors by Parseval, and has matrix \(B^{-1}A\). In particular the determinant must be nonnegative. At \(k=1\), \(u_1=0\) gives \(F'(0)=-(1-x^2)\). Equality in Schwarz's lemma after sending \(F(0)=x\) to zero would force \(F(z)=(x-z)/(1-xz)\), contradicting the pole of \(f\).

The other tests require only the following table.

| Coefficients so far | Possible next integer | Test just below | Test just above |
|---|---|---:|---:|
| 1 | 1 | 0 | 2 |
| 1,1 | 1 or 2 | 0 | 3 |
| 1,1,1 | 2 | 1 | 3 |
| 1,1,2 | none | 2 | 3 |
| 1,1,1,2 | 3 | 2 | 4 |
| 1,1,1,2,3 | none | 4 | 5 |

Here is a reproducible sign certificate for the table. Substitute \(x=(800+800s)/(1201+1199s)\) for \(0\le s\le\infty\), and multiply **both** matrices by \(1201+1199s\). Write \(D(t)\) for the resulting determinant at next coefficient \(t\). Its degree in \(t\) is at most two since only the final row and column of the symmetric matrix involve \(t\), with the only square at the corner. The following are coefficientwise statements in \(s\), including degrees zero and \(2(k+1)\).

* \(D(0)-2D(1)+D(2)\) is strictly negative in every row.
* At the two outside tests all coefficients are strictly negative, except \(D(0)=0\) in the first row.
* For every integer in the second column all coefficients are strictly positive.

Thus strict concavity excludes all more distant integers whenever the second column is nonempty. In an empty row the two negative tests alone would not suffice. For those rows the additional inequalities \(D(t)-D(t-1)>0\) at the lower test and \(D(t)-D(t+1)>0\) at the upper test hold coefficientwise. This proves the table, which has no infinite path.

[verify_line.py](verify_line.py) checks the signs by expanding determinants of size at most six using integer polynomial arithmetic. It also checks the numerical choice of \(u\) by rational series bounds, the finite balance formula, the local child windows and the branching identity on a test substitution. The only word enumerations needed for (1)–(2) are completely replayed by the first two commands below.

~~~sh
python3 -B verify_bound.py --stack 12
python3 -B verify_bound.py 12
python3 -B verify_line.py --extended
~~~

## 5. A tradeoff with the complexity of the actual sequence

In the finite horizon lemma one can keep only the stops that actually occur. Let \(D_m^W\) denote their number. In the case of no compatible finite substitution, the first occurrence of a complementary pair of length \(m\), measured by the prefix length \(T(m)\) containing both, satisfies
\[
 \log T(m)\ \ll\ \log m +D_m^W
        \ \ll\ (1+\log m)\big(1+P_W(4m)/m\big),                    \tag{6}
\]
where \(P_W(l)\) counts factors anywhere in \(W\).

The first bound follows by using \(J=18D_m^W+2\) in §2. For the second, classify the actual stops by height \(j\le H=O(1+\log m)\). All their widths are in \([m,2m)\). At a **fixed** height select one occurrence of each stopped key. The corresponding tiles are disjoint. At most four start before \(4m\). Each remaining one supplies at least \(2m\) windows of length \(4m\) by varying its offset. By [bounded reconstruction at one height](classical_complexity.md), §5, each raw window can represent only boundedly many such pairs of key and offset. This bounds the number of stops at that height by \(O(1+P_W(4m)/m)\), giving (6).

One can also replace \(d\) in (3) by the [actual exponent parameter](classical_complexity.md) \(d_W\). Indeed at \(u>d_W\) the sum over occurring seed-2 keys of \(L(v)^{-u}\), taken over **all** heights, converges since \(b(-u)<0\). There are at most \(O_u(m^u)\) allowed vertices with length below \(m\), hence at most twice as many possible next vertices. This proves the claim even at \(d_W=0\) with arbitrary \(u>0\).

For example, suppose \(P_W(n)=O(n(1+\log n)^a)\) for some \(a\ge0\). Then
\[
 \liminf_N\frac{R_N^*}{\log\log N}>\frac{0.31111075}{1+a}.
\]
In the finite case this follows from (4). In the other case take \(m=\lfloor\exp(c(\log N)^{1/(1+a)})\rfloor\) with \(c>0\) sufficiently small. By (6) the prefix contains a complementary pair of that length. On any subsequence where \(R_N^*=O(\log\log N)\), the minimizing slope has \(|r_N-q|\le R_N^*/m\). Restrict to the first \(\lfloor\sqrt m\rfloor\) sites as in §2, and use the range estimate there. With the complexity bound on just one unbounded subsequence the same proof gives the **limsup** version. For that variant take \(m=\lfloor n/4\rfloor\) there and choose \(\log N\) a sufficiently large constant times \((\log m)^{1+a}\).

## 6. Two further constraints

The [nested copies argument](nested_returns.md) obtains the sum bound in (5) for many distances in a finite prefix, even without a substitution. The cost includes a factor depending on the size of the word needed to force the next orientation.

The [algebraic obstruction](reciprocal.md) shows that a best error of order \(o(\log\log N/\log\log\log N)\) along a subsequence would force a sequence of reciprocal algebraic units rapidly approaching \(3/2\). The required approximation also constrains all the other conjugates. Excluding it remains open.
