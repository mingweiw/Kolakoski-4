# Three square sums for the same parity lists

17 December 2026 · Proposed proof for review with finite checks

For \(W=221121\ldots\) write \(S(t)=\sum_{i<t}W_i\). The list \(v_h(i)\) records the parities of \(i,S(i),\ldots,S^{h-1}(i)\), written as colors 2 for even and 1 for odd. Use the empty list at height zero. For each digit \(a\) and list \(v\), count
\[
 c_{a,v}=\#\{i<t: W_i=a,\ v_h(i)=v\},\qquad
 A_{a,v}=\#\{i<t: W_i=W_{i+1}=a,\ v_h(i)=v\}.
\]
The next digit can lie past the end. Define
\[
 \begin{aligned}
 P_h(t)&=\sum_{a,v}\big(c_{a,v}-t/2^{h+1}\big)^2,\\
 D_h(t)&=\sum_v(c_{2,v}-c_{1,v})^2,\\
 G_h(t)&=\sum_{a,v}(3A_{a,v}-c_{a,v})^2.
 \end{aligned}                                                     \tag{1}
\]
The three questions are how evenly the keys occur, how the two digits compare at the **same parity list**, and whether the next letter equals the current one a third of the time within each key. In this note \(D_h\) denotes a score. The [orientation test](orientation.md) groups by positions in ancestral runs instead.

**Theorem.** Fix \(1\le s\le2\). The following three estimates, each uniform over all \(h\ge0,t\ge1\), are equivalent.
\[
                 P_h(t)=O(t^s),\quad
                 D_h(t)=O(t^s),\quad
                 G_h(t)=O(t^s).
\]
Thus a linear bound on just the last score would give a square-root bound for the digit discrepancy, all ordinary canonical word frequencies, and convergence in total variation of the consecutive word distributions through lengths \(t^\alpha\) for every fixed \(\alpha<\log(3/2)/\log3\). More generally, with \(a=2-s>0\) the word exponent of the [threshold theorem](sharp_windows.md) would satisfy
\[
      \beta\ \ge\ \frac{a\chi}{\log2+a\log(3/2)+J},
      \qquad \chi=\log(3/2)+J.                                    \tag{2}
\]
No subquadratic bound is established. The range \(s\ge1\) is natural because even the sum \(P_h(t)\) is at least \(t-t^2/2^{h+1}\).

## 1. What one expansion does

Take \(m=h+1\). A phase at height \(m\) is a pair \(k=(a,v)\) consisting of the first color and the height-\(h\) suffix. Write \(x_k,y_k\) for the counts at the **driver** length \(t\) with phase \(k\) and digit 2, 1 respectively. Set \(z=x+y\). Use the permutation \(B\) sending \((a,v)\) to \((a,T_a v)\), where \(T_a\) advances the suffix by reading \(a\). Let \(R\) switch the first color. Permutations act on vectors by pushforward.

In the **output** of length \(T=S(t)\) a run of color \(a\) contributes one count at \(k\). A double contributes another at \(Bk\). Its first digit is the only one followed by the same digit. Consequently the vectors in (1), now at \(h,T\), are
\[
                     c=x+y+Bx,\qquad A=x .                       \tag{3}
\]
Write \(u=v_m(0)\), \(w=v_m(t)\). The flow of phases has outgoing vector \(z\) and incoming vector \(RB(Bx+y)\). Indeed the first color is switched after advancing the suffix once or twice. Thus
\[
 z-RB(Bx+y)=\mathbf e_u-\mathbf e_w,\qquad
 \delta=z_u-z_w-\mathbf1_{\{u\ne w\}}
       =\langle y,x-Bx\rangle.                                   \tag{4}
\]
The second equality follows by taking the difference of squared norms of the two vectors on the left. In particular \(|\delta|\le t\). The entire boundary correction can have either sign.

Set \(D=D_m(t)\), \(G=G_h(T)\), \(V=\|x-Bx\|_2^2\). The two comparisons are related by
\[
 \begin{aligned}
     \|Bx-y\|_2^2 &= D+2\delta,\\
     G=\|x-y+x-Bx\|_2^2 &= D+2V-2\delta,\\
                     V&\le 4D+4\delta .
 \end{aligned}                                                     \tag{5}
\]
Use \(\langle x,x-Bx\rangle=V/2\) and, in the last step, \(V\le2\|x-y\|_2^2+2\|y-Bx\|_2^2\). In particular
\[
                     D-2\delta\le G\le9D+6\delta.                 \tag{6}
\]
On a closed path the two scores differ by exactly \(2V\). At \(m=2,t=6\) in \(W\) one has \(D=2,\delta=2,V=10\). Dropping \(\delta\) in the last line of (5) would give the false bound \(10\le8\). At \(m=2,t=13\) one has \(\delta=-1\).

## 2. The estimate uniform in height

Let \(M=2^m\), \(\mu=T/(3M)\). In the norm notation below, a scalar subtracted from a vector denotes a constant vector. For each triple \(x_k,y_k,(Bx)_k\), three times its sum of squares equals the square of its sum plus the three squared pair differences. Subtract \(\mu\) from all entries and sum. This gives
\[
 \begin{aligned}
 3P_m(t)&\le3\big(2\|x-\mu\|_2^2+\|y-\mu\|_2^2\big)\\
        &=P_h(T)+2D+V+2\delta\\
        &\le P_h(T)+6D+6\delta,\\
 3P_m(t)&\le P_h(T)+2G+6\delta .                                  \tag{7}
 \end{aligned}
\]
The first line uses optimal centering. For the last line substitute \(V=(G-D)/2+\delta\) and use (6). In the other direction,
\[
                 D_m(t)\le 2P_m(t),\qquad
                 G_h(T)\le 10 P_m(t) .                            \tag{8}
\]
Indeed \((2I-B)x-y\) kills the common center, with norm at most three times the norm of the centered \(x\) plus the norm of the centered \(y\). For a prefix ending between two successive complete cuts the norm \(\sqrt{G_h}\) changes by at most 2 from the earlier cut. This also covers the first digit.

At height zero \(2P_0(t)=D_0(t)=\Delta(t)^2\), with \(\Delta\) the excess of twos over ones. The difference \(A_2-A_1\) at this height differs from \(\Delta\) by at most one, since the numbers of changes \(12,21\) differ by at most one. Thus \(P_0(t)\le G_0(t)/2+9/4\).

For an explicit bound take all points \(0\le j\le H,\ 1\le t\le S^{H-j}(X)\). This finite region contains the point \((j-1,S(t))\) whenever \(j\ge1\). For one chosen score \(D\) or \(G\) let \(b\) be its largest ratio to \((t+1)^s\) here. Let \(p\) be the corresponding maximum for \(P\). No triple of equal letters occurs, so \(S(t)+1\le(5/3)(t+1)\). At positive heights (7) bounds the ratio for \(P\) by
\[
 \frac{(5/3)^s p+6b+6}{3}
 \quad\text{for }D,\qquad
 \frac{(5/3)^s p+2(5/3)^s b+6}{3}
 \quad\text{for }G .
\]
At zero use the preceding paragraph. Since \((5/3)^s\le25/9\), both give
\[
                        p\le\frac{6b+6}{3-(5/3)^s}.
\]
Send \(H,X\) to infinity. This and (8) prove the equivalence. The constants are independent of the size of the phase graph.

## 3. Consequences for consecutive words

Use \(q=3/2\). The estimate for \(P_0\) gives \(\Delta(t)=O(t^{1-a/2})\). Therefore \(S^h(t)=t q^h(1+O(t^{-a/2}))\) uniformly in \(h\), by multiplying the successive ratios \(S(u)/(qu)=1+O(u^{-a/2})\). The \(u\)'s grow at least geometrically for large \(t\). At a physical prefix length \(n\) take \(h=\lfloor d\log n\rfloor\) with
\[
                 0<d<\frac{a}{\log2+a\log q+J}.
\]
Take \(t\) nearest \(n/q^h\). The prefix length \(S^h(t)\) is \(n(1+o(1))\). The density \(f\) of its top keys relative to fair keys has
\[
       E_{\rm fair}(f-1)^2=2^{h+1}P_h(t)/t^2
                          =O(2^h t^{-a}).
\]
At a physical site the reference probability of a key is tilted by \(L_h/q^h\), where \(L_h\) is its tile length. Within each key the offsets are uniform in both distributions. For every \(\epsilon>0\) the reference mass of keys with \(L_h/q^h>\exp((J+\epsilon)h)\) tends to zero by [the length law](fair_speed.md). On the remaining keys the mean square error after tilting tends to zero for sufficiently small \(\epsilon\), by the strict bound on \(d\). Normalization by \(S^h(t)/(tq^h)\) changes the error by \(o(1)\) in mean absolute value. The **missing** mass on the discarded keys is at most their reference mass. Summing the negative part thus gives total variation tending to zero for the full addresses.

A window of length \(n^\alpha\) fits to the right of the mark inside this tile with probability tending to one whenever \(\alpha<d\chi\), by the same length law and uniform offset. Use an address coupling and then let \(d\) increase to its endpoint. This proves (2), including fixed words. Adding the initial 1 has no effect on these limits. For \(s=1\), \(\chi/(\log3+J)\ge\log q/\log3\).

## 4. Two finite observations

In the [dyadic counts](data/plain_clocks.csv) take \(t=2^N\) and heights \(1,\ldots,N-4\). The last column below is the maximum of \(D_h(t)/t\) over just those heights.

| \(N\) | \(D_{N-4}(t)\) | Height of maximum | Maximum ratio |
|---:|---:|---:|---:|
| 30 | 1,073,091,238 | 16 | 1.013004340 |
| 31 | 2,146,697,740 | 14 | 1.036205926 |
| 32 | 4,293,648,120 | 7 | 1.061908812 |
| 33 | 8,588,972,832 | 15 | 1.013811380 |
| 34 | 17,180,149,052 | 16 | 1.016817982 |
| 35 | 34,360,831,976 | 16 | 1.019408743 |

The [joint table](data/skew_balance.csv) gives \(P,D,V,G\) and the actual endpoint correction for all 496 entries. Its height column is \(m\). The last score is \(G_{m-1}(S(2^N))\). In particular at \(N=35,m=31\) the terms in (5) give
\[
  G_{30}(51\,539\,616\,594)=34\,360\,831\,976
     +2\cdot34\,359\,954\,438-14=103\,080\,740\,838.
\]
This is about \(2.00002925\) per site. The column called loss in the [original phase calculation](data/dyadic.csv) already gives \(V\) exactly, since \(2x+y-c=x-Bx\). The verifier also recovers it from the child square in (7), without centering, and directly counts repeats in the digits at the small powers of two.

There is a related **length-weighted** observation available from the [forward stopping counts](stopping_counts.md). In each \(C_h\) word class take the counts \(a,b\) of the two continuations to \(V_{h+1}\), with \(a\) for equal top letters. At complete shifted tiles each top key supplies its score once per shifted offset. The actual counts include the clipped ends. Summing \((2a-b)^2\) is particularly simple. If \(Q_0,Q_1,Q_2\) are the three columns of pair counts by kind, the answer is
\[
          \sum(2a-b)^2=6Q_0+3Q_1-2Q_2.
\]
At depth 28 this is \(91\,507\,894\,343\,542\), about 2.000016 times the number of sites. This statistic differs from \(G_h\) in (1) because of the offsets. The [verifier](verify_skew.py) checks (3)–(8) with literal prefixes, recomputes the dyadic entries and evaluates the weighted sums. None of these finite observations proves the uniform estimate.
