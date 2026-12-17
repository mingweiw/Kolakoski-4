# A logarithmic lower bound on the scale of repeated-cut errors

16 December 2026 · Proposed proof for review

For either \(V=W=221121\ldots\) or \(V=K=122112\ldots\) set
\[
 S(n)=\sum_{i<n}V_i,\qquad
 R_{t,N}(\Lambda)=\max_{0\le x\le y\le N}
     |S^t(y)-S^t(x)-\Lambda(y-x)|.
\]
Superscripts denote iteration. Take \(t\ge1\) fixed and a reduced rational \(\Lambda=a/b>1\), with \(b>1\). All logs without a subscript are natural.

**Theorem.** If \(b>2^{\lfloor t/2\rfloor}\) or \(b\) is odd, then
\[
              \liminf_{N\to\infty}
                 \frac{R_{t,N}(\Lambda)}{\log\log N}>0 .             \tag{1}
\]
In particular this holds for \(\Lambda=(3/2)^t\) at **every** fixed height. It holds also for the maximum absolute prefix error, with half the lower bound. Thus cancellation of one-step errors between successive levels has a quantitative limitation. Relative errors may still tend to zero.

Here are explicit constants. Write
\[
 \begin{split}
 v&=\log_2 b,\quad w=\log b/\log\Lambda,\quad
 I=(1+w)\log(1+w)-w\log w,\\
 J&=\sum_{j=0}^{t-1}(13/11)^j,\qquad
 U=5\max(1,1/(\Lambda-1)).
 \end{split}
\]
The liminf in (1) is at least
\[
 \boxed{\quad \frac{v-\lfloor t/2\rfloor}{(b+UJ)I},\qquad
             \frac{v}{bJI}\quad\text{if }b\text{ is odd} .\quad}     \tag{2}
\]
Use either applicable estimate. These constants only need elementary run bounds. A separately certified interval bound \(l n-O(1)\le\sum V_i\le u n+O(1)\) on every length-\(n\) interval allows \(u/l\) in place of \(13/11\). For \(t=1\) at \(3/2\) the [direct argument](unbounded.md) is stronger.

The [limiting argument](periodic_balance.md) also restricts individual slopes of a putative bounded-error profile and rules out all denominators having an odd prime divisor. The following finite argument obtains a rate in the cases stated in (1). It uses neither a differentiability theorem nor an invariant probability.

## 1. Detecting a starting color from an earlier row

Work with \(W\). For cuts write
\[
 D(p)=2S(p)-3p,\qquad E(p)=bS^t(p)-ap,\qquad C=R_{t,N}(\Lambda).
\]
For an interval \(I\) let \(O_D(I),O_E(I)\) be the ranges on the integer cuts including both endpoints. Thus \(O_E([0,N))=bC\), an integer. Let \(D(I)\) mean the signed increment. Use \(I_i\) for the image of the interval under \(S^i\) on endpoints. Since \(S\) commutes with its iterate,
\[
  D(S^t(p))=\Lambda D(p)+(2E(S(p))-3E(p))/b .
\]
By subtraction,
\[
           |D(I_t)-\Lambda D(I)|\le 5C                             \tag{3}
\]
whenever the endpoints of \(I,I_1\) are at most \(N\). This holds on every subinterval too.

Fix \(T=\lceil 2^{t+1}+UC\rceil\). Call a word large if its internal \(D\)-range exceeds \(T\). There are two useful observations.

* If \(I\) is large, then \(I_t\) is large by (3) applied to a subinterval attaining the range, since \((\Lambda-1)T\ge5C\).
* Suppose the words in \(I_i,\ldots,I_{i+t-1}\) and their intervening integrations are known. If \(I_{i+t}\) is large, its word is uniquely determined. The two possible last orientations give complementary words. Their internal ranges are identical, so largeness is known before choosing the orientation. The positions of the cuts from \(I_i\) inside either word are also known, since last-step lengths do not depend on the color. Their gaps are at most \(2^t\). An interval with absolute imbalance greater than \(T\) can be adjusted at both ends to these cuts with total change at most \(2^{t+1}\). Its remaining absolute imbalance exceeds \(5C\). The two candidates have opposite signs there, so at most one satisfies (3) with the known ancestor.

Use the capped range
\[
                         Q(I)=\min(O_D(I),T+1).
\]

## 2. A finite inequality on a group of starts

Fix integers \(h,L\ge1\), put \(H=th,\ B=b^h\), and use \(B\) consecutive starts \(g\le n<g+B\). Let \(I=I(n)=[n,n+L)\), \(G=[g,g+B+L-1)\). Assume \(G_H\) lies in the prefix through \(N\). Write \(P\) for the number of distinct starting \(L\)-words. For \(A=Q\) or \(O_E\) use \(\delta_i A=A(G_i)-A(I_i)\), and average over the uniform start. Then
\[
 \begin{split}
    h(v-\lfloor t/2\rfloor)-\log_2 P-(t-1)
      &\le \mathbb E\left[\sum_{i=0}^{H-1}\delta_i Q+
                    \sum_{s=0}^{h-1}\delta_{st} O_E\right],          \tag{4}\\
    hv-\log_2 P-t
      &\le \mathbb E\sum_{i=0}^{H-t}\delta_i O_E
                                    \qquad(b\text{ odd}).           \tag{5}
 \end{split}
\]

For (4) first record the raw \(L\)-word. Read the successive integrations in order. At the first \(t-1\) steps allow a bit each. From then on, a large output needs no bit, by §1. For a small output from a large input allow one bit. In any block of \(t\) consecutive steps there are at most \(\lfloor t/2\rfloor\) such downward transitions. Indeed the large indicator at the last endpoint dominates the indicator at the first, by (3). Replacing the last indicator by the first can only increase the number of downward transitions. A cyclic binary list has at most \(\lfloor t/2\rfloor\) of them.

It remains to pass from small input \(I_i\) to small output. If \(O_D(G_i)>T\), pay one bit, at most \(\delta_i Q\). Otherwise record
\[
                       \min_{I_i}D-\min_{G_i}D .
\]
This has at most \(1+\delta_i Q\) possibilities as the smaller range must fit inside the larger. The group minima are common to all starts. Subtract the minimum of the internal prefix sums to recover \(D(S^i(n))\). Its parity is the parity of \(S^i(n)\), which determines the color. In either case the entropy cost at this step is at most \(\delta_i Q\) bits using \(\log_2(1+m)\le m\) on nonnegative integers.

Now all words and orientations are known. For \(i=0,t,\ldots,H-t\) record
\[
                       \min_{I_i}E-\min_{G_i}E .
\]
The internal changes of \(E\) are known from the positions after \(t\) integrations of every cut of the current word. As before, this record has at most \(1+\delta_i O_E\) possibilities and recovers \(E(S^i(n))\). For equal records at two starts the displacements \(d_i=S^i(n')-S^i(n)\) satisfy \(d_{i+t}=(a/b)d_i\) at these multiples of \(t\). Thus \(b^h\mid d_0\), forcing equal starts. The record is injective. The bounds on the number of options are known from the preceding data at each node, so the entropy chain rule gives (4), including the average of the variable costs.

For (5) record the starting word and the first \(t\) colors. As soon as \(I_{i+t}\) has been formed, record the same \(E\)-offset for \(I_i\). The known parity at \(S^i(n)\) and the recovered \(E(S^i(n))\) determine the parity at \(S^{i+t}(n)\), since \(b\) is odd. This gives the next orientation. Include the last offset even though no more colors are needed. The same divisibility argument proves injectivity and hence (5).

## 3. Comparisons at physical sites

Only a sequence \(N\to\infty\) with \(C=O(\log\log N)\) needs consideration. For fixed \(j<t\), images of length-\(l\) intervals through \(j\) steps have lengths between \((11/8)^j l-O_t(1)\) and \((13/8)^j l+O_t(1)\), by the [six-run estimate](periodic_balance.md) and bounded end effects. For \(s\) complete periods the lengths lie in
\[
                    \Lambda^s\big(l\pm C/(\Lambda-1)\big)          \tag{6}
\]
whenever all input cuts are in range. This follows by summing the one-period errors as a geometric series.

The number of different starting words satisfies \(\log_2 P\le c_0\log_2 L+O(1)\) for a fixed \(c_0\). For example, taking complete ancestor runs covering an interval enlarges its width by at most four sites before taking lengths. Absence of triples in the parents then bounds the number of covering runs by \(3L/4+O(1)\). Repeating gives an ancestor of bounded length within \(O(\log L)\) steps. Its word, entering colors and one offset in a tile of width at most two to the number of steps suffice.

Put
\[
 M=\left\lfloor\tfrac14\log_2 N\right\rfloor,\quad
 U_p=S^p(\lfloor\sqrt N\rfloor)\ (0\le p\le M).
\]
All endpoints are at most \(N\). For \(A=Q,O_E\), let \(A_p(r)\) be the average of \(A\) on intervals of radius \(r\) about integer sites \(0\le x<U_p\), clipped to the cuts in \([0,U_p]\). Write \(\overline A(r)\) for the average over these \(M+1\) rows. Both functions of \(r\) are nondecreasing. Their total increases are at most \(T+1\) for \(Q\) and \(bC\) for \(O_E\).

Take a fixed large positive integer \(m\) and
\[
 \begin{gathered}
       \lceil(\log\log N)^2\rceil\le\ell\le
                   \lfloor M/(\log M)^3\rfloor,\qquad
       L=2^\ell,\qquad h=m\ell,\qquad H=th,\qquad B=b^h,\\
             r_s=\Lambda^s L/\ell,\qquad R_s=2^{t+2}\Lambda^s B
                      \quad(0\le s<h).
 \end{gathered}
\]
In each row \(0\le p\le M-H\) use complete groups of \(B\) consecutive starts with their words in the row. These cover \((1-o(1))U_p\) starts uniformly, since \(H=o(M)\) and \(B+L=o(\sqrt N)\). Average over the retained starts within each row, then equally over these rows. For \(i=st+j,\ 0\le j<t\),
\[
             \mathbb E\,\delta_i A\le(1+o(1))(13/11)^j
                \big[\overline A(R_s)-\overline A(r_s)\big].       \tag{7}
\]
Indeed, by (6) and the \(j\)-step bounds there are at least \((1-o(1))(11/8)^j\Lambda^s L\) sites in \(I_i\) with the smaller window inside it. The larger window covers the entire \(G_i\) at each such site. Monotonicity under inclusion bounds the charge there. A site lies in at most \(L\) of the intervals \(I_i(n)\) over all groups, by locating its unique ancestor digit. Finally \(U_{p+i}\le (1+o(1))(13/8)^j\Lambda^s U_p\). Summing over sites and rows and including the nonnegative omitted row differences proves (7), since \(H=o(M)\). The errors are uniform over the prescribed scales and heights.

## 4. Summation

Set \(F=J\overline Q+\overline{O_E}\) in (4), or \(F=J\overline{O_E}\) in (5). These are functions of physical radius. Divide by \(h\) and use (7), enlarging the sum in (5) to whole periods. We obtain
\[
        d-c_0/m-o(1)\le(1+o(1))\frac1h
                     \sum_{s<h}\big[F(R_s)-F(r_s)\big],             \tag{8}
\]
where \(d=v-\lfloor t/2\rfloor\) or \(v\), respectively. The total increase of \(F\) is at most \((b+UJ)C+O_{t,\Lambda}(1)\) or \(bJC\).

For clarity we give the averaging step. Write \(z=\log_2\Lambda\). Set \(s=\lfloor hx\rfloor\), \(0\le x<1\), so averaging over \(x\) is exactly averaging over the \(h\) indices. For any fixed \(0<\eta<1/2\), for large \(N\) the log-radius interval lies inside
\[
          [\,\ell(1+mzx-\eta),\,\ell(mv+mzx+\eta)\,].
\]
For each fixed \(x\), each jump of \(F(2^y)\) can be counted with total harmonic weight \(1/\ell\) summed over these scales at most
\[
                     \log\frac{mv+mzx+\eta}{1+mzx-\eta}+o(1).
\]
This follows by bounding a harmonic sum between the corresponding two multiples of \(y\). The error is uniform since the least scale tends to infinity. The full harmonic mass is \((1-o(1))\log\log N\). Multiply (8) by \(1/\ell\) and sum. Pass to a subsequential finite limit of \(C/\log\log N\), then let \(\eta\downarrow0\) and \(m\to\infty\). The integral bound tends to
\[
              \int_0^1\log\frac{v+zx}{zx}\,dx=I
\]
by monotone convergence after \(\eta\downarrow0\). This proves (2). The identity \(S_K^t(n+1)=1+S_W^t(n)\) transfers the estimates to the other convention by restricting to cuts \(1,\ldots,N\).

For illustration at \(\Lambda=(3/2)^t\), the elementary constants in (2) give the following lower bounds on the range divided by \(\log\log N\) in the liminf.

| \(t\) | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|
| Lower bound | 0.0375949 | 0.0432947 | 0.0265984 | 0.0247647 | 0.0150907 |

The [finite replay](verify_iterates.py) uses rational logarithm bounds and checks the two recording procedures and the cut displacement identities. Its extended run treats 5,377 starts, including 3,357 checked by both procedures. It also verifies the cyclic count on all 98,301 binary patterns satisfying the endpoint condition for \(1\le t\le15\). The large-output implication rests on (3). The finite words need not display that branch. The asymptotic estimate is an argument over all sufficiently large scales.
