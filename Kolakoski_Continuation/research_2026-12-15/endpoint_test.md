# A count using just the two end digits

17 December 2026 · Proposed proofs and finite checks

Choose uniformly among **all** smooth words of derivative height \(h\), of any length. The height is the first number of trimmed run derivatives that leave at most one digit. In this experiment let
\[
 A_h=\#\{w:H(w)=h\},\qquad
 r_h=\Pr(w_1=w_{|w|})-\Pr(w_1\ne w_{|w|}).
\]
Use \(h\ge1\) throughout. Put \(q=3/2\) and \(a_h=A_h/(9/2)^h\).

For a different experiment, start with the digit 2 and integrate \(h\) times as ordinary alternating runs, with independent fair entering colors. Write \(L_h\) for the length and \(\Psi(t)=\lim_h h^{-1}\log E L_h^t\) for the [moment exponent](complexity.md).

**Theorem.** We have the exact recursion
\[
               \boxed{\quad a_{h+1}=a_h(1+r_h/9).\quad}            \tag{1}
\]
The following conditions are equivalent.

1. The partial sums of \(r_h\) are bounded **above**.
2. \(\sum_h |r_h|<\infty\).
3. \(a_h\) converges to a finite positive limit.
4. \(\sup_h E(L_h/q^h)^2<\infty\).

There is a second equivalence,
\[
 \boxed{\quad
   \limsup_{m\to\infty}\frac1m\sum_{h\le m}r_h\le0
   \quad\Longleftrightarrow\quad
   \frac1m\sum_{h\le m}|r_h|\to0
   \quad\Longleftrightarrow\quad
   \Psi(2)=2\log q .
 \quad}                                                          \tag{2}
\]
Both equivalences allow us to replace the absolute value by a larger quantity which takes absolute values separately in each rectangle of words, as defined below. The growth exponent at the positive parameter 2 is a different question from the negative moments that determine full smooth complexity.

The hypotheses remain open. In particular the small correlations in the finite table do not give an infinite bound. Section 5 applies the first equivalence to the classical density problem with a second hypothesis on observed repetitions.

## 1. An exact count

Write \(s(v)=2v-3\) for the sign of a digit. A word \(w\) of height \(h\ge1\) has length at least two. Its inverse derivatives of height \(h+1\) are obtained by reading it as run lengths in either starting color. At each end a unit flank is compulsory if the end digit is 1, optional if it is 2. All these words are smooth. The trimmed derivative and the dropped ends recover all the choices. This gives exactly \(2w_1w_{|w|}\) words, covering the next height without overlap. Summing
\[
   2w_1w_{|w|}=\tfrac12(3+s(w_1))(3+s(w_{|w|}))
\]
cancels the linear terms by complementation. The remaining product of signs has mean \(r_h\), proving (1). The same count works separately for words terminating in the empty word and those terminating in a singleton, since complementation preserves each set.

For example \(A_1=12,\ A_2=54\), so \(r_1=0\). At the next height \(A_3=242\), giving \(r_2=-2/54\). The sign can change. In particular (1) alone does not prove absolute summability from bounded partial sums.

## 2. The two lists in a rectangle

Use the [rectangle decomposition](coverage.md), §2. Fix the empty terminal or one of the two singleton digits, and fix the \(h\) colors at the consecutive images of the left cut of this terminal. The possible starts of words with this code form a consecutive interval. The same holds for the last sites. Every combination occurs exactly once, and the code is recovered by taking derivatives with their flank choices. Use the longest realization of the code. Let \(U\) be the string of digits at the possible starts and \(V\) the string at the possible last sites **read backwards**. Write \(D(u)=\sum_{i=1}^{|u|}s(u_i)\). With \(R\) ranging over the codes,
\[
 \begin{aligned}
 A_h&=\sum_R |U|\,|V|,&
 A_h r_h&=\sum_R D(U)D(V),\\
 b_h&=\frac1{A_h}\sum_R |D(U)D(V)|,&
 e_h&=\frac1{2A_h}\sum_R\big(D(U)^2+D(V)^2\big).
 \end{aligned}                                                   \tag{3}
\]
Thus \(|r_h|\le b_h\le e_h\). It is permissible to use either \(b_h\) or \(e_h\) in place of \(|r_h|\) in the theorem.

Both lists have an exact marginal description. In a [shifted integration](single_count.md) the current letter \(v\) gives \(3-c\) followed by \(v-1\) copies of \(c\), with \(c\) alternating along the word. Let \(\widetilde T_i\) start with a fair digit and use \(i\) independent fair colors in this rule.

* On the \(2^{h+1}\) singleton codes, either list separately has precisely the distribution of \(\widetilde T_h\).
* On the \(2^h\) empty codes, either list separately has the distribution of \(\widetilde T_{h-1}\).

For the left list, let the old digit \(v\) at \(j\) expand to its ordinary run at \([S(j),S(j+1))\). The possible new starts due to this start are \(S(j)-1,\ldots,S(j+1)-2\). They give exactly the shifted string for that letter. For the last site they are \(S(j)+1,\ldots,S(j+1)\), giving the shifted string when read backwards. The sets concatenate without overlap. Each next entering color at the desired edge equals the next prescribed cut color or its opposite, with the choice fixed by the past. Thus successive entering colors at that edge are fair and independent. For the empty terminal start after the first step with \(12\) or \(21\), giving one fair digit on either side. The two lists in a rectangle need not be independent.

## 3. A squared length increment

Put
\[
       M_i=E\big(|\widetilde T_i|/q^i\big)^2,\qquad
       d_i=M_{i+1}-M_i .
\]
The length of the next word is the sum of the current digits. Conditional on the bits already fixing the length and absolute discrepancy, the final orientation is fair. The two possible lengths are \(q|\widetilde T_i|\pm |D(\widetilde T_i)|/2\). Consequently
\[
          E D(\widetilde T_i)^2=9q^{2i} d_i,\qquad
          0\le d_i\le M_i/9 .
\]
Apply the two marginal identities of §2 to the last quantity in (3). This gives the positive identity
\[
                 \boxed{\quad a_h e_h=18d_h+4d_{h-1}.\quad}         \tag{4}
\]
For instance at \(h=1\), \(d_0=1/9,\ d_1=2/81\), so \(a_1 e_1=8/9\).

We need the comparison
\[
                  M_h\asymp a_h\asymp E(L_h/q^h)^2.                \tag{5}
\]
The second is [the fixed-height moment theorem](height_moments.md) at parameter zero. One side of the first follows immediately from (3) and the arithmetic-geometric mean,
\[
                  a_h\le 2 M_h+q^{-2} M_{h-1}.
\]
For the other side put a fair digit at driver position \(i\) with three smooth context letters to its left, choosing a fixed such context for each digit. Integrate with ordinary runs using fair colors specified at the successive images of the cut \(i\). The shifted interval at that letter lies inside the union of the four ordinary tiles at \(i-3,\ldots,i\). Indeed the shifted cut uses \(P(j)=S(j)-1\). A gap of three letters gives at least four output letters at the next step, which preserves the gap even with the unit shift. The right shifted cut is no farther right than the corresponding ordinary cut. At the moving shifted left edge the successive colors are fair by the same triangular argument as in §2.

Each of the four ordinary tiles has a list of independent fair colors, conditional on the driver. Its length is stochastically bounded above by \(L_h\), since the seed 1 gives a prefix of the output from 2 at the same colors. Squaring the sum of four lengths therefore gives \(M_h\le16 E(L_h/q^h)^2\). This proves (5).

## 4. Two summability arguments

Using \(M_0=1\), \(M_{h+1}/M_h\le10/9\) and (4)–(5), we get with absolute constants
\[
   \sum_{h=1}^m |r_h|\le\sum_{h=1}^m b_h\le\sum_{h=1}^m e_h
         \ \le\ C\sum_{i=0}^m d_i/M_i
         \ \le\ C'\log M_{m+1}.                                  \tag{6}
\]
The last inequality follows by integrating \(1/x\) from \(M_i\) to \(M_{i+1}\). On the other hand (1) gives
\[
     \log M_{m+1}\le C''+\log a_{m+1}
       \le C''+\log a_1+\tfrac19\sum_{h=1}^m r_h .                 \tag{7}
\]
The constants are independent of \(m\).

Thus upper bounded signed sums give absolute convergence, even for \(e_h\). Absolute convergence of the original series gives a positive finite product in (1). Boundedness of \(a_h\) or the second moment in (5) implies all the absolute convergence statements by (6). This proves the first equivalence. Divide by \(m\) and use (5) to see that \((\log M_{m+1})/m\to\Psi(2)-2\log q\ge0\). Equations (6) and (7) now give (2).

There is also an exact description in the divergent case. If \(a_h\) is unbounded, then \(M_h\to\infty\) by monotonicity. Hence \(a_h\to\infty\) by (5) and the signed sum tends to \(+\infty\) by (7). Its magnitude eventually controls the total variation of the series up to an absolute constant by (6).

## 5. A consequence for classical digits

Suppose the partial sums of \(r_h\) are bounded above. Use the [global stopped count](single_count.md) in \(W=221121\ldots\) on \(D_N=2\cdot3^N\) starts, with any cap or with no cap. Alternatively use the global [ordinary count with endpoint calibration](before_expansion.md). In either case call the count \(G_N\), including the sampled start. Then
\[
 \boxed{\quad G_N/N\text{ tight}\quad\Longrightarrow\quad
              \#_2(K[0:n])/n\to1/2,\qquad K=1W .\quad}              \tag{8}
\]
Tightness means that for each \(\epsilon>0\) there is \(B<\infty\) with \(\Pr(G_N>BN)\le\epsilon\) for all large \(N\).

Indeed in either integration convention let \(X_i\) be the normalized length at a fair seed and fair entering colors. Its second moment is bounded by (5) and the seed comparison. The relative entropy \(E X_i\log X_i\) is bounded by \(\log E X_i^2\) by Jensen with density \(X_i\). By [the entropy inequality](single_count.md), §2, the mean squared digit-sign average \(u_i\) of the tile at a uniform slot satisfies \(\sum u_i<\infty\) and \(u_i\) is nonincreasing. These two facts use only the length multiplier and three lifts per slot and hold for ordinary tiles as well. Thus \(Nu_N\to0\).

For the stopped experiment, outside the exceptional \(\epsilon\) and initial site, each depth-\(N\) slot occurs at most \(BN\) times. For the ordinary count choose a **fixed** \(t\) large enough that the edge exclusions at depth \(N+t\) from §4 of the calibrated test cost at most \(2\epsilon\) for large \(N\). Each retained slot at depth \(N+t\) occurs at most \(BN\) times, so each depth-\(N\) slot occurs at most \(3^tBN\) times. Sum the absolute tile sign means over complete \(N\)-tiles of any prefix up to \(D_N\). With denominator \(D_N\), Cauchy–Schwarz bounds the retained part by \(\sqrt{3^t B N u_N}\), using \(t=0\) for the stopped experiment. Exceptional sites contribute at most \(3\epsilon+o(1)\). The final partial tile costs at most \(2^N/D_N\). Take \(N\) large first and then decrease \(\epsilon\) to zero. The intervals from \(D_N/3\) to \(D_N\) cover all prefix sizes, and the initial 1 of \(K\) has vanishing weight.

## 6. Measurements

At height 30 the [signed excess](data/endpoint_test.csv) is \(411\,291\,038\) among \(105\,115\,936\,455\,108\,161\,986\) words. This gives \(r_{30}\) about \(3.913\cdot10^{-12}\). The exact excess follows from the consecutive counts by (1). The [rectangle calculation](data/endpoint_rectangles.csv) also measures how much cancellation was used in adding the contributions from different rectangles.

The [checker](verify_endpoints.py) reconstructs the two lists and their exact distributions for every code through height 12, checks (3) and the squared length increments, and reads the individual words through height 6. Its [additional length table](data/complexity_extra.csv) uses the [next strong generation](data/strong31.csv) and the [histogram](data/strong31_hist.csv.gz) to continue the full smooth counts by second differences. At length \(2\,252\,494\) there are \(8\,230\,680\,765\,565\,178\) smooth words. The excluded next generation is bounded by the same smooth interval inequality used for [earlier counts](complexity.md). No occurrence in \(K\) is assumed.
