# A single count of forward strings for the half-density problem

17 December 2026 · Proposed proof for review

The Kolakoski sequence \(K=122112122122\ldots\) lists its own successive run lengths. Put \(W=22112122122\ldots\), so \(K=1W\). Use indices starting at zero. The runs of \(W\) have lengths \(W_0,W_1,\ldots\) and alternate colors 2 and 1. Write
\[
    q=3/2,\qquad D_N=2\cdot3^N,\qquad l_N=\lfloor q^N\rfloor .
\]

**What to count.** Take every starting site \(0\le x<D_N\). Read forward from \(x\), stopping at the earlier of the following two events.

1. You have read \(l_N\) digits.
2. After \(N\) trimmed run derivatives there is exactly one digit left.

For a trimmed derivative, list the lengths of the runs and drop each end run of length one. If the only run has length one, drop it just once. Stop differentiating an empty word. Count how many of the \(D_N\) starts give the same stopped string. Include the original start. Call this number \(T_N(x)\). Comparisons can continue past the last allowed start. No information to the left of a start is required.

For example, let \(N=2\) and extend the cap to \(\lfloor 6q^2\rfloor=13\). Here are the first 21 digits after removing the initial 1, grouped to show two copies of a stopped string.
\[
      \underbrace{2211}_{x=0}\,21221\,
      \underbrace{2211}_{x=9}\,21122121 .
\]
The word \(2211\) has derivatives \(22\), then \(2\), whereas \(221\) reaches just one digit after the **first** derivative. So the second rule first applies after four digits. Only these two starts among the first 18 give this string. Their count is 2. Every other start has count 1. Thus \(a_2=17/18\) for the distinct fraction defined below, and \(E T_2=20/18\). The final allowed start, \(x=17\), reads \(2121\) using three digits beyond the sample.

**Theorem.** A sufficient condition for the ordinary fraction of twos in \(K\) to tend to \(1/2\) is
\[
 \boxed{\qquad
      \frac{T_N}{\sqrt{N/\log(N+1)}}\longrightarrow0
          \quad\text{in probability at a uniform start}.\qquad}    \tag{1}
\]
In other words the fraction of starts exceeding any fixed positive multiple of that scale must tend to zero. A bound on the mean count of smaller order than this scale also suffices. One may use **any** integer cap between 1 and \(Cq^N\) for a fixed \(C\ge1\), in particular \(\lfloor6q^N\rfloor\). The rate condition is open. The theorem treats all lengths of the classical prefix, including those between successive sample sizes.

The [nested tile argument](persistent_marks.md) strengthens (1) to the more permissive scale \(N/\log(N+1)\). The entropy proof here also gives a second version. Write \(a_N\) for the number of **distinct** stopped strings divided by \(D_N\). If \(\limsup a_N>0\), tightness of \(T_N/N\) already suffices. Under that same positive upper limit the proposed proof gives a square summability estimate in §5.

We use elementary counting and a finite probability experiment below. In particular there is no hypothesis about stationary components, occurrence of every smooth word or the growth rate of the full language.

## 1. Moving the boundaries one site to the left

Define \(S(i)=\sum_{j<i}W_j\). The \(i\)-th run starts at \(S(i)\), with color \(c_i=2\) if \(i\) is even and 1 otherwise. For \(i\ge1\) define
\[
             P(i)=S(i)-1,\qquad Q(i)=S(i-1)+2 .
\]
Both are strictly increasing, \(P(1)=1\) and \(Q(i)>P(i)\). Superscripts mean iteration. For each \(h\ge0\), the intervals \([P^h(i),P^h(i+1))\) for \(i\ge1\) partition the positive sites. Call them tiles of depth \(h\). The initial site zero is set aside.

At one step the shifted tile is the opposite of \(c_i\), followed by \(W_i-1\) copies of \(c_i\). To integrate any word in this convention, use this rule on successive letters with alternating colors. A depth-\(h\) type specifies a seed digit and \(h\) entering colors for successive shifted integrations. A slot is a type together with an offset from zero to its length minus one. Use **all** such abstract types, regardless of their occurrence in \(W\).

There are exactly \(D_h\) slots, and each slot has exactly three refinements at depth \(h+1\). To see this, decompose the larger tile at its first step. A given seed of the smaller type can be the first child with either larger seed, since that first child is the opposite of the entering color. It can also be the second child of a 2 with the appropriate entering color. In this third case the remaining colors are uniquely recovered by stepping backwards past the first child. Indeed, passing a fixed word permutes color lists. The outgoing color at the first step determines its entering color from the parity of the input length, which determines the next input word. Repeat this argument. The slot offset lifts uniquely in each case. Starting with two slots at depth zero proves the assertion.

The stopping string is determined by the slot at depth \(N\). For details let \(C_h(x)\) denote the shortest forward word meeting the second rule at depth \(h\), ignoring the length cap. If \(P^h(i)\le x<P^h(i+1)\), then
\[
                   C_h(x)=W[x:Q^h(i+1)].                           \tag{2}
\]
The right endpoint is exclusive. At one step the first run that can be retained is \(i\) just when \(P(i)\le x<P(i+1)\). To retain run \(j\) at the right end for the first time requires the exclusive endpoint \(S(j)+2=Q(j+1)\). This either completes a double or makes a singleton internal. These two tests determine exactly the retained interval when it is nonempty. Iterate them. To retain even one digit, each preceding nonterminal word must have at least two digits. The thresholds are strictly increasing, so first reaching the required level retains just one digit. This proves (2), with \(C_0(x)\) the initial digit.

To construct the interval between \(P^h(i)\) and \(Q^h(i+1)\), start with \(W_i\). At each stage integrate the current word by ordinary alternating runs with the given entering color, prepend one site of the opposite color, and append the opposite of the final run exactly when its length was one. This applies \(P\) on the left and \(Q\) on the right. Delete the given offset on the left. In particular \(C_h(x)\) includes at least the entire remaining suffix of its shifted tile. We use only that a slot determines its stopped string.

## 2. The lengths and digit averages of all the types

Choose a seed and successive colors independently and fairly. Let \(L_h\) be the shifted length and \(U_h\) the average digit sign of this tile, with sign \(+1\) for 2 and \(-1\) for 1. Write
\[
     X_h=L_h/q^h,\qquad A_h=E[X_h U_h^2],\qquad I_h=E[X_h\log X_h].
\]
At time \(h\), reveal just the first \(h\) random bits, beginning with the seed. The terminal color is still hidden, or the seed is hidden at time zero. Thus length and absolute digit average are known, while the two orientations have opposite signs. Since the next length is the sum of the current digits,
\[
                    X_{h+1}=X_h(1+U_h/3).
\]
This is a positive mean-one martingale starting at 1. All the probability statements below can be read on a finite binary tree.

The number \(A_h\) is the average of the tile squared means over uniform slots. It decreases weakly in \(h\). Indeed a larger tile is partitioned into smaller ones. The square of its mean is at most the length-weighted mean of the squares, and every smaller slot has exactly three lifts. Averaging the last display over the hidden orientation gives
\[
 I_h\ge\frac1{18}\sum_{i<h} A_i\ge\frac{h A_h}{18}.               \tag{3}
\]
Here \(((1+z)\log(1+z)+(1-z)\log(1-z))/2\ge z^2/2\) by taking two derivatives, applied at \(z=|U_i|/3\).

## 3. Distinct strings give a bound on the entropy

Temporarily use **any** positive integer length cap \(l\) in the test at depth \(N\). Define \(a_N\) and \(T_N\) with this cap. For \(1\le h\le N\) put \(t=l/q^h\). Then
\[
             a_N\le D_N^{-1}+3^{h-N}+E\min(t,X_h).                \tag{4}
\]
The first term covers site zero. At a site with more than \(l\) letters left in its \(h\)-tile, all \(l\) letters are read and determined by its \(h\)-slot. Indeed the containing \(N\)-tile extends at least as far. There are at most \(D_h\) such strings. The remaining starts have at most \(l\) letters left. The proportion of abstract \(h\)-slots of this kind is \(E\min(t,X_h)\). They have the same proportion at depth \(N\) by the three lifts. Each such full slot determines one stopped string. This proves (4).

We record the finite bound, for any \(t>0,\ p>0\),
\[
 E\min(t,X_h)\ge p\quad\Longrightarrow\quad
                 I_h\le\frac2p\log\frac{8t}{3p}.                  \tag{5}
\]
Fix any history through time \(j<h\). The ratio \(X_h/X_j\) is the average, over letters in the current word, of their normalized descendant lengths. Each letter is fair by the hidden orientation. The later colors entering that letter are also fair and independent conditionally on its starting digit, since passing the preceding word permutes the color list. Each summand thus has the law of \(X_{h-j}\). They may be dependent. Concavity of the minimum and the martingale property give
\[
 E[\min(t,X_h/X_j)\mid\text{history at }j]
                 \ge E\min(t,X_{h-j})\ge E\min(t,X_h)\ge p .
\]
Change the probabilities of complete paths by the density \(X_h\). Given this history, the density for the continuation is \(X_h/X_j\). Under fair sampling the probability that \(X_i/X_j\) ever reaches \(B=2t/p\) by time \(h\) is at most \(1/B\), by stopping the martingale at the first crossing. Removing these paths from the last conditional expectation costs at most \(t/B=p/2\). Under the changed probabilities, the chance of **no** crossing is therefore at least \(p/2\).

Restart the test at each successive crossing, relative to the value there. The same estimate applies because it holds at every history. If \(Z\) counts crossings, the changed probability of \(Z\ge r\) is at most \((1-p/2)^r\). Each overshoot factor is at most \(4/3\), so \(\log X_h\le(Z+1)\log(4B/3)\). Its expectation under the changed law is \(I_h\). This proves (5).

## 4. A finite discrepancy inequality

Let \(\Delta(m)=\sum_{0\le x<m}(2W_x-3)\) and \(\Xi_N=\max_{m\le D_N}|\Delta(m)|/D_N\). For an arbitrary cap \(l\), choose \(1\le h\le N\) and set
\[
         p=a_N-D_N^{-1}-3^{h-N},\qquad t=l/q^h,\qquad
         \epsilon_N=(1+2^N)/D_N .
\]
If \(p>0\), then for every \(B>0\)
\[
 \boxed{\displaystyle
  \Xi_N\le \epsilon_N+\Pr(T_N>B)
              +\sqrt{\frac{36B}{hp}\log\frac{8t}{3p}}\ .}          \tag{6}
\]
One may omit the tail term and put \(B=E T_N\) in the square root.

Indeed write \(u(x)\) for the mean digit sign in the enclosing shifted \(N\)-tile at each positive site. Its slot multiplicity in the observations is at most \(T_N(x)\). Grouping by slot gives
\[
       \frac1{D_N}\sum_{1\le x<D_N}\frac{u(x)^2}{T_N(x)}
              \le A_N\le A_h\le\frac{36}{hp}\log\frac{8t}{3p}.
\]
Site zero and a possible final incomplete tile in any shorter prefix cost at most \(\epsilon_N\). Every complete tile contributes its mean times its length. Sum the absolute means over the sampled sites and apply Cauchy–Schwarz on the part \(T_N\le B\), charging the remainder at unit cost. The alternative follows by the same inequality without truncation.

## 5. Deducing the two tests

Take \(1\le l\le Cq^N\) with fixed \(C\ge1\). Put \(b_N=\sqrt{N/\log(N+1)}\). Under (1) choose deterministic \(B_N\ge1\) with \(B_N=o(b_N)\) and \(\Pr(T_N>B_N)\to0\). Such a choice follows by using decreasing fixed multiples of \(b_N\) in successive ranges. Since \(a_N=E(1/T_N)\), eventually \(a_N\ge1/(2B_N)\). Take
\[
                c=\lceil\log_3(8B_N)\rceil,\qquad h=N-c .
\]
For large \(N\), \(p\ge1/(4B_N)\), \(t\le Cq^c\) and \(h/N\to1\). The squared last term in (6) is \(O(B_N^2\log(2B_N)/N)=o(1)\). Thus \(\Xi_N\to0\). Every positive \(m\) large enough lies between \(D_N/3\) and \(D_N\) for some \(N\), so \(|\Delta(m)|/m\le3\Xi_N\). This proves ordinary half-density in \(W\) and hence in \(K\).

If \(\limsup a_N>0\), choose a fixed large \(c\) so \(p\) stays bounded below on an unbounded subsequence with \(h=N-c\). Then \(t\le Cq^c\), and (3)–(5) give \(\sum_i A_i<\infty\). By monotonicity \(NA_N\to0\). In the proof of (6) use \(\sqrt{B A_N}\) and choose \(B=RN\). First send \(N\) to infinity and then \(R\) to infinity. Tightness of \(T_N/N\) suffices. The untruncated inequality also gives
\[
               \sum_{N\ge1}\frac{(\Xi_N-\epsilon_N)_+^2}
                                      {E T_N}<\infty .
\]
For instance bounded \(E T_N\) implies \(\Delta(m)=o(m/\sqrt{\log m})\) by the bound using \(A_N\). The [census](capped_words.md) measures these counts for finitely many heights. No infinite bound on them has been established.

## 6. Reading only the sampled prefix

One can perform the test without even one digit beyond \(D_N\). Omit the starts whose cap would pass the end, or continue cyclically. The same conclusions hold. In fact the probability tests tolerate any \(o(2^N)\) single-digit edits in the supplied prefix at each depth, including insertions and deletions if its final length is \(D_N\). If a damaged string gives an invalid derivative before stopping, use its entire capped string as its label.

To see this, regard omitted starts as giving private labels. Changing \(r\) of the \(D=D_N\) labels changes the number of distinct labels by at most \(r\). Write \(\widehat T\) for the counts after the change. Then
\[
       \Pr(T_N>2B)\le \Pr(\widehat T>B)+2r/D,\qquad B>0.
\]
Indeed in an original class of size greater than \(2B\), either more than \(B\) members are unchanged and all these still count more than \(B\), or at least half have been changed. Charge the exceptions to the changes in that class. The same argument works in the opposite direction. For the cap \(l\), align the two prefixes along the edit sequence. Each substitution or deletion touches at most \(l\) original windows. An inserted digit interrupts at most \(l-1\) original windows. Every remaining unbroken window of length \(l\) goes to a distinct identical window, so these starts can be paired with their new positions. Permute the remaining starts arbitrarily. The boundary costs at most \(l-1\) additional labels. Thus \(r/D\to0\) at the asserted rate. Using the uniform distribution on retained sites instead makes a vanishing difference.

For the mean there is a separate estimate. The vector of label counts changes in Euclidean norm by at most \(\sqrt2\,r\), by adding the costs of single moves. Hence
\[
         \left|\sqrt{E T_N}-\sqrt{E\widehat T}\right|
                                  \le \sqrt2\,r/\sqrt D .
\]
At the boundary alone this is at most \(C(\sqrt3/2)^N\). It also tends to zero with \(o((2/\sqrt3)^N)\) digit edits. In particular, if counting **only within** the first \(D_N\) digits gives a bounded mean at a uniform retained site, the stronger discrepancy rate in §5 follows. The assumption on the mean still requires an asymptotic argument.
