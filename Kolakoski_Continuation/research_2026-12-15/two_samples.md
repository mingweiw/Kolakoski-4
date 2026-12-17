# Counting two sets of tile types to test all word frequencies

17 December 2026 · Proposed proof for review

Write \(K=1W=122112122122\ldots\), with \(W=221121\ldots\). The runs of \(W\) begin with color 2 and have lengths given by \(W\) itself. Put \(S(t)=\sum_{x<t}W_x\), \(q=3/2\), \(D_N=2\cdot3^N\). In this note use **ordinary** tiles \([S^N(t),S^N(t+1))\), including the first one. The proof extends the [overlap argument](persistent_marks.md) from digit means to whole distributions.

## 1. Two observations

A type of depth \(h\) consists of a seed digit and \(h\) entering colors. Starting with the seed, perform run integration \(h\) times. Each integration replaces the successive digits by runs of those lengths, alternating colors from the specified entering color. In \(W\) the color at step \(j+1\) of the above tile is 2 if \(S^j(t)\) is even and 1 otherwise.

Use all complete \(N\)-tiles in the first \(D_N\) letters of \(W\). Choose a physical site uniformly from the prefix. Discard the possible last incomplete tile. Its probability is at most \(2^N/D_N\). At a remaining site mark its containing \(N\)-tile \(T\).

* **Global count.** Let \(M\) be the number of complete \(N\)-tiles of the same type as \(T\), including \(T\).
* **Local sample.** Fix \(1\le k=k_N\le N\). Undo the last \(k\) integrations of \(T\). There are \(b\) letters in the resulting word, each generating a \(k\)-tile in \(T\). Let \(c(v)\) count these letters by their depth-\(k\) types \(v\), including the seed. Take \(p(v)=c(v)/b\). Write \(L_i(v)\) for the length from that seed after its first \(i\) integrations, including \(L_0=1\).

From the local sample form three numbers
\[
 \begin{aligned}
 R&=2^{k+1}\sum_v p(v)^2,\\
 C_i&=\frac{\sum_v p(v)L_i(v)^2}
               {(\sum_v p(v)L_i(v))^2},\qquad
 C=\frac1k\sum_{i=0}^{k-1}C_i,\qquad F=C\log R.
 \end{aligned}                                                     \tag{1}
\]
The second moment \(R\) compares the collision probability with that for fair bits. Each \(C_i\) is one plus a squared coefficient of variation under the **observed counts**. Only complete tiles are needed. On a discarded site put \(M=F=0\).

**Theorem 1.** Suppose \(k\to\infty\), and both \(M\) and \(F\) are tight under sampling the physical site. Then for any \(l_N\) with \(\log l_N=o(k)\), the empirical distributions in \(W\) and \(K\) of **all words of length \(l_N\)** tend to the canonical distributions in total variation. This holds uniformly in prefix length between \(D_N/3\) and \(D_N\), with or without lookahead.

In particular take \(k=\lfloor N/3\rfloor\) for \(N\ge3\). The conclusion then applies to **every** sequence of lengths \(l(n)=n^{o(1)}\) as the prefix length \(n\) tends to infinity. It includes all fixed word frequencies and ordinary half-density. The hypotheses for the actual word are open. No separate assumption about canonical ergodicity, fair growth rates or the moments of unobserved types is made.

A mean version of the test uses just
\[
      G_N=E M,\qquad J_N=E F .
\]
For \(s\) indexing distinct complete \(N\)-types of lengths \(a_s\) and counts \(b_s\), these are
\[
        G_N=D_N^{-1}\sum_s a_s b_s^2,\qquad
        J_N=D_N^{-1}\sum_s a_s b_s F(s).
\]
Boundedness of both suffices. More generally the conclusion holds whenever
\[
         (1+G_N)^2(1+J_N)\,\frac{1+\log l_N}{k}\to0.              \tag{2}
\]

## 2. Slots and persistence

A slot consists of a type with one of its output letters marked. It is equivalently a marked digit and a trit at each level going up from the mark. The trit tells whether the mark is the sole child of a 1, the first child of a 2 or the second child of a 2. This gives the parent digit and child index. Conversely go back down, knowing the marked position in each intermediate word. The required color on the marked run determines the entering color by alternating backwards. Thus there are \(D_h\) slots at depth \(h\). Under the uniform law the digit is fair and all the trits are independent and uniform. Deleting trits at the top selects the nested smaller tile. Deleting them from the bottom moves the mark to its parent successively.

Fix \(0\le m<k\). For any tile \(A\) of depth at least \(m\), let \(\delta_m(A)\) be the total variation distance between the distribution of \(m\)-slots in it and the uniform law \(U_m\). Total variation means the supremum of absolute differences of probabilities of events. Complementing just the final output, by reversing the last entering color, leaves this distance unchanged. In slot coordinates it flips the observed digit, retaining the trits. This also works at depth zero by flipping the seed.

Call a mark persistent at tolerance \(\lambda>0\) if every nested tile containing it, from depth \(m\) through \(N\), has \(\delta_m>\lambda\). Let \(P_N\) be the sample fraction of persistent marks in complete \(N\)-tiles. For every set \(A\) of \(m\)-slots,
\[
 \sup_{0\le n\le D_N}
 \frac{|\#\{x<n:z_m(x)\in A\}-nU_m(A)|}{D_N}
             \le 2^N/D_N+\lambda+P_N .                           \tag{3}
\]
Here \(z_m(x)\) is the \(m\)-slot at \(x\). Discard the final partial \(N\)-tile of the shorter prefix. On each complete one split until the first nested tile with distance at most \(\lambda\), or until depth \(m\). The successful pieces give error at most \(\lambda\) times their combined length, and every remaining site is persistent. The same estimate serves **every** event \(A\).

For \(0\le i\le k\), write \(T_i\) for the whole word after undoing \(k-i\) integrations of \(T\). Thus \(T_i\) is a tile of depth \(N-k+i\). Put
\[
        V(T)=\sum_{i=m}^{k-1}\delta_m(T_i),\qquad r=k-m .
\]
For any \(v\ge0\),
\[
 \Pr_{\rm slot}\{\text{persistent},\ V(T)\le v\}
                         \le\frac{1+v/\lambda}{r+1}.              \tag{4}
\]
To see this take \(N+r\) independent uniform trits. Examine the \(N\)-trit blocks starting at \(0,\ldots,r\). All tests ignore the bottom digit by the complementation observation. From the first success at \(s\) to any later one at \(t\), the overlap is a nested tile at \(t\), and the precursor \(T_{k-(t-s)}\) at \(s\), up to the marked digit. Its depth is at least \(m\). Each later success therefore costs more than \(\lambda\) in a distinct summand of the first budget. Count successes and take the expectation.

## 3. Comparing a few final colors with fair colors

Write \(p_i\) for the projection of \(p\) to the seed and first \(i\) entering colors, a string of \(i+1\) bits numbered \(0,\ldots,i\). For \(m\le i<k\), change this distribution by keeping its first \(i-m\) bits and making the last \(m+1\) bits independent and fair. Call the result \(q_i\), using the empty prefix when \(i=m\). Let
\[
    D_i=D(p_i\Vert q_i),\qquad
    a_i=E_{p_i} L_i=|T_i|/b,\qquad
    b_i'=E_{q_i}L_i=q^m |T_{i-m}|/b .
\]
The relative entropy uses natural logarithms. The chain rule gives
\[
                  \sum_{i=m}^{k-1}D_i
        \le(m+1)D(p\Vert\text{fair bits})\le(m+1)\log R.         \tag{5}
\]
Indeed, each bit's expected conditional loss from a fair bit occurs at most \(m+1\) times. Jensen's inequality under \(p\) gives the last bound.

Under each law, pool all output sites of the \(i\)-types, so that a type of weight \(p_i(u)\) contributes weight \(p_i(u)\) **per letter** before normalization. Under \(p_i\) the resulting \(m\)-slot distribution is exactly the one on \(T_i\). Under \(q_i\) it is exactly \(U_m\). To prove the latter, the word at step \(i-m\) has its length determined and its orientation fair. This works even when the random bit is the seed. At each letter the remaining \(m\) colors are fair, since passing the preceding word permutes entering lists. The inverse recovers the colors successively by passing back over the same known input. Thus the expected contribution from a given letter is the uniform sum over types of depth \(m\) divided by \(2^{m+1}\). Its mass is \(q^m\). Summing also proves the formula for \(b_i'\).

Only an **observed** second moment is needed for the positive part of the difference. Set
\[
   \theta_i=\frac{\sum_u L_i(u)(p_i(u)-q_i(u))_+}{a_i},
       \qquad \rho_i=b_i'/a_i .
\]
By Cauchy–Schwarz, \(\theta_i\le\sqrt{2 C_i D_i}\). In fact
\((x-y)_+^2/x\le2(x\log(x/y)-x+y)\) for \(x,y>0\), by the logarithm series when \(x\ge y\). Omit terms with \(x=0\) on the left. Since the entropy is finite, summing proves the bound.

Comparing the pooled measures first with the same denominator \(a_i\) gives
\[
          1-\rho_i\le\theta_i,\qquad
          \delta_m(T_i)\le\theta_i+\min(1,(\rho_i-1)_+).
\]
For the latter take the supremum of the excess under the observed law and use also \(\delta_m\le1\). A useful signed version is
\[
       \delta_m(T_i)\le4\theta_i+Y_i,\qquad
                  Y_i=3\log\frac{1+\rho_i}{2}.                  \tag{6}
\]
For \(0\le\rho\le1\), the logarithm on the right before multiplying by 3 is at least \(-(1-\rho)\). For \(1\le\rho\le2\), the derivative after multiplying by 3 is at least one. For \(\rho\ge2\) the result is at least one. By (5), (6) gives
\[
               V(T)\le 4\sqrt{2k(m+1)F}+\sum_{i=m}^{k-1}Y_i.      \tag{7}
\]

## 4. Accounting for the change in average length

Bounding the last sum by absolute values could cost a term proportional to \(k\). Instead, on the uniform \(N\)-slot space one has, for \(m\ge1,\ w\ge0\),
\[
         \Pr_{\rm slot}\left\{\sum_i Y_i>w\right\}
                       \le e^{-w/(3m)} .                         \tag{8}
\]
For \(m=0\) the sum vanishes identically.

Choose the type by fair bits, starting with the seed. Let \(X_j\) be the length at depth \(j\) divided by \(q^j\). This is a positive mean-one martingale on the information \(\mathcal F_j\) of the first \(j\) bits. The last orientation at step \(j\) is still hidden, so that every letter has mean \(q\) given this information. The density of the uniform slot law on \(\mathcal F_j\) relative to fair bits is \(X_j\), since the type gets as many slots as its length.

For \(d=N-k+i\) the length ratio is **exactly**
\[
                   \rho_i=X_{d-m}/X_d .
\]
Consequently \(E_{\rm slot}(\rho_i\mid\mathcal F_{d-m})=1\), by cancellation with the density on \(\mathcal F_d\). The same is true of \(\exp(Y_i/3)\). In each residue class of \(i\) modulo \(m\) their product has expectation one by successive conditioning. Taking the geometric mean across the \(m\) classes and applying Hölder gives \(E_{\rm slot}\exp(\sum_i Y_i/(3m))\le1\). This proves (8).

## 5. A finite bound and the limiting assertion

For parameters \(U>0,\ w\ge0,\ \lambda>0\) define
\[
   v=4\sqrt{2k(m+1)U}+w,\qquad
   p_*=\frac{1+v/\lambda}{k-m+1}
             +\begin{cases}e^{-w/(3m)}&m>0,\\0&m=0.\end{cases}  \tag{9}
\]
For persistent slots with \(F\le U\), bounds (4), (7), (8) give uniform slot probability at most \(p_*\). Going back to physical sites, we have for every \(B>0\)
\[
 \boxed{\begin{aligned}
  P_N&\le\Pr(F>U)+\Pr(M>B)+B p_*,\\
  P_N&\le J_N/U+\sqrt{G_N p_*}.
 \end{aligned}}                                                  \tag{10}
\]
Indeed the complete tiles in the sample give density \(M\) on uniform slots. Its squared norm is \(G_N\). Use truncation or Cauchy–Schwarz and then Markov's inequality.

With \(m=o(k)\), take \(w=3\sqrt{km}\). For fixed \(U,\lambda\), (9) tends to zero. In the first line of (10) use tightness to fix \(U,B\) large, then take limits in (3), and finally decrease \(\lambda\). This proves uniform convergence for the entire \(m\)-slot law.

More explicitly for \(m\le k/2\) let \(z=(1+G_N)^2(1+J_N)(m+1)/k\). For \(z<1\), use \(\lambda=z^{1/7}\) and \(U=(1+J_N)/\lambda\). With the same \(w\), the exponential term is at most \(\sqrt{m/k}\). Hence \(p_*=O(\sqrt{U(m+1)/k}/\lambda)\) and the second line of (10) is \(O(z^{1/7})\). For \(z\ge1\) the trivial bound suffices. This proves the quantitative assertion for slots. A [later estimate by tile error](tile_tails.md) replaces the seventh root by a fifth root with the same observed means.

For ordinary words of length \(l\), an \(m\)-slot determines the whole forward word unless fewer than \(l\) sites remain in its tile. Under the uniform slot law the exception has probability at most \((l-1)q^{-m}\), by counting at most \(l-1\) sites per type. These uniform slot laws project consistently by the trit description. Their limiting forward word probabilities are the canonical ones. Equivalently, couple their nested tiles and use the determined word as soon as it fits. The probability it never fits is zero. Coupling observed and uniform slots at depth \(m\) thus costs at most their total variation distance plus \((l-1)q^{-m}\) for the ordinary word law. Dividing (3) by the sampled prefix fraction costs at most three.

Take \(m\ge\log_q l_N\) with \(m-\log_q l_N\to\infty\), growing slowly enough that \(m=o(k)\), or that \(z\to0\) under (2). Such a choice exists by the respective hypotheses. Omitting the last \(l_N-1\) starts costs at most \((l_N-1)/n\). Passing to \(K=1W\) changes at most one start after aligning the two samples, also negligible. The same bounds hold for every smaller word length by projection. This completes the proof.
