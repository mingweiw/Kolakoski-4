# Two forward counts for growing word lengths

17 December 2026 · Proposed proof for review

Write \(K=122112122\ldots=1W\), \(q=3/2\) and \(D_h=2\cdot3^h\). Number the sites of \(W\) from zero. Given a starting site, read digits to the right. Stop as soon as either

* the string has length \(\lfloor6q^h\rfloor\), or
* its \(h\)-th trimmed run derivative is a single digit.

The derivative lists run lengths, dropping each end run of length one. A run is dropped at most once. An empty word gives no singleton. Denote the observed string by \(B_h\). The [one-count test](single_count.md) includes a worked example.

## 1. The two counts

Choose a site \(x\) uniformly among the first \(D_N\) sites. Take \(k=\lfloor N/3\rfloor\), \(N\ge3\).

* Count equal \(B_N\)'s in the full sample. Call this number \(H_N(x)\).
* Count equal \(B_k\)'s in the block of \(D_k\) starts containing \(x\). Call this number \(h_k(x)\). Block endpoints are multiples of \(D_k\).

In both cases compare to the string at \(x\) and include \(x\) itself. Allow the string to continue beyond the end of the block. The two counts are made on the same word. There is no independence hypothesis.

**Theorem.** Suppose both counts are tight. In a single formula the condition is
\[
      \lim_{A\to\infty}\limsup_{N\to\infty}
                 \Pr\{\max(H_N,h_k)>A\}=0 .                       \tag{1}
\]
Then for **every** sequence of positive integer lengths \(l(n)=n^{o(1)}\), the distribution of length-\(l(n)\) strings starting among the first \(n\) digits of \(K\) or \(W\) converges in total variation to the canonical distribution at that length. In particular all fixed word frequencies are canonical, and the ordinary digit density is \(1/2\).

Here total variation means the supremum over sets of words of the difference of probabilities in absolute value. One can also take just the starts with their full strings inside the indicated prefix. A bounded mean for the **sum** of the two counts implies (1). The [measurements](two_measurements.md) are finite. The hypothesis is open.

The same result holds for any \(k\to\infty\) with \(D_k=O(q^N)\) and \(\log l=o(k)\), uniformly for \(D_N/3\le n\le D_N\). The two caps may independently be any positive integers bounded by \(Cq^h\) for a fixed \(C\ge1\). Only \(H_N\) needs to be capped. In fact, for convergence at a prescribed resolution \(0\le m=o(k)\), it suffices to have \(H_N\) tight and
\[
                     \frac{m+1}{k}\log h_k\to0
                         \quad\text{in probability}.              \tag{2}
\]
This gives all word lengths \(l=o(q^m)\). With \(k=\lfloor N/3\rfloor\), one can use \(m=\lceil\log_q l+\sqrt{k}\rceil\) under (1). For lengths depending on \(n\), take the maximum over \(D_N/3\le n\le D_N\) in choosing \(m\).

## 2. Why the cap helps

Use shifted tiles, as in [the one-count proof, §1](single_count.md). In \(W\), put \(S(t)=\sum_{x<t}W_x\) and \(P(t)=S(t)-1\). At depth \(j\) the tiles \([P^j(t),P^j(t+1))\), \(t\ge1\), partition the positive sites. The type is the seed digit and \(j\) entering colors. Shifted integration replaces a letter \(d\) with the opposite of the current color followed by \(d-1\) copies of that color, alternating the current color from one input letter to the next. A slot specifies a type and an offset. The slot determines the whole stopped word, with or without the cap. There are \(D_j\) slots, each with three lifts to the next depth.

Let \(P_j^*\) be fair independent bits on types and \(Q_j^*\) the law of the type containing a uniform slot. Write \(L_j\) for its length and \(X_j=L_j/q^j\). Then \(dQ_j^*/dP_j^*=X_j\). Under fair bits, \(X_j\) is a mean-one martingale in the first \(j\) bits. Its length is known and its last orientation is hidden. At depth zero the hidden bit is the seed. Each step multiplies \(X\) by a factor between \(2/3\) and \(4/3\).

**Length lemma.** Under the global hypothesis, the two families \(P_j^*,Q_j^*\) are uniformly absolutely continuous with respect to each other. Both \(X_j\) and \(1/X_j\) are tight under either family.

Indeed the fraction of distinct global stopped strings is \(E(1/H_N)\), bounded below away from zero for all large \(N\). For \(j=N-c\), the contribution to this fraction is bounded above by
\[
       D_N^{-1}+3^{-c}+E\min(Cq^c,X_j).
\]
This is (4) of the one-count proof. Starts with more than the cap left in their \(j\)-tile need only a \(j\)-slot. For the others count full slots over the final part of each \(j\)-tile. Choose a sufficiently large fixed \(c\). Dividing by \(Cq^c\) gives a constant \(\eta>0\) with \(E\min(1,X_j)\ge\eta\) for all \(j\), using concavity and the martingale property for earlier indices. A positive upper limit of the distinct fraction along any unbounded sequence already suffices here.

For the upper tail, (5) of the same proof with \(t=1,p=\eta\) bounds \(E X_j\log X_j\) uniformly. Its negative part is bounded by \(1/e\), so \(Q_j^*(X_j>A)=O(1/\log A)\). For the lower tail we give the details. After any history of \(i\le j\) bits,
\[
       E\big[\min(1,X_j/X_i)\mid\mathcal F_i\big]\ge\eta .          \tag{3}
\]
In fact the ratio is an average over letters in the current tile, each summand distributed as \(X_{j-i}\) under fair bits. Each letter is fair by the hidden orientation. Passing the preceding input permutes the remaining color lists, since one can solve successively for the entering colors. Now use concavity.

From a given history stop on first reaching \(X_s/X_i\le\eta/2\) by \(j\). These paths contribute at most \(\eta/2\) to (3), by conditioning at the crossing and bounding the minimum by \(X_j/X_i\). Thus the fair probability of no crossing is at least \(\eta/2\). Restart at each crossing relative to the new value. The number of crossings has tail bounded by \((1-\eta/2)^r\) at \(r\), and each crossing retains at least \(\eta/3\) of the previous starting value. This proves tightness of \(1/X_j\) under fair sampling. Truncating the densities in both directions proves the lemma.

## 3. From equal words to the distribution inside one tile

Discard site zero and the last incomplete \(N\)-tile, at cost at most \((1+2^N)/D_N\). Choose a uniform remaining site and denote its containing \(N\)-type by \(T\), with law \(\nu_N\). Each complete copy of the type supplies one copy of every slot in it. The number of such copies is bounded by \(H_N\) at every site of the type. Hence the observed slot law is uniformly absolutely continuous with respect to the uniform slot law by truncation and tightness. In particular
\[
                          \nu_N\prec Q_N^*\prec P_N^* .             \tag{4}
\]
Here \(\prec\) means that events whose probabilities on the right tend to zero have probabilities on the left tending to zero as well. This remains true on extending both laws by the same conditional random choice.

Undo \(k\) integrations of \(T\), obtaining a word of \(b=L_{N-k}(T)\) letters. These generate the \(k\)-tiles composing \(T\). Let \(c_v\) count the letters generating type \(v\), write \(p(v)=c_v/b\), and put
\[
        r(v)=2^{k+1}p(v),\qquad
        Z_i=E_p X_i(v)=\frac{X_{N-k+i}(T)}{X_{N-k}(T)}
        \quad(0\le i\le k).
\]
The length lemma and (4) give tightness of \(Z_i\) and \(1/Z_i\), uniformly for any index \(i\) fixed in advance or sampled independently. They also give tightness of \(D_k/L_N\), using \(D_k=O(q^N)\).

Within \(T\) the sampled site's \(k\)-type has law \(\widetilde p(v)=p(v)X_k(v)/Z_k\). Given such a \(v\), every offset occurs \(c_v\) times. These occurrences meet at most \(2+L_N/D_k\) aligned blocks. In any one block at most \(A\) of them can have local count at most \(A\), since they all have the same string. Hence
\[
 \Pr\{h_k\le A\mid T,v\}
       \le\frac{A(2+L_N/D_k)}{c_v}
       =\frac{A(1+2D_k/L_N)Z_k}{r(v)} .                           \tag{5}
\]
If the chosen type occurs several times, first condition on the particular copy, then average. The right side is common to all copies. It follows that \(r(v)\) is tight under the site law if \(h_k\) is tight. More generally \((m+1)\log^+ r(v)/k\to0\) in probability under (2). For any \(\epsilon>0\), apply (5) at \(A=\exp(\epsilon k/(2m+2))\) on the event \(r(v)>\exp(\epsilon k/(m+1))\), first bounding the tight multiplier.

**Changing to the letter counts.** Under \(P_N^*\) followed by sampling \(v\) according to \(p\), the marginal of \(v\) is exactly \(P_k^*\). Indeed \(b\) and the letter index can be fixed before revealing the orientation of the word of length \(b\). The permutation argument in (3) applies again. Thus \(1/X_k(v)\) is tight also under \(\nu_N p\), by (4). Under this law \(Z_k/X_k(v)\) is tight, and this is the density relative to \(\nu_N\widetilde p\). Consequently the same conclusions on \(r(v)\) hold under \(\nu_N p\).

## 4. Randomizing a short final segment of the type

Independently of \(T\) take \(i\) uniform on \(m,\ldots,k-1\). Let \(p_i\) be the distribution of the seed and first \(i\) colors under \(p\). Form \(q_i\) by keeping the first \(i-m\) bits of \(p_i\) and replacing the final \(m+1\) bits by independent fair bits.

First we claim \(\|p_i-q_i\|_{\rm TV}\to0\) in probability. Choose \(B\ge1\) depending on \(N\), with \((m+1)\log B/k\to0\), so that \(p(r>B)\to0\) in probability over \(T\). This follows by using a sequence of thresholds tending to zero sufficiently slowly for \((m+1)\log^+r/k\) under \(\nu_N p\), then applying Markov's inequality to the lost mass. On tiles with loss at most \(1/2\), trim these types and renormalize to obtain \(p'\). Its density relative to fair bits is at most \(2B\). With \(p'_i,q'_i\) obtained by the same operations as above, the entropy chain rule gives
\[
 E_i D(p'_i\Vert q'_i)\le
 \frac{m+1}{k-m}D(p'\Vert P_k^*)\le\frac{m+1}{k-m}\log(2B)=o(1).
\]
Indeed each bit's conditional loss from a fair bit is counted at most \(m+1\) times. Apply Pinsker's inequality. Both projection and randomization contract total variation, so restoring \(p\) adds at most twice the lost mass. This proves the claim.

Next,
\[
             \sum_u X_i(u)|p_i(u)-q_i(u)|\to0
                         \quad\text{in probability}.              \tag{6}
\]
For \(X_i\le A\), the bound is twice \(A\) times the previous total variation. For the tail observe that under \(P_N^*\) both \(p_i\) and \(q_i\) average to \(P_i^*\), by the marginal identity of §3. Thus under fair \(T\) and independent \(i\),
\[
  E\sum_{X_i(u)>A} X_i(u)(p_i(u)+q_i(u))
                    \le 2\sup_j Q_j^*(X_j>A)\longrightarrow0 .
\]
Markov's inequality and (4) transfer the small tail in probability to \(\nu_N\). No bound on an empirical second moment was used.

Write \(T_i\) for the entire tile obtained from \(T\) by undoing \(k-i\) integrations. Give **each** site in type \(u\) weight \(q^{-i}p_i(u)\), and record its depth-\(m\) slot. The total weight is \(Z_i\). After normalization this is precisely the slot distribution in \(T_i\). Repeating with \(q_i\) gives the uniform law \(U_m\) after normalization. In fact, at step \(i-m\) the length is known and the orientation is fair. The last \(m\) colors entering each letter are fair and independent of that letter by the permutation argument. Each letter therefore contributes the same expected mass to every \(m\)-slot. This includes \(i=m\), when the randomized seed is the letter.

For finite positive measures with masses \(z,z'>0\), the total variation distance after normalization is at most the sum of absolute differences before normalization divided by \(z\). This follows by changing the denominator and applying the triangle inequality for the sum norm. Now (6) and tightness of \(1/Z_i\) show that the distance \(\delta_m(T_i)\) of the observed \(m\)-slot distribution from \(U_m\) tends to zero in probability. The distance is bounded by one, so taking expectations gives
\[
            \frac1k V(T)=\frac1k\sum_{i=m}^{k-1}\delta_m(T_i)
                         \longrightarrow0
                 \quad\text{in probability under }\nu_N .        \tag{7}
\]

## 5. From precursors to actual prefixes

For clarity we spell out why the [overlap proof](two_samples.md) works with the shifted convention. Mark an output letter. As one moves up through successive integrations the marked letter is either the only child of a 1, the first child of a 2, or the second child of a 2. The choice specifies both parent and index. Given the bottom digit and these trits going up, reconstruct the slot going down. At each step the marked child's digit and index uniquely determine that letter's entering color, hence the entering color for the whole input. Consequently the digit and trits are independent and uniform for a uniform slot. Changing the bottom digit complements the output and preserves every distance from the uniform slot law used here.

Fix \(\lambda>0\). Call a site persistent if every nested tile containing it from depth \(m\) through \(N\) has distance \(\delta_m>\lambda\). For \(u\ge0\),
\[
       \Pr_{\rm slot}\{\text{persistent},\ V(T)\le u\}
                     \le\frac{1+u/\lambda}{k-m+1}.                \tag{8}
\]
Use \(N+k-m\) independent trits and examine the \(N\)-trit windows starting at \(0,\ldots,k-m\). The tests ignore the bottom digit. Given a first success at \(s\), each later success at \(t\) makes the overlapping window a nested tile of the later success and a precursor \(T_{k-(t-s)}\) of the first, up to complementation. The depths are at least \(m\). Each such success costs more than \(\lambda\) in a different summand of the first budget \(V\). Take expectations of the number of successes.

Choose \(u=o(k)\) slowly enough that \(\nu_N(V>u)\to0\) by (7). Then (8) and the slot comparison of §3 show that the fraction of persistent sites tends to zero. In any prefix of length \(n\le D_N\), discard site zero and the last partial \(N\)-tile. Subdivide each complete tile until its first distance at most \(\lambda\), or depth \(m\). The successful pieces give error at most \(\lambda n\) in counts for every event on \(m\)-slots. The remaining sites are persistent, giving \(o(D_N)\) error, uniformly in the prefix. For \(n\ge D_N/3\), divide by \(n\) and let \(\lambda\) decrease to zero.

Finally the uniform shifted slot law gives the canonical forward strings. One identification uses the [stopping correspondence](stopping_test.md), with each uncapped \(C_m\) of mass \(1/D_m\). Alternatively, sample the nested slots and read forward inside them. A slot determines the next \(l\) digits including its own except within the last \(l-1\) sites of its tile, of uniform probability at most \((l-1)/q^m\). Coupling the two slot laws therefore adds at most this much to their total variation distance for ordinary strings. Omitting the last \(l-1\) starts changes the distribution by at most \((l-1)/n\), and passing to \(K=1W\) changes at most one start after alignment. This proves the theorem.

## 6. Variants

* **No comparisons past the end.** Drop starts whose prescribed caps overrun their blocks. The discarded fraction is \(O(2^{-k}+2^{-N})\). In either partition, deleting a fraction \(\epsilon\) of starts can reduce the multiplicity by a factor greater than two on classes of total original mass at most \(2\epsilon\). Hence (1) is unchanged. The same argument works for (2). In the uncapped case one may use the worst possible length \(O(2^h)\) from the guard construction of the one-count proof.
* **Separate length input.** It suffices for the length lemma to know a positive upper limit for the number of distinct capped depth-\(j\) strings divided by \(D_j\) on some unbounded sequence of samples of \(D_j\) starts. They can be different samples from the global test. The counting bound in §2 uses only the number of starts and their slots. Given this input both tests may use uncapped strings. The global test may then use just the multiplicity of the enclosing complete shifted tile type. The [bounded comparison](stopping_test.md) also permits ordinary addresses in place of uncapped strings.
* **Different role of each test.** The global test transfers events of small uniform slot probability to the physical prefix. The local test bounds high concentrations within an individual tile by (5). Under (2) the local multiplicity may grow. A positive fraction of sites with small local counts alone would not give the trimming estimate used in §4. The earlier [half-depth criterion](stopping_test.md) uses such a fraction for fixed word frequencies by a different argument.
