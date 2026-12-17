# A linear global count and a tight local count suffice

17 December 2026 · Proposed proof for review

Let \(K=1W=122112122\ldots\), \(q=3/2\), \(D_h=2\cdot3^h\), and \(k=\lfloor N/3\rfloor\). Choose a uniform start among the first \(D_N\) sites of \(W\). Compare forward strings, including the chosen start in each count.

* Count \(M\) matches at depth \(N\) among all \(D_N\) starts.
* Count \(J\) matches at depth \(k\) among the \(D_k\) starts of the chosen site's block. The blocks begin at multiples of \(D_k\).

At depth \(h\) stop the string the first time \(h\) trimmed run derivatives leave a single digit. A derivative lists run lengths and drops the exposed singleton runs at the two ends. Equality includes length. Either reading can also have any fixed positive cap for that experiment, applied at every start. Only the starts have to lie in the sample.

**Theorem.** Suppose \(M/N\) and \(J\) are tight. That is,
\[
       \boxed{\qquad
       \lim_{A\to\infty}\limsup_{N\to\infty}
            \Pr\{M>AN\ \text{or}\ J>A\}=0 .
       \qquad}                                                     \tag{1}
\]
Then **every fixed word has its canonical ordinary frequency** in \(K\). In particular the density of twos tends to \(1/2\).

This permits a global count of order \(N\), even when the local observation is at just one height. The [likelihood test](local_likelihood.md) previously required \(M/N\to0\) in probability for this conclusion with tight \(J\). The [band estimate](likelihood_bands.md) allows each site to choose both comparison intervals and gives a summability statement for larger global counts. We do not have a proof of (1) for the classical sequence.

The theorem holds also for the two ordinary fixed-length comparisons in §5 of that test. At depth \(h=N,k\) compare the next
\[
 l_h=\min\big(\lfloor q^h\rfloor,\lceil D_N/T_{N,h}\rceil\big),
 \qquad T_{N,h}=\min\{t:S^h(t)\ge D_N\},\quad S(t)=\sum_{x<t}W_x .
\]
The exponent on \(S\) means iteration. This version uses no run derivatives.

## 1. The two possibilities for a tile statistic

Use shifted integration for the stopped experiment and ordinary integration for the fixed-length experiment. In either case fix \(m\ge0\) and an event \(E\) of depth-\(m\) slots. A slot is a tile type with a specified site. Types give the seed and entering colors. Write \(Q_j\) for the uniform law on the \(D_j\) slots of depth \(j\). If \(j\ge m\), let \(F_j\) be the fraction of sites of a \(j\)-tile whose depth-\(m\) slots belong to \(E\), and put
\[
             p=Q_m(E),\qquad V_j=E_{Q_j}(F_j-p)^2 .
\]
Thus \(F_j\) is a function of the oriented type, with values in \([0,1]\). Write \(F_l\) inside a larger tile for the statistic of the enclosing depth-\(l\) subtile at the mark. Projection of a uniform slot gives a uniform slot. Averaging over the sites of the larger tile gives
\[
       E_{Q_j}F_j=p,\qquad
       E_{Q_j}(F_l-F_j)^2=V_l-V_j\qquad(m\le l\le j).              \tag{2}
\]
In particular \(V_j\downarrow V\ge0\).

If \(V=0\), local tightness is enough. Indeed let \(\Delta_E\) denote the largest absolute count error for \(E\) on a prefix of at most \(D_N\) starts, divided by \(D_N\). Omit site zero in the shifted case and omit the last incomplete \(k\)-tile. The error on complete tiles is bounded by the sample average of \(|F_k-p|\). In any one block, sites with \(J\le A\) use a given \(k\)-slot at most \(A\) times since that slot specifies the stopped reading. Average this domination over the blocks to get
\[
             \Delta_E\le (1+2^k)/D_N+\Pr\{J>A\}+A\sqrt{V_k}.       \tag{3}
\]
The prefix may stop inside a comparison block. The domination uses the whole block on the right. Let \(N\) and then \(A\) tend to infinity.

For \(V>0\), two nested tile lists share information at many different integration steps. We will show that their joint probability typically exceeds the product of their separate probabilities by an exponential factor. This will reduce the cost of the likelihood test by a factor tending to zero.

## 2. Two lists read from uniform trits

Number trits in expansion order, starting at the top. For any \(j\), the first \(j\) uniform independent trits specify a list of \(j\) bits with probability equal to its depth-\(j\) length divided by \(3^j\). These bits give the seed and the first \(j-1\) colors. The remaining information is a uniform position at depth \(j\).

More explicitly a trit selects the only child of a digit 1, or the first or second child of a digit 2. It gives the digit of the mark before expansion and which child to follow. The next trit gives the new digit, so the unique entering color is determined by the preceding letters and the choice of child. This is true in the shifted convention too, where the first child uses the opposite color. Conversely the list and final position recover the trits by following parents. Dropping the first \(s\) trits gives the inner list at the chosen descendant, with colors corrected for the preceding letters.

Let \(\mu_i\) be the law of the pair of lists from \(s+i\) trits and their last \(i\) trits, with \(s\ge1\). Let \(\pi_i\) be the law of independent lists with the same marginals. This is precisely the pair in the [likelihood test](local_likelihood.md). Indeed, if \(c\) of the letters at depth \(s\) have the given inner prefix and its depth-\(i\) length is \(l\), then the number of possible positions in the outer word giving this pair is \(cl\). If the outer length is \(L\), we have
\[
      \mu_i=\frac{cl}{3^{s+i}},\qquad
      \pi_i=\frac{Ll}{3^{s+2i}},\qquad
      R_i=\frac{\mu_i}{\pi_i}=\frac{3^i c}{L}.                     \tag{4}
\]
These formulas refer to probabilities of individual pairs. The two systems are consistent as \(i\) increases.

For \(r\le i\), the first \(r\) inner bits expose the oriented tile of depth \(r-1\), and the first \(s+r\) outer bits the tile of depth \(s+r-1\). Call their statistics \(I_r,O_r\) when \(r>m\). Under \(\mu_i\) the mark in the larger of these tiles has the uniform slot law **multiplied by its marked digit divided by \(q\)**. In fact the last trit allows one continuation at a 1 and two at a 2. Thus (2) gives
\[
      E_{\mu_i}(I_r-O_r)^2
           \le \tfrac43(V_{r-1}-V_{s+r-1})
           \le \tfrac43(V_{r-1}-V).                              \tag{5}
\]
The bound tends to zero uniformly in \(s\). The digit tilt is necessary even at the last observation \(r=i\).

## 3. A test with fresh positions

**Lemma.** If \(V>0\), there is \(c_*>0\), depending only on the fixed statistic and convention, such that
\[
           \lim_{i\to\infty}\ \sup_{s\ge1}
                  \mu_i\{R_i\le e^{c_*i}\}=0 .                     \tag{6}
\]

Given the inner list, choose a **fresh** uniform position at depth \(i\) and recover the \(i\) associated trits. Apply this same probability kernel to both experiments, independently of everything else given the inner list. The likelihood ratio remains \(R_i\). In either experiment the fresh trits are independent and uniform in their marginal law. Under \(\pi_i\) they are also independent of the outer list.

Fix \(l\ge m\). For \(r>l\) let \(G_{r,l}\) be the statistic at depth \(l\) computed from the last \(l+1\) of the first \(r\) fresh trits. For each \(r\), this is the lower statistic in a nested pair with \(I_r\) in the fresh experiment. The same calculation as (5) gives
\[
      E(I_r-G_{r,l})^2\le \tfrac43(V_l-V).
\]
We need a bound in probability for its average with **fixed** \(l\). For any \(b\ge l\), replace \(I_r\) by \(G_{r,b}\) when \(r>b\). The expected change in each squared difference is at most \(2\sqrt{\tfrac43(V_b-V)}\) by (2) and the digit tilt. For fixed \(b\), the average of \((G_{r,b}-G_{r,l})^2\) over \(b<r\le i\) converges in probability to its expectation, at most \(\tfrac43(V_l-V_b)\). Indeed within each residue class modulo \(b+1\) these variables are independent and identically distributed. Ignore the first \(b\) terms at cost \(O(b/i)\), take \(i\to\infty\), then \(b\to\infty\) using Markov's inequality for the replacement error. For any fixed \(\epsilon>0\) we obtain
\[
       \Pr\left\{\frac1{i-l}\sum_{r=l+1}^i (I_r-G_{r,l})^2
                  >\tfrac43(V_l-V)+\epsilon\right\}\to0 .         \tag{7}
\]

Choose \(l\) so large that \(\tfrac43(V_l-V)<V/16\). Test for the event
\[
                 H=\left\{\frac1{i-l}\sum_{r=l+1}^i
                              (O_r-G_{r,l})^2\le V/3\right\}.
\]
Under \(\mu_i\) the probability of \(H\) tends to one uniformly in \(s\). Use (5), Cesàro averaging and Markov's inequality for \(O_r-I_r\), then (7) and the square of a sum bound.

Under \(\pi_i\) condition on the outer list. Each \(O_r\) is then fixed. The expectation of \((O_r-G_{r,l})^2\) is at least \(\tfrac23 V_l\ge\tfrac23V\), since the tilt is at least \(2/3\) and the untilted variance is \(V_l\). If \(H\) holds, some residue class modulo \(l+1\) has average at most \(V/3\). The variables in that class are independent, bounded between zero and one. Hoeffding's inequality gives
\[
         \pi_i(H)\le(l+1)\exp\left(-\frac{2V^2}{9}
                              \left\lfloor\frac{i-l}{l+1}\right\rfloor\right)
\]
for all sufficiently large \(i\). Thus \(c_*=V^2/(9(l+1))\) works, by bounding the joint probability of \(H\) and \(R_i\le e^{c_*i}\) by \(e^{c_* i}\pi_i(H)\). This proves (6).

## 4. Restarting the likelihood bound

Let \(C\ge1\) be fixed. By (6),
\[
           h_{s,i}(C)=E_{\mu_i}\log(1+C/R_i)\longrightarrow0        \tag{8}
\]
uniformly in \(s\). Indeed \(E_{\mu_i}(1/R_i)\le1\). On any event of probability \(u>0\), Jensen bounds the contribution by \(u\log(1+C/u)\). Apply this on the exceptional event in (6) and bound the rest directly.

Put \(d=m+1\), \(b_0=\lceil3k/4\rceil\), \(s=N-k\), and \(0<\eta\le1/4\). At depth \(s+b\), \(b_0\le b\le k\), call a uniform slot bad if \(R_{b+1}>(1+\eta)R_{b+1-d}\), as in the likelihood test. Its truncated bad probabilities satisfy
\[
 \sum_{b=b_0}^k Q_{s+b}\{\text{bad},\ R_{b+1}\le C\}
    \ \le\ \frac{27}{\eta^2}
          \sum_{i=b_0+1-d}^{b_0}h_{s,i}(C)=o(1).                 \tag{9}
\]
For clarity, the reciprocal likelihood is a supermartingale under the joint laws. For \(H_j=1+C/R_j\), the ratio \(t=H_j/H_{j-d}\) has conditional mean at most one. On a truncated bad pair \(t\le1/(1+\eta/2)\), hence \(t-1-\log t\ge\eta^2/18\). The expected drop in \(\log H\) pays this cost. Sum in each residue class beginning just **before the band**, and use the factor \(3/2\) for removing the digit tilt. This is the argument of (3)–(5) in the preceding proof with a later start.

To apply (9), fix \(A\ge1\) and restrict to \(J\le A,\ M\le AN\). At every depth \(s+b\le N\) the global observation on the retained sites gives domination by \(AN Q_{s+b}\). For each complete tile of length \(L\ge D_k\) the fraction with \(J\le A\) and \(R_{b+1}>C\) is at most \(9A/(2C)\). Indeed a given depth-\(b\) slot is used at most \(3^{k-b}A\) times per block on these sites. There are at most \(2+L/D_k\) blocks meeting the tile. For a type with \(c\) copies, \(R_{b+1}=D_b c/(Lg)\), where \(g\ge2/3\) is the next length factor divided by \(q\). Divide the slot bound by \(c\) and sum over types and offsets. Shorter complete tiles with \(M\le AN\) cost at most \(AN D_k/q^{s+b}=o(1)\) by counting their slots.

Use the tile variation estimate \(6(\eta+\text{bad fraction})\) from the [likelihood comparison](local_likelihood.md). Average over \(b\). The contribution of (9) after global domination is \(AN\,o(1)/(k-b_0+1)=o(1)\). The incomplete tile costs at most \(2^N/D_N\), and site zero at most \(1/D_N\). Therefore
\[
       \limsup_N\Delta_E\le 6\left[
          \eta+\limsup_N\Pr\{M>AN\text{ or }J>A\}
                           +\frac{9A}{2C}\right].                 \tag{10}
\]
Let \(C\) increase for fixed \(A\), then \(A\) increase and \(\eta\) decrease. This proves the assertion for \(E\) in the second case also.

For ordinary readings discard the last \(l_h\) sites of every depth-\((h+t)\) tile for \(h=N,k\), with \(t\) a fixed positive integer. The cost is \(O((3/4)^t)+o(1)\) by the [inverse prefix bound](plain_substrings.md). Each remaining slot at the increased depth determines its reading. In both (3) and the proof of (10), lifting slots therefore multiplies the relevant domination bounds by at most \(3^t\). All vanishing estimates still hold at fixed \(t\). Include the discards in the tail probability and finally send \(t\to\infty\). This also permits any two lengths with \(l_h=O(q^h)\) and \(l_h T_{N,h}=O(D_N)\).

For each fixed \(m\) there are finitely many slot events. The conclusions give uniform convergence in total variation on prefixes with at least \(D_N/3\) starts. A fixed window of length \(w\) is read within a matched tile except on a set of uniform slots of mass at most \((w-1)/q^m\). Let \(m\to\infty\) after taking the prefix limit. This gives the canonical word probabilities by the [uniform slot construction](two_blocks.md). Restoring the initial 1 changes any fixed word count by at most a bounded amount.

## 5. Scope and checks

The proof uses no assumption that the canonical law is ergodic. If some fixed slot statistic has \(V>0\), (6) applies to the likelihood of the lists themselves. Consequently (9) helps with other tests too. For example, in this case the growing-length test of the preceding paper works with \(B(m+1)(1+\log A)=O(N)\) in place of little-oh, provided \(m=o(N)\), \(\log A=o(N)\) and the two cutoff tails vanish. Indeed put \(C=FA\) with fixed \(F\). The same Jensen estimate gives \(h_{s,i}(C)=o(1+\log C)\) uniformly for \(i\) in the band including its preceding \(d\) indices. Thus the sum in (9) is \(o(d(1+\log A))\), as needed. This last extension for growing lengths uses the positive limiting variance assumption.

The [rational verifier](verify_linear_counts.py) constructs the trit maps for both conventions, including the tilted marginal and the joint list law. It compares the original and fresh positions, checks the nested variance identity and tests the common-kernel likelihood formula on finite trees. The checks do not decide the two count tails in (1).
