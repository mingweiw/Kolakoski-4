# A local likelihood test for the Kolakoski sequence

17 December 2026 · Proposed proof for review

Let \(K=1W=122112122\ldots\), \(q=3/2\), \(D_j=2\cdot3^j\), \(k=\lfloor N/3\rfloor\). Use all \(D_N\) starts of the prefix of \(W\) of this length. Choose one of the starts uniformly. Count matches of a prescribed forward string, always including the chosen start.

* The global count \(M\) compares against all \(D_N\) starts, using height \(N\).
* The local count \(J\) compares only against the \(D_k\) starts in the block containing the chosen start, using height \(k\). The blocks start at multiples of \(D_k\).

At height \(h\) stop the string at the **first singleton** after \(h\) trimmed run derivatives. Take run lengths, dropping exposed singleton runs at both ends, until at most one digit remains. Include the length in testing equality. One can also cap the reading at **any** chosen positive number of digits, the same at all starts of that comparison. The read may extend beyond the sample.

**Theorem.** Suppose \(A=A_N,B=B_N\ge1\) and nonnegative integers \(m=m_N\) satisfy
\[
  \boxed{\qquad \Pr\{M>B\text{ or }J>A\}\to0,\qquad
                 B(m+1)(1+\log A)=o(N).\qquad}                    \tag{1}
\]
Then the ordinary frequency of twos in \(K\) tends to one half. In fact for every positive integer length \(w=o(q^m)\) the empirical distribution on words of length \(w\) converges in total variation to the canonical distribution, uniformly over prefixes of \(n\) starts with \(D_N/3\le n\le D_N\), in either \(W\) or \(K\). The proof controls the digit even if \(m=0\).

For instance, if \(J\) is tight, \(M=o_{\rm p}(N)\) suffices for the digit conclusion. If \(J\) and \(M/N^\alpha\) are tight for fixed \(0\le\alpha<1\), this also gives **all** \(\log(w+1)=o(N^{1-\alpha})\). Choose \(m\) on an intermediate scale, and then choose the two cutoffs slowly enough. The [earlier comparison](before_expansion.md) required an extra \(\log B\) in the parentheses and used a bounded multiple of \(q^k\) as the local cap. Here both readings may be uncapped.

For fixed windows the [later comparison](linear_counts.md) permits tightness of \(M/N\) when \(J\) is tight. The hypotheses on repetitions are open. In particular the proof does not estimate the two observed counts from the run equation alone. Section 5 gives a version with ordinary fixed-length strings at both scales.

## 1. Marking a letter before expansion

The two conventions used here are ordinary and shifted integration. At successive input digits alternate colors \(c=1,2\). A digit \(v\) gives \(v\) copies of \(c\) in the ordinary convention. In the shifted convention it gives \(3-c\) followed by \(v-1\) copies of \(c\). A depth-\(i\) type is the seed and the \(i\) entering colors. A slot specifies also a site in the final tile. In either convention there are \(D_i\) slots and each has three lifts to the next depth. The projection is to the enclosing smaller tile. See the [shifted](single_count.md) and [ordinary](plain_substrings.md) constructions.

Start with an infinite list of independent fair bits, beginning with the seed. Write \(T_j\) for the successive tiles and \(X_j=|T_j|/q^j\). The first \(j\) bits determine \(X_j\), leaving the orientation of \(T_j\) fair. The next length is the digit sum of \(T_j\), so \(X_j\) is a mean-one martingale for this filtration. Denote the uniform depth-\(j\) slot law by \(Q_j\). On types it has density \(X_j\) relative to fair bits and the site is uniform within the type.

Fix a depth \(s\ge1\). Each letter of \(T_s\) generates a growing tile of its own in the subsequent integrations. Its **inner list** begins with that letter and continues with the entering colors at its successive images. Call the original list the outer list. At time \(i\ge0\) reveal \(s+i\) outer bits. This determines the first \(i\) inner bits for every position of \(T_s\). At zero even the orientation of \(T_s\) is hidden, but its length is known.

For an inner prefix \(u\) of \(i\) bits let \(p_i(u)\) be the fraction of letters of \(T_s\) with that prefix. This is a fraction by **number of letters**. Write
\[
     Y_i(u)=\frac{\text{length of its depth-}i\text{ tile}}{q^i},
       \qquad Z_i=\frac{X_{s+i}}{X_s}=\sum_u p_i(u)Y_i(u).
\]
At depth \(i\) the last entering color is unnecessary for the length. For \(i=0\) use \(Y_0=Z_0=1\). The size-normalized frequency of a prefix is
\[
                         R_i=\frac{2^i p_i(u)}{Z_i}.              \tag{2}
\]
Equivalently if \(c\) letters have prefix \(u\), then \(R_i=3^i c/|T_{s+i}|\).

## 2. A likelihood ratio on the two lists

Consider the following two probabilities on the first \(s+i\) outer bits and \(i\) inner bits.

* For \(\mu_i\), choose the outer bits fairly and a uniform letter of \(T_s\). Reveal its inner prefix \(u\). Weight the outcome by \(X_s Y_i(u)\).
* For \(\pi_i\), take the two lists independently with respective densities \(X_{s+i}\) and \(Y_i\) relative to their own fair bits.

Both systems of probabilities are consistent in \(i\). For \(\pi\) this is the length martingale. For \(\mu\) keep the chosen index as well. Each new fair outer bit orients the current tile at that letter fairly because passing a fixed preceding word only changes the entering color by a known flip. This holds also for the seed of the inner list. Hence \(Y_i\) for this index is a martingale before forgetting the index. The starting weight \(X_s\) has mean one.

For a specified pair of prefixes, the ratio of the first probability to the second is exactly \(R_i\). Thus \(R_i\) is a likelihood martingale under \(\pi\), and \(1/R_i\) is a nonnegative supermartingale under \(\mu\). The latter need only be defined at positive likelihood. The inequality allows for continuations that are impossible under \(\mu\).

**Counting increases.** For each \(d\ge1,\ C\ge1,\ 0<\eta\le1/4\),
\[
     \sum_{i\ge d}\mu_i\{R_i\le C,\ R_i>(1+\eta)R_{i-d}\}
                \ \le\ \frac{18d}{\eta^2}\log(1+C).               \tag{3}
\]
Indeed set \(H_i=1+C/R_i\). On the indicated event \(H_i/H_{i-d}\le 1/(1+\eta/2)\). With \(t=H_i/H_{i-d}\), the conditional mean of \(t\) is at most one, so the expected drop in \(\log H\) dominates the expectation of \(t-1-\log t\). This is nonnegative everywhere and at least \((1-t)^2/2\ge\eta^2/18\) on the event. Telescope separately in each residue class modulo \(d\), using \(E_\mu\log H_j\le\log(1+C)\). This bound is uniform in the upper depth \(s\).

## 3. From a likelihood increase to slot discrepancy

Take \(a=s+b,\ b\ge m,\ i=b+1,\ d=m+1\). In a fixed oriented \(T=T_a\) a uniform site descends from some letter of \(T_s\). Its full inner type of depth \(b\) has \(i\) bits. Call the site bad if
\[
                           R_i>(1+\eta)R_{i-d}.                    \tag{4}
\]
All of these data are determined by the outer slot. In particular the length at the next step depends only on the current digits. Denote the bad fraction by \(f(T)\), the total variation between its depth-\(m\) slot distribution and \(Q_m\) by \(\delta(T)\), and its digit mean divided by \(q\) by \(g(T)=Z_{b+1}/Z_b\).

We claim
\[
             \delta(T)\le6(\eta+f(T)),\qquad
  \sum_{b\ge m} Q_{s+b}\{\text{bad},\,R_{b+1}\le C\}
                    \le \frac{27d}{\eta^2}\log(1+C).               \tag{5}
\]
For the first bound, split the \(i\) inner bits into a prefix \(u\) of \(b-m\) bits and a suffix \(z\) of \(d\) bits. Good sites come from letters satisfying
\[
    p_i(uz)\le (1+\eta)2^{-d}p_{b-m}(u)\frac{Z_{b+1}}{Z_{b-m}}.    \tag{6}
\]
Fix a target depth-\(m\) type. Each letter in the group \(u\) gives the same number \(q^{b-m}Y_{b-m}(u)\) of intermediate letters before the last \(m\) integrations. At any one of those offsets there is a bijection between \(z\) and the target type. The first bit orients the intermediate word, hence chooses the digit at that offset. The subsequent colors transported past its preceding word specify the remaining bits by a permutation. This includes \(b=m\).

At each offset use (6) for the unique suffix giving the target. Sum over offsets and groups. The number of good intermediate letters with that target is at most
\[
        (1+\eta)2^{-d}|T_s|q^{b-m}Z_{b+1}.
\]
Each supplies exactly one site at any specified target offset. Dividing by \(|T|=|T_s|q^b Z_b\) gives at most \((1+\eta)g(T)/D_m\) for any one slot. The extra factor \(g(T)\) is important here. Under \(Q_m\) the marked digit is fair, so
\(g(T)\le1+\delta(T)/q\).
For any event its excess probability is therefore bounded by
\(\eta+(1+\eta)\delta(T)/q+f(T)\). Since \((1+\eta)/q\le5/6\), taking the supremum proves the first bound.

For the second bound, under \(Q_a\) the outer bits have density \(X_a\), and the ancestor letter has conditional weight \(Y_b/Z_b\) relative to uniform letters of \(T_s\). Thus the joint weight on fair outer bits and a uniform letter is \(X_s Y_b\). The corresponding weight for \(\mu_{b+1}\) is \(X_sY_{b+1}\). The ratio is at most \(3/2\) since the next length factor is at least \(2/3\). Apply (3). This comparison uses only events determined by the two lists.

## 4. One fixed local measurement controls many resolutions

Use shifted tiles for the stated stopping rule and put \(s=N-k\). Average over
\[
          \lceil 3k/4\rceil\le b\le k,\qquad a=s+b .
\]
We have \(m\le3k/4\) eventually. At every \(a\le N\) the sample fraction of sites with \(M\le B\) and any specified depth-\(a\) slot event is at most \(B\) times its \(Q_a\) probability, setting site zero aside. Indeed a depth-\(N\) slot determines the global stopped string, so is used at most \(B\) times on these sites. Then project.

In each aligned \(D_k\)-block, any specified depth-\(b\) slot occurs among sites with \(J\le A\) at most \(3^{k-b}A\) times. This follows by lifting it to depth \(k\), where each slot determines the local observation. The proof needs no upper bound on the stopped length.

Fix a complete depth-\(a\) tile \(T\) of length \(L\ge D_k\). If a depth-\(b\) inner type occurs \(c\) times inside \(T\), the ratio at all its sites is
\[
                       R_{b+1}=\frac{D_b c}{L g(T)}.              \tag{7}
\]
This is (2) with \(p_{b+1}=c/|T_s|\). For any given offset in the type, at most
\[
              (2+L/D_k)3^{k-b}A\le3LA/D_b
\]
of the \(c\) occurrences can have \(J\le A\). Thus if \(R_{b+1}>C\), their fraction is at most \(9A/(2C)\) since \(g(T)\ge2/3\). Summing across offsets, types and tiles costs at most that fraction of the sample. Complete tiles with \(L<D_k\) and \(M\le B\) cost at most \(B D_k/q^a\) by counting all slots of short types. This is exponentially small uniformly in the band because \(a\ge N-k/4,\ q^{11/4}>3\) and \(B=o(N)\).

Let \(\Delta_m\) be the largest absolute error for any depth-\(m\) slot event on any prefix through \(D_N\), relative to length times its \(Q_m\) probability, divided by \(D_N\). Give the first site any slot. At each \(b\), sum (5) over the complete tiles. The incomplete tile and site zero cost at most \((1+2^N)/D_N\). Bound bad sites by the costs above and the global domination of the event in the second part of (5). Averaging over \(b\) yields
\[
 \Delta_m\le o(1)+6\left[
   \eta+\Pr\{M>B\text{ or }J>A\}
      +\frac{9A}{2C}
      +\frac{108Bd\log(1+C)}{k\eta^2}\right].                     \tag{8}
\]
Use \(C=FA\) with fixed \(F\ge1\). Take \(N\to\infty\), then increase \(F\) and decrease \(\eta\). Condition (1) gives \(\Delta_m\to0\).

In a prefix of at least \(D_N/3\) starts the total variation error for slots is at most \(3\Delta_m\). This gives the digit claim directly. For a window of \(w\) digits a matched slot specifies the window except possibly at the last \(w-1\) offsets. Their uniform probability is at most \((w-1)/q^m\). Use the canonical uniform-slot law in either convention as in [the two-count proof](two_blocks.md). Omitting windows crossing the end changes at most \(w-1\) sites, and restoring the initial 1 changes at most one. This proves the assertions at all prefix lengths.

## 5. Ordinary strings at both scales

In this version compare fixed numbers of digits without differentiating. Let \(S(t)\) be the sum of the first \(t\) digits of \(W\), and \(T_{N,h}=\min\{t:S^h(t)\ge D_N\}\). For both \(h=N,k\) take length
\[
        l_h=\min\big(\lfloor q^h\rfloor,\lceil D_N/T_{N,h}\rceil\big).
\]
The counts refer to the same global and local regions as before. **Theorem (1) holds unchanged for these two ordinary counts.** Either length can be any positive integer with \(l_h\le C_0 q^h\) and \(l_hT_{N,h}\le C_0D_N\) for a fixed \(C_0\). The second condition uses the sample of size \(D_N\) even at the local height.

To prove it, fix \(t\ge1\) and at depth \(h+t\) discard the final \(l_h\) sites of each ordinary tile at both scales. Their total sample fraction is \(O(C_0(3/4)^t)+o(1)\) by the [ceiling inverse estimate](plain_substrings.md), since \(T_{N,h+t}\le(3/4)^t T_{N,h}+6\). Each retained slot of that depth specifies the requested ordinary string.

Use the original band of \(a,b\) and the likelihoods for ordinary integration. Outside the discards, the global bound becomes \(3^t B\) by lifting to \(N+t\). The count in each block at depth \(b\) is bounded by \(3^{k+t-b} A\) by lifting to \(k+t\). Hence the local bound uses \(3^t A\). With these two replacements the proof of (8) applies, including the discards in the tail term. For fixed \(t\) condition (1) is preserved. Let \(N\to\infty\) and then \(t\to\infty\). This proves the ordinary version.

For the earlier measurements with \(l_k=\lfloor q^k\rfloor\) regardless of \(T_{N,k}\), one recovers the [previous rate](before_expansion.md) as well. Instead of the local discards just made, use depth \(k+j\) with \(j=\lceil\log_q B\rceil+t\), eventually at most \(N\). The uniform slot fraction of the last \(l_k\) positions is at most \(q^{-j}\). To apply global domination here, keep the global extra depth fixed at \(t_0\), so the sample cost is at most \(3^{t_0} q^{-t}\). Replace \(A\) by \(3^j A\) and \(B\) by \(3^{t_0}B\) in (8). For fixed \(t_0,t\) the needed growth condition is now \(B(m+1)(1+\log A+\log B)=o(N)\). Increase \(t\) first and then \(t_0\). Without controlling the local endpoint the improved ordinary-string rate has not been shown by this argument.

## 6. Finite verification

The [checker](verify_local_likelihood.py) enumerates both types of integration. It tests consistency of the joint laws by summing all children of each pair of list prefixes, including impossible pairs. It also compares the conditional ratios to counts from literal intermediate words, the slot error to the bound with \(g(T)\), and the truncated increases to a telescoping estimate. These are finite checks of the reductions, with no inference to an asymptotic count bound.
