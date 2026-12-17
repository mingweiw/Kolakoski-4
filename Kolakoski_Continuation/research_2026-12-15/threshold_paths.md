# Information in the successive prefixes of one canonical row

16 December 2026

Fix the origin of a bilateral row \(x\) sampled from the canonical law \(\rho\). All the observations here are at **that same origin**, with the observed length increasing. Let \(H_n,e_n\) be the number of trimmed derivatives of \(x[0:n]\) to reach length at most one, and the length there. Recall
\[
      Z_n(x)=1/\rho[x[0:n]]=2^{e_n}3^{H_n},\qquad q=3/2 .
\]
Write \(P(n)\) for the size of the full smooth language and \(\gamma=\log 3/\log q\). Call the length process regular if the normalized length in fair integrations has a positive almost sure limit. This condition has several [equivalent forms](regularity.md). It is open.

## 1. A law across scales

**Theorem.** On one event of \(\rho\)-probability one the following statements hold.

* In the regular case, for every \(z>0\) the empirical law across \(1\le j\le k\) of
\[
               (H_{\lfloor z q^j\rfloor}-j,\ e_{\lfloor z q^j\rfloor})
\]
converges in total variation as \(k\to\infty\) to the same probability law as the limit in distribution under \(\rho\) at these lengths. Ignore initial zero lengths. Its mass at \((r,e)\) is \(p_e(z/q^r)\) in the [explicit profile](profile_corners.md).
* In the other case \(H_{\lfloor zq^j\rfloor}-j\) tends to \(-\infty\) in natural density over \(j\), for every \(z>0\). For each fixed integer \(b\), the fraction of indices with this difference at least \(b\) tends to zero.

The conclusions allow any lengths \(n_j\) with \(n_j/q^j\to z>0\), including choices after observing the row. More generally, for the first-passage lengths
\[
              K_j(c)=\min\{n:Z_n>c\,3^j\},\qquad c=1,2 ,
\]
the empirical distributions of \(K_j(c)/q^j\) converge. In the regular case the limiting distribution functions are continuous and given by (2) of [the decision theorem](decision.md) with the limiting length variables. In the other case both distributions escape to infinity. The proof also gives joint empirical limits for any fixed finite list of these observations at fixed shifts of \(j\).

**Consequence for the two sampling laws.** Consider the classifier deciding for uniform when \(Z_n>P(n)\). If \(P(n)=O(n^\gamma)\), at each family of crossings \(N_j(c)\) in [the decision theorem](decision.md), the decision on the single row switches from uniform to canonical between \(N_j(c)-1\) and \(N_j(c)\) with natural frequency \(J_c>0\) over the heights \(j\). The reverse switch has frequency zero. If \(P(n)/n^\gamma\) is unbounded, the frequency of either kind of switch at those crossings is zero.

In the bounded case regularity follows from [the inverse-moment comparison](weak_tails.md). The two consecutive lengths have the same limiting ratio to \(q^j\). They straddle exactly one level for every large \(j\). For large \(j\) the event that \(Z_{N_j(c)-1}=c3^j\) has empirical frequency \(J_c\) by the theorem. The fixed tail \(Z>c3^j\) can change in that step only with density zero, by continuity of the limiting threshold distribution and the two common ratios. This proves the first assertion. In the unbounded case \(P(n)/n^\gamma\to\infty\), so \(N_j(c)/q^j\to0\). The probability in empirical time of exceeding even the preceding likelihood level tends to zero at these lengths by the threshold limit and the absence of mass at zero. This proves the second assertion.

These statements use vertical sampling in one canonical row. They do not say that the particular row beginning \(221121\) is typical.

## 2. How to locate the first passage

Work on the two-sided independent trit space of [the tilted construction](tilted_path.md). At time \(i\) the marked row \(x_i\) has digit \(A(t_i)\), with ancestor trits \(t_{i-1},t_{i-2},\ldots\). The expansion from row \(i\) to row \(i+1\) starts the run of site \(p\ge0\) at
\[
     s_i(p)=-d(t_i)+\sum_{r=0}^{p-1}x_i(r)
\]
in coordinates relative to the next mark, where \(d\) is its child offset. Let \(p_i(b)\) be the index of the parent run of child \(b\ge0\). All marked rows have law \(\widehat\rho\) with density \(x(0)/q\) relative to \(\rho\). These two laws are equivalent. For the probability of any event involving \(Z_n\) alone they agree exactly, since \(Z_n\) is unchanged by global complementation and \(\rho\) is symmetric.

First observe \(x_j\), and use \(j\) derivatives back toward \(x_0\). For a window \([a,b)\) of at least two sites, the first and last retained parent indices are \(p_i(a+1)\) and \(p_i(b-2)\), inclusive. An inverted range is empty. This is precisely the removal of an exposed singleton at either end. Define
\[
        a_j=0,\qquad a_i=p_i(a_{i+1}+1)
                           \quad (i=j-1,\ldots,0).
\]
For \(Z_n(x_j)>3^j\) at least one site must survive \(j\) derivatives. For \(Z_n(x_j)>2\cdot3^j\) at least two must survive. To find the least possible rightmost site set
\[
        h_0=a_0+c-1,\qquad h_{i+1}=s_i(h_i)+1
                                  \quad (0\le i<j).
                                                                  \tag{1}
\]
Then \(K_j(c;x_j)=h_j+1\). Indeed keeping the parent \(h_i\) requires \(b-2\ge s_i(h_i)\), and the first retained run starts no earlier than \(a_{i+1}\). Thus the minimum child window used in this recursion always has length at least two, including when \(c=1\).

As the horizon \(j\) increases, \(a_0\) is nondecreasing, by monotonicity of each \(p_i\) and \(p_j(1)\ge0\). All the \(a_i\) lie in \([0,3]\), since \(s_i(4)\ge5\) by the lack of triples. For the latter inequality the first parent has at least one child at or to the right of the mark, and the next three parents supply at least four. Thus the starting index \(h_0\) eventually stabilizes in \(\{0,\ldots,4\}\).

## 3. A limit with the top level held fixed

Use the forward word \(v_j\), its length \(L_j\), and mark \(r_j\) of [the offset theorem](ray_offsets.md), starting in row 0. First assume regularity. The law of its seed and infinite color list is absolutely continuous relative to fair choices since \(M_j=L_j/q^j\) converges in mean. Hence \(L_j/q^j\) has a finite limit and \(r_j/q^j\) converges by the uniform coordinate theorem.

Look at the forward ray starting from site zero in row 0 and all its expansions. In row \(i\) this ray starts at coordinate \(-r_i\). In its own coordinates the index \(b_i=h_i+r_i\) satisfies
\[
         b_{i+1}=1+\text{sum of the first }b_i
                            \text{ digits of the expanded ray at time }i .
\]
The prefix before this index evolves by integrating and appending one site on the right. The new last color is fixed by the entering color and the parity of the old prefix length. This includes the empty starting prefix. For each **fixed** starting word of length at most four, \((b_i+2)/q^i\) is a nonnegative martingale from step 1 on under fair colors, using the information just before the final color is selected. Indeed a complementary pair has average digit sum \(q b_i\), and \(q b_i+1+2=q(b_i+2)\). Almost sure convergence holds simultaneously for all these finitely many words, hence also under the tilted law. No independence of the chosen starting word and the color list is needed. Stabilization in (1) now proves
\[
                K_j(c;x_j)/q^j\longrightarrow W_c(t)
                                    \quad\text{almost surely}.       \tag{2}
\]

The law of the left side is determined by (2) in [the decision theorem](decision.md). At each positive real argument its distribution function tends to the indicated continuous formula, by mean convergence of the padded lengths. Both limiting lower hinges vanish at zero, so there is no atom at zero. Equivalently the two tails in that formula increase from zero to one as the argument goes from zero to infinity, by the finite means 4 and 5 and the coupling. This identifies the distribution in (2).

If regularity fails, \(L_i/q^i\to\infty\) almost surely under the tilted law by the [likelihood dichotomy](regularity.md). The distance to the right end of the forward tile divided by \(L_i\) tends to \(1-U>0\) almost surely by [the offset theorem](ray_offsets.md). A window with \(H_n\ge j\) must contain a cut strictly inside at height \(j-1\), since at least two sites survive \(j-1\) derivatives. Hence its length exceeds the number of sites from the mark through the right end of that enclosing tile. For \(x_j\) this is the forward construction started one step later, at \(x_1\). Applying the same two almost sure facts there proves (2) with \(W_c=\infty\).

## 4. Return to the fixed physical origin

Write \(S\) for the shift advancing trit time. If \(F_j(t)=K_j(c;x_j)/q^j\), then \(K_j(c;x_0)/q^j=F_j(S^{-j}t)\). At any rational \(z>0\) apply the ergodic theorem for \(S^{-1}\) to
\[
        \sup_{j\ge m}\left|
          {\bf1}_{F_j\le z}-{\bf1}_{W_c\le z}\right|.
\]
Its expectation tends to zero as \(m\to\infty\), by (2) and the absence of an atom at \(z\). It bounds the limsup error in the desired empirical average for each \(m\). Apply the ergodic theorem also to \({\bf1}_{W_c\le z}\). Countable intersection and monotonicity give all real thresholds and moving thresholds with a common limit. For finitely many shifts \(j+r\) use the same argument for products, with factors \(W_c(S^{-r}t)\) in the stationary limit. The limiting distribution of the thresholds is therefore also a joint limit for those shifts. The mark at time zero has a law equivalent to \(\rho\), as required.

Finally the successive possible values of \(Z_n\) are \(3^i,2\cdot3^i\) in order. Differences of the fixed-tail frequencies yield the specified class probabilities. In the regular case these add to one, so coordinate convergence is convergence in total variation on the countable class set. With infinite thresholds all of the fixed tails tend to zero. This proves the theorem.

## 5. The leading exponent for every window through the origin

There is a related unconditional strengthening of the [centered dimension theorem](../background/985.md). For \(\rho\)-almost every row \(x\) with horizontal component \(e\), uniformly over **all** intervals \(I\) of \(n\) sites containing the origin,
\[
 \frac{-\log \rho[x_I]}{\log n}\longrightarrow\frac{\log3}{\chi},
 \qquad
 \frac{-\log e[x_I]}{\log n}\longrightarrow
                   1+\frac{(1-p)\log2}{\chi} .
\]
Here \(p\) is the split-parent probability in that theorem, \(\chi=\log q+J\). In particular the number of trims of every such window divided by \(\log n\) tends to \(1/\chi\).

For either stationary law use the almost sure centered result with its constant exponent \(s\). For \(e\) disintegrate first. Every such interval lies inside \([-n,n]\), giving the upper information bound. For the reverse bound, mark a center as bad if **any** radius \(k\ge m\) gives centered information below \((s-\epsilon)\log k\). The probabilities of these decreasing bad sets tend to zero. By the two-sided ergodic theorem their upper densities in \([-n,n]\) therefore tend to zero as \(m\to\infty\), almost surely, also in the nonergodic case by conditional monotone convergence. Choose \(m\) making this density less than \(1/10\). The central half of each \(I\) contains a good center for all large \(n\), and its radius-\(\lfloor n/5\rfloor\) window fits inside \(I\). The information of \(I\) bounds that of the subwindow by stationarity. Let \(\epsilon\) decrease to zero.

[Literal checks](verify_thresholds.py) verify the first-passage algorithm and the forward probability identities using the actual words.
