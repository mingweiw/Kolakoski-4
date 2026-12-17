# Estimating the canonical speed by counting ordinary matches

17 December 2026 · Proposed proof for review

At a uniform starting site in a list of \(D_N=2\cdot3^N\) sites of smooth rows, write \(m_l\) for the number of starts with the same next \(l\) digits, including the chosen site. In the classical application take the first \(D_N\) starts of \(W=221121\ldots\) with their actual continuations. Let \(M_N\) count the occurrences in this list of the chosen site's depth-\(N\) address. Write (G) for tightness of \(M_N\) as \(N\to\infty\). No independence between starts is assumed.

Set \(q=3/2,\ L_N=\lfloor q^N\rfloor,\ b=\log3\). The canonical growth rate is \(\chi=\log q+J\) in the notation of [the speed theorem](speed.md). Here \(J\ge0\) vanishes exactly when almost every horizontal ergodic component of the canonical law has digit mean \(q\).

## 1. A uniform limit over all lengths

**Theorem 1.** Under (G),
\[
     \boxed{\quad
     \sup_{l\ge1}\left|\frac{\log m_l}{N}
                -b\left(1-\frac{\log l}{N\chi}\right)_+\right|
                       \longrightarrow0
               \quad\text{in probability and in mean}.\quad}       \tag{1}
\]
In particular \((\log m_{L_N})/N\to bJ/\chi\). The limit concerns the logarithm of the count at a **uniform site**. Taking the logarithm after averaging can give a different result because small sets of very high counts can dominate that average.

To prove the assertion, denote by \(H_l\) the height of the \(l\)-digit prefix. The [uniform count estimate](match_all.md#3-the-probability-of-a-match-as-a-reference-scale) gives
\[
             \sup_{l\ge1}\big|\log m_l-b(N-H_l)_+\big|=O_{\Pr}(1).   \tag{2}
\]
Indeed \(\rho[w_l]=3^{-H_l}2^{-e_l}\), where \(e_l=0,1\). The positive part reflects the count of at least one.

The whole sequence \(\min(H_l,N)\), including all \(l\) after its first attainment of \(N\), is determined by the stopping word \(C_N\) of height \(N\) ending in a singleton under differentiation. For any event \(E_N\) in this field, the five-address comparison gives, for every \(B>0\),
\[
                 \mu_N(E_N)\le\mu_N(M_N>B)+5B\rho(E_N),           \tag{3}
\]
where \(\mu_N\) denotes empirical sampling. Each \(C_N\) cell has canonical mass \(1/D_N\). Thus (G) carries every sequence of events of vanishing canonical probability to events of vanishing empirical probability.

At a [fixed canonical origin](threshold_paths.md), \(H_l/\log l\to1/\chi\) almost surely. This implies
\[
        \sup_{l\ge1}\left|\min(H_l,N)-\min((\log l)/\chi,N)\right|
                            =o(N)
\]
almost surely. To see this, use the relative bounds \(1\pm\epsilon\) for all sufficiently large \(l\), with the finitely many remaining errors bounded independently of \(N\). Truncation at \(N\) then costs at most \(2\epsilon N\) for \(\epsilon<1/2\). Now apply (3) and (2). The supremum in (1) is deterministically bounded, giving mean convergence too.

## 2. A dichotomy at one explicit length

**Theorem 2.** Under (G) the following alternatives are exact.

* In the [regular case](regularity.md), \(m_{L_N}\) is tight.
* Otherwise \(m_{L_N}\to\infty\) in probability, even if \(J=0\).

One may replace \(L_N\) by any lengths between two fixed positive multiples of \(q^N\). For the proof the only additional canonical input is
\[
 \begin{array}{ll}
 (N-H_{L_N})_+=O_{\Pr_\rho}(1)&\text{in the regular case},\\
 N-H_{L_N}\to+\infty\ \text{in }\rho\text{-probability}&\text{otherwise}.
 \end{array}
\]
The first line follows from the [centered information law](information_profiles.md). For the second, fix \(c\ge0\) integral. Reaching height \(N-c\) requires a cut of depth \(j=N-c-1\) strictly inside the window, since two digits must have survived at level \(j\). Under the canonical law the containing tile has the size-biased length distribution and the offset is uniform. For fair keys write \(X_j\) for length divided by \(q^j\). The probability of such a cut is at most \(E\min(X_j,L_N/q^j)\). This tends to zero by bounded convergence since \(X_j\to0\) almost surely in the other case. Use (3), first fixing \(B\), and then (2). The extension to a bounded range of length ratios follows by monotonicity.

Under (G), even a positive upper limit of the proportion of sites with \(m_{L_N}\le B\) for some fixed \(B\) therefore forces regularity. The first theorem gives a weaker sufficient test for \(J=0\). It is enough to see \(m_{L_N}\le\exp(o(N))\) at a positive proportion along a subsequence.

## 3. A single stopping rule for the classical word

At a site read the shorter of the next \(L_N\) letters and the stopping string \(C_N\). Equivalently, stop at the end of \(N\) ternary choices after the initial digit, or at the length cap, whichever comes first. Count how many starts yield exactly the same observed word. Denote this number by \(T_N\). Then
\[
                 T_N=\max\{m_{L_N},m_{|C_N|}\}.                     \tag{4}
\]
The stopping decision is recognized from the digits read, so every match through the earlier endpoint makes the same decision. This proves (4), including ties.

**Corollary.** Tightness of \(T_N\) is equivalent to (G) together with regularity. For the classical sequence it would imply ordinary half-density.

Indeed tightness of \(m_{|C_N|}\) is equivalent to (G) by [the two bounded degrees](stopping_test.md). Apply Theorem 2. Regularity gives \(J=0\). Under (G) every weak limit of the ordinary classical prefix laws is absolutely continuous with respect to \(\rho\) by [the global transfer](speed.md#what-global-tightness-supplies). Hence every such limit has digit mean \(q\). Adding the initial 1 to obtain \(K\) leaves the ordinary density unchanged.

The regularity implication needs even less data. If some fixed \(B\) gives \(\limsup_N\mu_N(T_N\le B)>0\), regularity follows **without (G)**. For \(c>0\), there are at most \(D_{N-c}\) possible length-\(L_N\) words of height at most \(N-c\), since each has canonical probability at least \(1/D_{N-c}\). Their share among sites with \(m_{L_N}\le B\), measured as a fraction of all starts, is at most \(B3^{-c}\). For the remaining sites, the event \(H_{L_N}>N-c\) is decided by \(C_N\) for integral \(c\ge1\). Each such \(C_N\) supplies at most \(B\) sites with \(T_N\le B\). Thus
\[
  \mu_N(T_N\le B)\le B3^{-c}+B\rho\{H_{L_N}>N-c\}.
\]
If regularity fails the second term tends to zero for each fixed \(c\). Let \(c\to\infty\). Under regularity, a separate [slow global test](prefix_defect.md) still suffices to transfer the canonical half-density conclusion.

## 4. What would follow from covering many words?

Let \(A_N\) be the number of distinct outcomes of the capped rule. Then \(A_N/D_N=E_{\mu_N}(1/T_N)\). A positive upper limit of this fraction is precisely the weaker regularity test above. In fact for **any** list of sites it is bounded by the number of available cells divided by \(D_N\). The latter quantity has a direct canonical expression
\[
          E_\rho\min\{1,\ 1/(D_N\rho[w_{L_N}])\}.
\]
To verify it, the shorter cylinder in (4) has probability \(\max(1/D_N,\rho[w_{L_N}])\). Integrate the reciprocal after dividing by \(D_N\). Thus failure of regularity would force the distinct fraction to vanish even in the entire smooth language. In the regular case the canonical expression stays bounded below by the centered information law. A positive fraction in the classical orbit does not follow from the language count alone.

The [finite census](capped_words.md) uses the same observation at six length caps. At the unit scale no early stopping is necessary in the large rows computed there. This should not be assumed at unbounded depth.
