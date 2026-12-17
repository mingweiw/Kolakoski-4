# Raw word entropy, length bias and uniform sampling

15 December 2026

Take a random consecutive word of length \(n\) under the canonical stationary law \(\rho\). Let \(H_n\) denote its number of trimmed derivatives to reach length at most one. Let \(\rho_n\) be the distribution of the word and let \(\nu_n\) be uniform on **all** \(P(n)\) smooth words of that length. This note gives two tests. One involves only the information in a typical canonical window. The other compares two ways of choosing a word.

Put \(q=3/2,\ d_0=\log2/\log q,\ \gamma=1+d_0=\log3/\log q\). Use natural logarithms. For a fair seed and fresh fair entering colors, let \(L_j\) be the length after \(j\) ordinary integrations. Use \(\mathbb P\) for this fair law, and \(\mathbb Q\) for its length tilt, with
\[
      M_j=L_j/q^j,\qquad d\mathbb Q_j=M_j\,d\mathbb P_j,\qquad
      I_j=E_{\mathbb Q}\log M_j .
\]
The information through stage \(j\) reveals the seed and the first \(j-1\) colors, with no information at zero. The last color of the word of length \(L_j\) is still hidden. These are the [length martingale conventions](regularity.md). The two word laws and the two length laws are kept separate.

## 1. A bounded error comparison at a length stop

Put \(T_x=\min\{j:L_j>x\}\). The starting singleton can delay expansion. The stop is finite under \(\mathbb P\), since the first 2 occurs almost surely and there is uniform growth thereafter. It has finite mean under \(\mathbb Q\), since
\(\mathbb Q(L_j\le x)\le xq^{-j}\). The likelihood at the stop is exactly \(M_{T_x}\). Indeed summing \(E_\mathbb P[M_j\mathbf1_{\{T_x=j\}}]\) over all \(j\) gives one. This requires no uniform integrability on the infinite path space.

**Theorem 1.** With \(T=T_n\) and \(I_T=E_\mathbb Q\log M_T\), we have
\[
 \boxed{\begin{aligned}
      E_\rho H_n &= E_\mathbb Q T+O(1),\\
      \mathcal H(n) &=\gamma(\log n-I_T)+O(1).
 \end{aligned}}                                                  \tag{1}
\]
All additive constants are absolute. Here \(\mathcal H(n)\) is the Shannon entropy of \(\rho_n\). One may compute it from the [two length trees](renyi.md).

### The window estimate

Conditioning on a canonical \(j\)-tile start gives a fair seed and fair entering colors. Such cuts have intensity \(q^{-j}\). At an arbitrary site the containing tile has length law \(\mathbb Q_j\) and the offset is uniform. Only these one-height statements are used. We do not couple the sequence of actual containing tiles to successive integrations of a single seed.

The retained letters after \(j\) derivatives are complete \(j\)-tiles inside the window. This follows by induction since the retained runs are complete. Thus \(H_n>j\) requires a cut strictly inside the window. Conditioning on the containing tile of its left endpoint gives
\[
 \begin{aligned}
  \Pr_\rho(H_n>j)&\le E_\mathbb P\min(M_j,nq^{-j})\\
             &\le\mathbb Q(T>j)+nq^{-j}\mathbb P(T\le j).
 \end{aligned}                                                   \tag{2}
\]
The second term sums to \(3n E_\mathbb P q^{-T}\le3\), since \(L_T>n\) and \(E_\mathbb P M_T=1\).

In the other direction, when \(H_n\le j\) at most **seven** tiles at height \(j\) touch the window. Here are details of the endpoint estimate. Keep the full interval of sites in each parent row touched by the original window, and inside it the word surviving the successive trims. At height zero the two coincide. Suppose there are at most three missing sites on the left. Until the final derivative is taken, the surviving word has at least two sites. At the next level any missing left runs cover at most the three missing sites plus the first exposed singleton of the surviving word. The first run might extend outside the original interval, and all subsequent missing runs must be complete there. Four such runs cannot fit. Even if we count just one site of the first, the next three have total length at least four, since the parent has no triple. So the new left margin has at most three sites. Reversal treats the right. This also accounts for both end runs if the derivative is empty. At the stopping height at most one site remains between the margins, and going higher cannot increase the number of touching tiles.

One of the at most seven tiles has length at least \(n/7\). It contains the leftmost site or starts later within the window. A union bound with \(T'=T_{n/8}\) gives
\[
       \Pr_\rho(H_n\le j)
          \le\mathbb Q(T'\le j)+nq^{-j}\mathbb P(T'\le j).         \tag{3}
\]
The last term sums to at most 24. The mean difference \(E_\mathbb Q(T-T')\) is bounded. Once \(n/8\ge3\), each subsequent integration increases a smooth word of this length by a factor of at least \(6/5\), by grouping letters in threes. Finitely many smaller \(n\) cause no problem. Summing (2) and (3) now proves the first comparison of (1).

The observed information is exactly \(H_n\log3+e\log2\), with \(e\in\{0,1\}\) the terminal length. Since \(n<L_T\le2n\),
\[
                   I_T=\log n-(\log q) E_\mathbb Q T+O(1).
\]
This proves the second comparison.

## 2. Comparing with deterministic heights

Write \(U_j\) for the mean of \(2x-3\) on a tile of length \(L_j\), and set
\[
 f(u)=\tfrac12\big((1+u/3)\log(1+u/3)+(1-u/3)\log(1-u/3)\big).
\]
Then \(I_{j+1}-I_j=E_\mathbb Q f(U_j)\) by conditioning on the next color. The even convex function \(f\) is applied only through \(|U_j|\), known at stage \(j\). Its expectations decrease by averaging over subtiles, and tend to the canonical excess speed \(J\). In particular \(I_j/j\to J\). Interpolate \(I\) linearly between integers to get a nondecreasing concave function.

For every stage \(i\) and \(k\ge0\),
\[
              E_\mathbb Q[f(U_{i+k})\mid\mathcal F_i]
                       \le I_{k+1}-I_k .                         \tag{4}
\]
Indeed the new word is a concatenation of the \(k\)-step descendants of the \(L_i\) current letters. Apply Jensen with weights given by the descendant lengths. Under the fair law, each descendant marginal has a fair seed, by the unrevealed color, and fair entering bits, by the phase permutation on the preceding letters. The conditional change of measure multiplies by the ratio of the total new length to \(q^k L_i\). This cancels the denominator in the average and gives (4). The case \(k=0\) uses \(f(1)\) on the right. At \(i=0\) the comparison is equality.

Put \(m=\lfloor\log_q n\rfloor\). The stop satisfies
\[
  E_\mathbb Q(T-m)_+\le\sum_{j\ge m} nq^{-j}\le 3q,\qquad
  E_\mathbb Q(m-T)_+\le I_T/\log q+3q .
\]
The expected conditional entropies \(f(U_j)\) sum to \(I_T\) up to time \(T\), by the stopped likelihood and finite mean. Compare their sum with the one to \(m\). Use the absolute bound \(f(1)\) on \(\{T>m\}\), and (4) at each possible value of \(T\le m\), followed by concavity. This gives the finite inequality
\[
            I_T-3q f(1)\ \le\ I_m\
                     \le I_T+I(I_T/\log q+3q).                    \tag{5}
\]
In particular if \(I_m\to\infty\) but \(J=0\), then \(I_T\sim I_m\) and
\[
                  \gamma\log n-\mathcal H(n)\sim\gamma I_m.        \tag{6}
\]
If \(J>0\) then \(\mathcal H(n)/\log n\to\log3/(\log q+J)\). Indeed \(\log L_j/j\to\log q+J\) in \(\mathbb Q\)-probability by the [physical site theorem](../background/985.md) at each height. Monotonicity of lengths gives \(T/\log n\to1/(\log q+J)\) in probability and the tail bound above gives convergence of expectations. The same limit formula holds for \(J=0\) by (1) and (5). This recovers the leading information rate for ordinary windows. The bounded error comparison provides additional information below that scale.

**Corollary.** The following are equivalent.
* The entropy deficit \(\gamma\log n-\mathcal H(n)\) is bounded above on one subsequence tending to infinity.
* It is bounded in absolute value at all lengths.
* The centered heights \(H_n-\log_q n\) are tight under \(\rho_n\).
* The fair martingale has positive limit with positive probability.

Indeed the entropy assertions follow from (1), (5) and [the regularity equivalences](regularity.md). If the limit is zero almost surely, (2) gives \(\Pr_\rho(H_n>m-c)\to0\) for each fixed integer \(c\), by bounded convergence of \(\min(M_{m-c},q^{c+1})\). Thus the centered height tends to minus infinity in probability. In the positive case, for some \(\delta>0\) the \(1+\delta\) moments of \(M_j\) are bounded uniformly. From the same large-tile estimate as (3), and (2),
\[
       \Pr_\rho(H_n\le j)\le C(q^j/n)^\delta,\qquad
       \Pr_\rho(H_n>j)\le nq^{-j}.                               \tag{7}
\]
For the first inequality apply the moment bound to both terms of (3). This gives even exponential tails in both directions from the center.

## 3. Sampling a smooth word uniformly

Let
\[
 R_n=\frac{P(n)}{n^\gamma},\qquad
 \Omega_n=\sum_{w\in\mathcal S_n}\min(\rho_n(w),\nu_n(w)).
\]
Thus \(1-\Omega_n\) is the total variation distance. There is an unconditional two-sided estimate, with absolute constants,
\[
                    c/R_n\le\Omega_n\le C R_n^{-1/\gamma}.         \tag{8}
\]
It follows from the linear formula at \(s_*=\log2/\log3\) in [the mass spectrum](renyi.md). Indeed the affinity
\[
        B_n=\sum_w\rho_n(w)^{s_*}\nu_n(w)^{1-s_*}
            =P(n)^{s_*-1}Z_{s_*}(n)\asymp R_n^{-1/\gamma}
\]
is at least \(\Omega_n\). Splitting at \(\rho_n=\nu_n\) and using Hölder on each side gives
\(B_n\le\Omega_n^{s_*}+\Omega_n^{1-s_*}\le 2\Omega_n^{1/\gamma}\). This proves (8). Jensen on each law also yields
\[
 D(\rho_n\Vert\nu_n)\ge\log R_n-O(1),\qquad
 D(\nu_n\Vert\rho_n)\ge(\log R_n)/d_0-O(1),                        \tag{9}
\]
where \(D\) denotes relative entropy. The exact identity for the first divergence is
\[
         D(\rho_n\Vert\nu_n)=\log R_n+\gamma I_{T_n}+O(1)
\]
by (1).

**Theorem 2.** The following are equivalent.
1. \(P(n)=O(n^\gamma)\).
2. The overlap \(\Omega_n\) has positive limsup.
3. Either one of the two divergences in (9) stays bounded on a subsequence tending to infinity.
4. For some \(\epsilon>0\) one has the two uniform moment bounds
\[
       \sup_n E_{\rho_n}(\nu_n/\rho_n)^{1+\epsilon}
       +\sup_n E_{\nu_n}(\rho_n/\nu_n)^{1+\epsilon}<\infty .
                                                                    \tag{10}
\]
In particular there is a dichotomy. In the first case vanishing probabilities transfer in **both directions**, with power bounds. Otherwise the total variation distance tends to one. No assertion is made about which case holds.

**Proof.** A bounded subsequence of \(R_n\) implies boundedness at every \(n\) by [the dilation argument](dilation.md), so (8) and (9) give the implications from 2 and 3 to 1. Assertion 4 implies 3 by Jensen. Under 1 we have \(R_n\asymp1\) by the complexity lower bound, and (8) proves 2. The [weak tail equivalences](weak_tails.md) give uniform negative moments of some order \(p>d_0\) for \(L_j(2)/q^j\) with **fixed** seed 2. They also imply the positive-limit case of the corollary, hence (7).

If \(H_n>j+1\), then the \(j\)-th derivative has length at least three. It contains a 2, whose complete \(j\)-tile lies in the original window. By counting starts and applying the fixed-seed moment,
\[
        \Pr_\rho(H_n>j+1)
           \le \frac{n}{2q^j}\Pr\{L_j(2)\le n\}
           \le C(n/q^j)^{p+1}.                                  \tag{11}
\]
By (4) of the mass spectrum,
\[
         \nu_n/\rho_n=2^e 3^{H_n}/P(n)\asymp 3^{H_n-\log_q n}.
\]
Take \(\epsilon>0\) with \(\gamma(1+\epsilon)<p+1\) and \(\gamma\epsilon<\delta\). Sum the geometric upper tail from (11) to bound the first expectation in (10). Change measure in the second expectation to \(E_{\rho_n}(\rho_n/\nu_n)^\epsilon\) and use the lower tail of (7). This proves 4.

There is a weaker equivalence for the logarithmic exponent alone. Since \(t(s)\) in (1) of the mass spectrum is concave, the limiting log affinity for a general \(0\le s\le1\),
\[
   \lim_n\frac{\log\sum_w\rho_n(w)^s\nu_n(w)^{1-s}}{\log n}
               =1-t(s)+(s-1)(1+d),
\]
is convex, with both endpoints zero. Its value at \(s_*\) is \(1-(1+d)/\gamma\). Equality \(d=d_0\) is therefore equivalent to its vanishing on the entire interval, or to \(\Psi(t)=t\log q\) for \(-d_0\le t\le1\). This allows subpower losses in (8).

## 4. A consequence for digit averages

Let \(V_n(w)=n^{-1}\sum_i(2w_i-3)\), and \(A_h=E_\mathbb Q U_h^2\). A stationary window can be partitioned into whole \(h\)-tiles and at most two end pieces. By Jensen, replacing all whole tiles by their averages and bounding the end pieces trivially,
\[
                   E_{\rho_n} V_n^2\le A_h+2^{h+1}/n .              \tag{12}
\]
Indeed the expected per-site squared tile average is \(A_h\) even before omitting the end pieces. In the positive-limit case \(\sum_h A_h<\infty\) and \(A_h\) decreases. With \(h=\lfloor\log_2 n/2\rfloor\) this gives \(E_{\rho_n}V_n^2=o(1/\log n)\).

Under any of the equivalent conditions of Theorem 2, Hölder with (10) transfers this conclusion to
\[
               E_{\nu_n} V_n^2=o((\log n)^{-\epsilon/(1+\epsilon)}).
\]
In particular the digit proportion of a uniform smooth word would tend to one half in probability. This statement controls a fraction of a whole language. For the specific infinite word \(W\), [the multiplicity test](regularity.md) supplies a separate sufficient hypothesis on its actual prefixes.

The [fixed-origin theorem](threshold_paths.md) strengthens centered information convergence to a uniform almost sure assertion for every long window containing the mark, and treats fluctuations of individual prefixes over a geometric sequence of lengths.
