# What two distant ends of a smooth word have in common

17 December 2026 · Proposed proofs for review

The first and last digits of a long word can be tested without knowing the limiting digit frequency in the Kolakoski sequence. The sampling rule matters. Take the full language of smooth words on 1 and 2. The height \(H\) counts trimmed run derivatives until at most one digit remains, and \(s\) denotes the terminal digit or 0 for the empty word.

**Harmonic experiment.** Among all words of height \(h\), give a word \(w\) of length \(n\) weight
\[
                     \frac{d_s}{n},\qquad d_0,d_1,d_2>0.
\]
The three constants are fixed. The choices \(d=(1,1,1)\) and \(d=(1,1/2,1/2)\) give reciprocal length and canonical cylinder mass divided by length, respectively, up to normalization at that height.

Write \(\rho\) for the canonical stationary law of smooth rows and \(\sigma\) for the distribution of its horizontal ergodic components. Thus one can sample \(\rho\) by drawing \(e\) from \(\sigma\) and then a row from \(e\). For a finite word \(w\), write \(\nu_w\) for the law of its periodic repetition seen from a uniform site. The periodic extension is for counting only.

**Theorem 1.** In the harmonic experiment, as \(h\to\infty\),

* the random law \(\nu_w\) converges in distribution to \(e\) drawn from \(\sigma\),
* all subintervals of any fixed positive fraction of the word have empirical frequencies approaching those of the **same** law \(\nu_w\), in probability,
* jointly with \(\nu_w\), fixed windows at the two ends converge in law to two **conditionally independent** windows from \(e\), both read left to right.

Precisely, for any two fixed words \(u,v\) and bounded continuous function \(\Phi\) on stationary row laws,
\[
       \boxed{\quad
       \lim_h E\big[\Phi(\nu_w)
         {\bf1}_{\{w\text{ begins with }u\text{ and ends with }v\}}\big]
            =\int \Phi(e)\,e[u]\,e[v]\,d\sigma(e) .\quad}          \tag{1}
\]
An empty test word imposes no restriction. Convergence of empirical frequencies refers to each fixed test word. In counting occurrences at a cut, changing from circular to wholly contained windows alters only a bounded number of sites.

**Theorem 2.** All these conclusions also hold for **uniform** sampling at height \(h\) under the additional hypothesis that
\[
        \sup_j E\big(|T_j|/q^j\big)^2<\infty,\qquad q=3/2,             \tag{2}
\]
where \(T_j\) starts with a fair digit and undergoes \(j\) ordinary alternating run integrations with independent fair entering colors. The [two-digit count](endpoint_test.md) gives equivalent conditions. Hypothesis (2) is open. The harmonic result needs no such hypothesis.

## 1. Consequences for endpoint tests

For each \(k\ge1\), subtract \(\sum_{|u|=k}\rho[u]^2\) from the probability of identical first and last \(k\)-letter windows. The limit in the harmonic experiment is
\[
                    \sum_{|u|=k}\operatorname{Var}_\sigma(e[u]).     \tag{3}
\]
Thus **ergodicity of the canonical law is equivalent to zero excess in every one of these tests**. Indeed zero variance for countably many cylinders identifies the entire law almost surely.

Let \(r_h^*\) be the probability of equal end digits minus that of unequal end digits in the harmonic experiment. Then
\[
             r_h^*\longrightarrow V=\int(2e[2]-1)^2\,d\sigma(e).
\]
In particular the limit is nonnegative. It also equals the limit of the expected square of the mean digit sign within the sampled word. This follows from (1) by using the continuous function \((2\nu[2]-1)^2\). In terms of the [excess growth rate](speed.md) \(J=\int g\log g\,d\sigma\), where \(g=(1+e[2])/q\), we have
\[
                   V/18\ \le J\ \le (81/80)V/18 .                  \tag{4}
\]
In fact \(\rho\) is complement invariant, so the integral symmetrizes to the mean of \(G((2e[2]-1)/3)\) with
\(2G(t)=(1+t)\log(1+t)+(1-t)\log(1-t)\). There are no triples, so \(|t|\le1/9\) on stationary smooth laws. Use \(G(0)=G'(0)=0\) and \(G''(t)=1/(1-t^2)\).

The conclusions about harmonic sampling are unconditional. The value of \(V\) is unknown. Even \(V=0\) would concern almost every canonical component. It would take a further argument to identify the behavior of the prescribed sequence \(122112122\ldots\).

## 2. A consistent change of probabilities

Fix \(s\). Choose an infinite stream of independent fair colors under \(P\), specifying successive integrations at the successive literal images of the left cut of the terminal. At level \(h\ge1\), let \(W_h\) be the longest realization, obtained by always padding on both sides. Abbreviate its length by \(L\). By the [cut and rectangle lemma](coverage.md), each word with this code is obtained exactly once by removing \(i\) letters at the left and \(j\) at the right, where
\[
                0\le i<U,\qquad 0\le j<B,\qquad U+B\le L.
\]
Here \(U\) is the number of starts and \(B\) the number of last sites. The length is \(n=L-i-j\). Every word of height \(h\) has one such code.

At time \(h\), hide the last color, revealing just the first \(h-1\) colors. The three lengths \(L,U,B\) are known, and the orientation of \(W_h\) is fair. Its successor has length two plus the digit sum of \(W_h\). The next numbers of starts and last sites are the digit sums on the first \(U\) and last \(B\) sites, by the [two end lists](endpoint_test.md). Consequently the three sequences
\[
                  M_h=\frac{L+4}{q^h},\qquad
                  \frac U{q^h},\qquad \frac B{q^h}                 \tag{5}
\]
are martingales. Indeed \(2+4=4q\). Put \(c_s=E M_h=(s+6)/q\), using \(L=s+2\) at height one.

Let \(Q_s\) have density \(M_h/c_s\) on the first \(h-1\) bits. Consistency follows from (5). The fractions
\[
                  a_h=U/(L+4),\qquad b_h=B/(L+4)
\]
are bounded martingales under \(Q_s\). Write \(a,b\) for their almost sure limits. No uniform integrability of \(M_h\) under \(P\) is needed. At a finite height we use \(M_h/c_s\) under \(P\) with a **fair last color**. This agrees with \(Q_s\) on the first \(h-1\) bits. Under \(Q_s\) the next bit itself may have a bias.

## 3. The empirical law inside a longest realization

Use a distance on stationary laws defined by a summable positive weighted sum of the absolute differences on all cylinders, with weights summing to one. We prove under the finite law \(M_h\,dP/c_s\) that
\[
     (a_h,b_h,\nu_{W_h})\ \Longrightarrow\
             \mathcal L_{Q_s}(a,b)\otimes\sigma .                 \tag{6}
\]
We will also need, for each fixed word \(z\), the convergence to zero in probability of
\[
  \frac1L\max_{I\subset W_h}
    \left|\#\{z\text{ wholly in }I\}-|I|\,\nu_{W_h}[z]\right|,      \tag{7}
\]
where \(I\) ranges over intervals. Three steps establish these statements.

**A dominated mark.** Place the terminal in a fixed smooth context \(p\) with three extra digits at each end, treating the empty terminal as a cut. Such a context exists by [the cut lemma](coverage.md), and \(\rho[p]>0\) by the [cylinder formula](returns.md). Its ordinary expansion contains the padded word at every depth, since three digits expand to at least four. The entering colors at the context start and at the terminal cut are related by a permutation of color lists, so either list is fair.

Use a canonical bilateral top row conditioned on this context. Integrate with the chosen colors. Give **each** mark in \(W_h\) mass \(q^{-h}\) times the joint top-row and color probability. The resulting finite measure of marked bottom rows is bounded by
\[
                             \frac{|p|}{\rho[p]}\,\rho .            \tag{8}
\]
Indeed allow all marks in the entire expanded context and drop the conditioning at cost \(1/\rho[p]\). For each specified top site the top row recentered there has law \(\rho\), and transporting the colors to this site still gives an independent uniform list. The [canonical cut law](returns.md) says that summing over all marks of its ordinary tile with factor \(q^{-h}\) gives exactly \(\rho\). Equivalently, one step uses a top digit \(x_0\), both equally likely colors and all \(x_0\) offsets, with factor \(1/q\). Iterating unfolds the sums over sites in the whole tile.

The mass here is \(E_P(L/q^h)=c_s-4q^{-h}\). Normalizing it gives the same code law as choosing with weights \(L\) and then marking a uniform site. Replacing \(L\) by \(L+4\) in the code weights changes total variation by \(O(q^{-h})\). The length \(L\) diverges uniformly since each padding adds two sites.

**One component throughout.** At a \(\rho\)-typical mark let \(e_x\) be its ergodic law. Apply the pointwise ergodic theorem forward and backward to the indicator of \(z\). Up to distance \(m\) on either side of the mark, the largest centered prefix sum is \(o(m)\) almost surely. Subtract two such sums. On *every* interval inside the radius \(m\), the count differs from its length times \(e_x[z]\) by \(o(m)\), allowing a bounded end correction. The assertion holds simultaneously for countably many \(z\).

By (8) the same estimates hold in probability with \(m=L\) under our varying mark laws. To see this for a random \(L\), bound the failure by that for some \(m\) at least the minimum possible \(L\). This proves (7), and the distance between \(\nu_{W_h}\) and \(e_x\) tends to zero in probability. The laws of \(e_x\) under the normalized mark experiments are uniformly bounded by a constant times \(\sigma\). The same holds after conditioning on any fixed positive-probability initial color event, because its limiting tilted probability is positive by (5).

**Identifying the component distribution.** Fix any event \(A\) determined by the first \(r\) colors. We show
\[
       \lim_h E_P[{\bf1}_A M_h \nu_{W_h}[z]]
                    =c_s Q_s(A)\rho[z].                          \tag{9}
\]
Choose an intermediate level \(t>r\). Track the ordinary expansion of \(W_t\) for the remaining \(m=h-t\) steps. On \(A\) the expected unnormalized difference between the full length and the length thus tracked is at most \(4(q^m-1)\). Indeed the tracked length has expectation \(q^m E_P[{\bf1}_A|W_t|]\) with the event included, since the orientation at \(t\) is still fair. Apply (5) to the full length. Dropping those flanks costs \(O(q^{-t})\) in normalized counts.

Within \(W_t\), each individual letter, when present at a specified index, is fair given the preceding \(t-1\) bits. Its entering list for the next \(m\) steps is uniform even conditional on \(W_t\). Thus each such tile, averaged separately and counted by sites with factor \(q^{-m}\), gives \(\rho[z]\) up to at most \(|z|q^{-m}\) for windows crossing its right edge. This follows from the same canonical cut law, since a tile is determined by its digit and colors. No independence between neighboring tiles is used. After multiplication by \(q^{-t}\) and summation the error is \(O(|z|q^{-m})\). The total normalized weight of the tracked tiles is
\(q^{-t} E_P[{\bf1}_A |W_t|]=c_s Q_s(A)-4q^{-t}P(A)\).
The four additional units in \(M_h\) cost at most \(4q^{-h}\). Let \(t\) and \(m\) tend to infinity. This proves (9).

If \(Q_s(A)>0\), every subsequential empirical-law limit given \(A\) is supported on ergodic laws. Indeed the laws of \(e_x\) are uniformly dominated by a multiple of \(\sigma\), a bound preserved under weak limits by testing nonnegative continuous functions. Their limits agree with those of \(\nu_{W_h}\) by the distance estimate. Equation (9) says their barycenter is \(\rho\). Uniqueness of ergodic decomposition now gives precisely \(\sigma\). In particular we did not assume that ergodic laws form a closed set.

This gives independence in the limit from every fixed initial color list. Replace a continuous function of \(a_h,b_h\) by the same function of \(a_t,b_t\) for fixed \(t\). The expected error becomes arbitrarily small uniformly for \(h\ge t\) as \(t\to\infty\), by the bounded martingale convergence under \(Q_s\). Both pairs use only the first \(h-1\) bits. This proves (6).

## 4. From rectangles to endpoints

Put \(D=L+4\), \(x=i/D\), \(y=j/D\). For a bounded continuous function \(f\) of the two coordinates, the rectangle sum
\[
 D^{-2}\sum_{i<U,\,j<B} f(x,y)
         {\bf1}_{\{W_h[i:L-j]\text{ starts with }u\text{ and ends with }v\}}
\]
differs by a term tending to zero in tilted mean from
\[
           \nu_{W_h}[u]\,\nu_{W_h}[v]
                 \int_0^{a_h}\int_0^{b_h} f(x,y)\,dy\,dx .        \tag{10}
\]
First approximate \(f\) uniformly by constants on a fixed rectangular mesh. On each piece the two indicator sums separate, one over starts and one over last sites. Formula (7) controls each sum with error \(o(L)\) in probability, allowing bounded corrections at the ends. Words too short to read the tests affect only \(O_{u,v}(1)\) pairs since the number of pairs at any length \(n\) is at most \(n\). All normalized errors are bounded, giving the mean assertion. This reasoning also works with a continuous test of the empirical law of the selected word. For \(n\ge\eta D\) use (7) on that word and uniform continuity to replace its law by \(\nu_{W_h}\), first on finitely many cylinders and then by the summable tail of the metric.

For harmonic weights the desired function is effectively \(1/(1-x-y)\). The continuous integral
\[
    F(a,b)=\int_0^a\int_0^b\frac{dy\,dx}{1-x-y}
      =R(1-a-b)-R(1-a)-R(1-b),\qquad R(t)=t\log t
\]
uses \(R(0)=0\). It is finite and continuous on the closed triangle. For the discrete weights we have
\[
   0\le \frac1D\sum_{i,j}\frac1n-F(a_h,b_h)
            \le \frac4D\sum_{l=1}^L\frac1l .                      \tag{11}
\]
Indeed on a unit cell after rescaling back by \(D\) the denominator ranges from \(n+2\) to \(n+4\). The discrepancy from \(1/n\) is at most \(4/n^2\). Sum by length, using at most \(n\) pairs. The same error bound applies for any multipliers bounded by one in absolute value and held constant on each cell. The total normalized discrete contribution from \(n\le\eta D\) is at most \(\eta\). In the integral the strip \(0\le1-x-y\le\eta\) contributes at most \(\eta\), since the length in the \(x\)-coordinate at deficit \(t\) is at most \(t\). Thus one may truncate the kernel to \(1/\max(\eta,1-x-y)\), apply (10) and then let \(\eta\) decrease to zero.

Combining with (6) gives the following unnormalized limit, writing \(I_{u,v}(w)\) for the two endpoint conditions in (1):
\[
  \lim_h 3^{-h}\!\!\!\sum_{\substack{H(w)=h\\s(w)=s}}
         \frac{I_{u,v}(w)\Phi(\nu_w)}{|w|}
       = C_s \int\Phi(e)e[u]e[v]\,d\sigma(e),
  \qquad C_s=c_s E_{Q_s}F(a,b).                                   \tag{12}
\]
Indeed averaging over the \(2^h\) color lists leaves a factor \(q^{-h}\), which times \(D\) gives \(M_h\). In particular every \(C_s\) is finite and nonnegative. The [harmonic height formula](height_moments.md) gives
\[
                   C_0+(C_1+C_2)/2=\log q+J>0.                    \tag{13}
\]
For any of the specified weights, sum (12) with factors \(d_s\) and divide by the same expression with no conditions and \(\Phi=1\). Equation (13) guarantees a positive denominator. This proves (1). The same truncation and (7) give the statement on subintervals of the selected word. More generally the proof allows continuous tests of the rescaled trimming coordinates and the two fractions in (12). The limiting distribution of these quantities is independent of the sampled component.

## 5. The uniform experiment

Assume (2). The context argument bounds \(E_P M_h^2\) uniformly. In fact \(L\) is at most the sum of the lengths of at most seven ordinary tiles in the fixed context, and specifying a seed costs at most a factor of two in its second moment. Thus \(M_h\to M_\infty\) in \(L^2(P)\) and \(M_h^2\to M_\infty^2\) in \(L^1(P)\).

For uniform counting the scale is \((2q^2)^h\), the multiplier in the \(P\)-expectation is \(M_h^2\) and the kernel in (10) is one. The finite tilted laws with density \(M_h/c_s\) still control the errors. To see this, truncate the extra factor \(M_h\) at a large constant and use uniform integrability of \(M_h^2\) for the tail. For independence in (6) include the extra factor by replacing \(M_h\) by \(M_t\) at a fixed early level. The error satisfies
\[
      E_P M_h|M_h-M_t|
           \le \|M_h\|_2 \,\|M_h-M_t\|_2
\]
and tends uniformly to zero for \(h\ge t\) as \(t\to\infty\). This replacement and the same finite-list argument prove the analog of (12) for unweighted words, with constant
\[
               C_s^{\rm unif}=\lim_h E_P M_h^2 a_h b_h
                    =\lim_h q^{-2h}E_P[UB].
\]
The limits exist by the approximations just proved. Their sum is positive by the [height count comparison](height_moments.md) at exponent zero. This proves Theorem 2.

Under (2) the sum of the absolute uniform two-end sign expectations converges by the [endpoint test](endpoint_test.md). Together with Theorem 2 this again gives \(V=0\). It gives no such conclusion for all the higher-window tests in (3).

## 6. Finite checks

The [exact checker](verify_harmonic_ends.py) tests the martingales on the finite tree with the final color hidden, compares the harmonic sums to independently computed height counts, and checks the two ends by both direct enumeration and separate sums over letters at a given distance. The [table](data/harmonic_ends.csv) uses integer arithmetic. Every scaled column is rounded down after multiplication by \(10^{18}\).

For an exact computation, form increasing powers at each end, starting with exponent zero at the innermost permitted site. The product of the two polynomials, shifted by the minimum length, groups pairs by length. Use sign coefficients at the two sites for the digit correlation. For matching two-digit windows, use
\[
      4{\bf1}_{(x,y)=(f,g)}=1+xf+yg+(xy)(fg)
\]
for signs \(x,y,f,g\). For the squared excess expand the square of the difference of the two prefix sums. Evaluate each polynomial at an integer base larger than the number of words times the maximum squared length. The final nonnegative coefficients are then separate digits in this base. A common multiple of the lengths clears the harmonic denominators, and its cube suffices for the squared means.

The column for mass uses \(3^{-h}\sum 2^{-{\bf1}_{s>0}}/n\). The following three columns give \(3^{-h}\sum 1/n\) at each terminal separately. The sign, pair excess and mean square columns use \(d=(1,1/2,1/2)\). The pair excess subtracts \(5/18\), the canonical probability of two independent two-letter windows agreeing. The last column uses equal terminal weights. For example at height 13 the correlation with canonical weights is about \(3.616\cdot10^{-6}\), whereas the mean squared bias is about \(2.373\cdot10^{-5}\). Finite sign changes or small correlations cannot decide the limiting tests.
