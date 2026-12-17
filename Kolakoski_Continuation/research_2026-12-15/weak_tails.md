# Smooth complexity and the lower tail of tile lengths

15 December 2026

The probability law in this note chooses the seed and every entering color independently and fairly. We call this **cut sampling** and write \(P_h^{\rm cut}\). Sampling a canonical **physical site** instead gives \(Q_h\), with relative weight \(M_h=L_h^\circ/q^h\), where \(L_h^\circ\) denotes the length at a fair cut. Use \(q=3/2,\ d_0=\log2/\log q,\ \gamma=1+d_0\). Write \(P(n)\) for the [number of length-\(n\) smooth words](complexity.md). The two uses of probability and counting will always be distinguished.

For a **fixed** seed 2 denote the length by \(L_h\), put \(X_h=L_h/q^h\) and let \(X\) be its almost sure limit. This martingale starts at \(h=1\). The fair-seed martingale \(M_h\) starts at zero height with \(M_0=1\) and has limit \(M\).

## A finite comparison at every threshold

For every integer \(n\ge1\), both of the following scaled counts stabilize exactly as \(h\to\infty\).
\[
 \begin{aligned}
 U(n)&=\lim_h 2^h P_h^{\rm cut}\{L_h^\circ\le n\},\\
 V(n)&=\lim_h 3^h Q_h\{L_h^\circ\le n\}.
 \end{aligned}
\]
The sequences before stabilization are nondecreasing. We have the absolute bounds
\[
 \boxed{\quad \frac{nU(n)}{1024}\le P(n)\le4nU(n),\qquad
            \frac{nU(n)}{4}\le V(n)\le nU(n).\quad}                \tag{1}
\]
In particular both \(\log U(n)/\log n\) and \(\log V(n)/\log n\) have limits, \(d\) and \(1+d\) from the complexity theorem.

**Proof.** Group the choices by the first 2 while a word is still a singleton. At depth \(h\), one orientation pair generates the singleton, and for every \(1\le k\le h\) the remaining pairs have exactly the lengths from the \(2^{k-1}\) seed-2 orientation pairs at height \(k\). Hence
\[
 U(n)=1+\sum_{k\ge1}2^{k-1}\Pr\{L_k\le n\},\qquad
 V(n)=1+\sum_{k\ge1}2^{k-1}E[L_k\mathbf1_{\{L_k\le n\}}].
                                                                    \tag{2}
\]
The expressions at finite \(h\) truncate the sums at \(h\). Seed-2 lengths grow to infinity uniformly and are nondecreasing on each branch. This proves stabilization. In the tree of seed-2 orientation pairs starting with one pair of length 2 at \(k=1\), the number of vertices through length \(n\) is \(U(n)-1\). Its first longer cut has \(U(n)\) vertices. For \(n\ge2\) each has a parent of length greater than \(n/2\), with at most two sharing one parent. This proves the lower bound on \(V\). The upper bound and the case \(n=1\) follow from (2).

Put \(S(n)=1+\sum_{j\ge0}2^{j+1}\Pr\{B_j\le n\}\) where \(B_j\) denotes the length on the fair padded branch from \(12,21\). This counts the strong bispecial words, including the empty word. The [embedding comparison](complexity.md) holds with **seven** initial integrations for the present purpose,
\[
         \Pr\{L_{j+7}\le n\}\le\Pr\{B_j\le n\}\le\Pr\{L_j\le n\}.
\]
Indeed the minimum after seven integrations from 2 is 10, verified even by expanding the 128 possible words literally. Leaving **three** sites on each side still gives an interior transition. Each margin has digit sum at least four, so losing one to a new exposed singleton preserves at least three sites. This couples the smaller padded word to a contained interval in the literal output with fair future orientations. On the other side keep just the 2 of the initial pair, as in the complexity proof.

Consequently \(S(n)+1\le4U(n)\), counting the \(j=0\) term separately. In reverse,
\(U(n)\le64+32(S(n)-1)=32(S(n)+1)\).
The counting formula gives \(P(n)\le n(S(n)+1)\). Also
\[
          S(n)+1\le 8(S(\lfloor n/2\rfloor)+1).
\]
Indeed each side without its factor 8 is the number of leaves in the first longer cut of the two padded trees. Three further integrations more than double the length. For \(n\ge4\) every nonempty strong word of length at most \(n/2\) contributes at least \(n/4\) to the counting formula, in addition to the term \(2n\). Thus \(P(n)\ge n(S(n)+1)/32\). The first three lengths satisfy the same inequality. This proves (1).

## Equivalent tests for the lower exponent with a constant factor

The following assertions are equivalent. All big-O constants in a uniform statement are independent of \(h\) and \(x\).

1. \(P(n)/(n+3)^\gamma\) has a bounded subsequence tending out to infinity.
2. \(P(n)=O(n^\gamma)\).
3. Uniformly at all finite heights and \(0<x\le1\),
\[
              P_h^{\rm cut}\{M_h\le x\}=O(x^{d_0}).
\]
4. Uniformly at all finite heights and \(0<x\le1\),
\[
              Q_h\{M_h\le x\}=O(x^\gamma).
\]
5. \(P^{\rm cut}\{M\le x\}=O(x^{d_0})\) as \(x\downarrow0\).
6. \(E X^{-d_0}<\infty\).
7. There is \(p>d_0\) such that \(\sup_h E X_h^{-p}<\infty\).
8. For the fair seed, \(E M_h^{-d_0}=O(h)\) as \(h\to\infty\).

The critical exponent is important in this list. Knowledge of the logarithmic exponent alone does not assert the constant-factor upper bound.

The equivalence of 1 and 2 follows from [the exact dilation and profile](dilation.md). Equivalence with 3 and 4 follows directly from (1), using \(q^{d_0}=2\) and \(q^\gamma=3\). For example choose \(n=\lfloor x q^h\rfloor\), where the event is empty if \(n=0\). In the reverse direction take \(h\) past stabilization at a given \(n\). By almost sure convergence 3 implies 5, first using a strictly larger threshold.

For 5 and 6 there is a useful exact formula. Let \(D\) be the number of initial singleton delays before the first 2, so \(\Pr(D=i)=2^{-i-1}\), \(i\ge0\). The remaining fair choices give an independent copy of \(X\), and
\[
 M\ \stackrel{\rm law}{=}\ q^{-D}X,\qquad
 \Pr\{M\le x\}=E\,2^{-\max(0,\lceil\log_q(X/x)\rceil)}.            \tag{3}
\]
The integrand is one at \(X=0\). It lies between \(\tfrac12\min(1,(x/X)^{d_0})\) and \(\min(1,(x/X)^{d_0})\). Divide by \(x^{d_0}\) and use monotone convergence on the bounds. This proves 5 equivalent to 6. If 6 fails, the ratio in 5 tends to infinity.

Write \(A_j=(B_j+4)/(6q^j)\) and \(A=\lim A_j\) as in the dilation argument. Since \(B_j+4\le3B_j\), the seven-step embedding gives, for every \(p>0\) and \(j\ge1\),
\[
       E X_{j+7}^{-p}\le(q^7/2)^p E A_j^{-p},\qquad
       E A_j^{-p}\le6^p E X_j^{-p}.                              \tag{4}
\]
If either limit has finite inverse moment then it is positive almost surely, and by the [zero-or-one argument](dilation.md) both martingales converge in mean to positive variables. Jensen conditioned from the limiting variables then bounds every finite inverse moment of the same order by the limiting one. Conversely bounded finite inverse moments imply the corresponding limiting bound by Fatou. Thus 6 is also equivalent to \(E A^{-d_0}<\infty\), closing the equivalence with 1 through 5 via the profile proof.

At the critical order the singleton decomposition gives
\[
                   E M_h^{-d_0}=1+\tfrac12\sum_{k=1}^h E X_k^{-d_0}.    \tag{5}
\]
The summands are nondecreasing. In the finite case they tend to \(E X^{-d_0}\) by Fatou and Jensen. In the infinite case they diverge. In particular the left side divided by \(h\) tends to \(\tfrac12 E X^{-d_0}\) in the extended reals, giving 8.

## Why the negative moment improves

We prove more generally that if \(\sup_h E X_h^{-s}=C<\infty\) at some \(s>0\), then the same holds at \(s+\eta\) for some \(\eta>0\). By the [conditional seed-2 comparison](complexity.md), at every \(n\ge j\ge3\),
\[
   E[X_n^{-s}\mid\mathcal F_j]\le5^s C X_j^{-s}.                 \tag{6}
\]
Here \(\mathcal F_j\) reveals the first \(j-1\) colors of the fixed seed. There are at least a fifth as many 2's as letters at stage \(j\) in **either** orientation. Apply Jensen to the sum of just their descendant lengths, conditioning first on that orientation. For \(j=1,2\), enlarge the constant by using the finite positive probabilities of the finitely many histories. Denote a common constant by \(K\).

Set \(Y_j=X_j^{-1}\), \(Y^*=\max_{1\le j\le n}Y_j\). We have \(Y_1=3/4\), and a single step increases \(Y_j\) by a factor at most \(3/2\). By (6) at first crossing of \(v\ge1\),
\[
 E[Y_n^s\mathbf1_{\{Y^*>v\}}]\le K(3/2)^s v^s\Pr\{Y^*>v\}.
\]
Multiply by \(\eta v^{\eta-1}\) and integrate from 1 to infinity. This yields
\[
  E Y_n^{s+\eta}\le C+
      K(3/2)^s\frac{\eta}{s+\eta}E(Y^*)^{s+\eta}.
\]
Doob's maximal inequality applied to the nonnegative submartingale \(Y_j^{s/2}\) at exponent \(2+2\eta/s\) bounds the last expectation by \(4 E Y_n^{s+\eta}\). Take \(\eta>0\) small enough to absorb it. The estimate is uniform in \(n\). This proves 6 implies 7, and 7 implies 6 by Fatou. In particular, any finite critical inverse-moment index of the positive seed-2 limit is excluded from its own set of finite orders.

## A second periodic function

In the equivalent cases above, (3) gives a more precise lower-tail expansion with \(p>d_0\) from 7,
\[
 \Pr\{M\le x\}=x^{d_0}H(\log_q(1/x))+O(x^p),\qquad
 H(t)=E\left[X^{-d_0}2^{t+\log_q X-\lceil t+\log_q X\rceil}\right].
\]
Indeed removing the positive-part cutoff in the ceiling formula changes the answer by at most \(x^p E X^{-p}\). This one-periodic function is bounded between \(\tfrac12 E X^{-d_0}\) and \(E X^{-d_0}\). It is distinct in definition from the continuous counting profile, which uses the **padded** limit \(A\). No nonconstancy is assumed.

Observation 1 in [the transfer theorem](regularity.md) follows from any of the eight equivalent conditions. Thus any of them together with a linear bound on the mean full-address multiplicity in the prescribed prefixes implies their ordinary half-density. The tests above have no empirical sampling assumptions in their statements about the full smooth language.

## Integer checks

[seed_hist.cpp](seed_hist.cpp) constructs the [histograms for seed 2](data/seed_hist.csv.gz) and their [level summaries](data/seed_levels.csv). It expands a short upper word directly, reads every lower phase using the packed decoder and then uses the two penultimate orientations. From length \(l\) and discrepancy \(\Delta\) they give the two next lengths \((3l\pm\Delta)/2\). The final orientation never affects length. The top seed is always 2.

At height 31 there are \(1\,073\,741\,824\) orientation pairs. Their lengths range from \(143\,532\) to \(589\,623\). Exactly 918 have length below \(q^{31}/2\). In particular the reference mean for this last threshold is that of the **fair-seed** experiment. The [moment table](data/seed_moments.csv) bounds
\[
 \begin{aligned}
 0.867888741286&\le E X_{31}^{-1}\le0.867888741287,\\
 0.876690891707&\le E X_{31}^{-2}\le0.876690891739 .
 \end{aligned}
\]
The rounding is done once per distinct length. A uniform bound on the second line would imply condition 7. This single measurement does not establish one.

[verify_seed.py](verify_seed.py) compares literal trees through the requested cutoff, checks minima and maxima against the separate length table and sums the squared lengths across generations to recover every canonical second moment through height 31. It verifies (1) at all \(1\le n\le214\,990\) and saves [selected stabilized counts](data/short_counts.csv). The cutoff uses the height-28 complete-tile estimate on a whole height-31 output to bound the next minimum. At \(n=214\,990\), the counts are \(U=791\,755\,408\) and \(V=105\,640\,987\,696\,471\), with \(P=13\,718\,174\,289\,826\). The shortest-tile comparison in (1) concerns all possible orientations, including those not seen in the prescribed word.
