# Canonical cylinder masses from two length trees

15 December 2026

Let \(\mathcal S_n\) be the set of all length-\(n\) smooth words over 1 and 2 and let \(\rho\) be the canonical stationary measure on two-sided smooth words. Every \(w\in\mathcal S_n\) has positive mass. Define, for **real** \(s\),
\[
       Z_s(n)=\sum_{w\in\mathcal S_n}\rho[w]^s,\qquad
       \mathcal H(n)=-\sum_{w\in\mathcal S_n}\rho[w]\log\rho[w].
\]
In particular \(Z_0(n)=P(n)\), the full smooth complexity, and \(Z_2(n)\) is the chance of a match between two independent canonical windows. We calculate the entire distribution of the masses at a given \(n\), and the exponent for every real moment. This concerns the canonical law and the full language. It does not assume frequencies along the prescribed Kolakoski orbit.

## Statements

Let \(q=3/2\), \(s_*=\log 2/\log 3\). For the **literal seed 2**, choose independent fair entering colors on successive integrations and denote the lengths by \(L_j\). Use the pressure
\[
      \Psi(t)=\lim_j j^{-1}\log E L_j^t
\]
of [the complexity theorem](complexity.md). It is finite, strictly increasing and onto, with \(\Psi(0)=0,\ \Psi(1)=\log q\). Write \(t=t(s)\) for the unique solution of
\[
                       \Psi(t)=s\log 3-\log 2 .
\]

**Theorem 1.** For every real \(s\),
\[
                        \boxed{Z_s(n)=n^{1-t(s)+o(1)}.}             \tag{1}
\]
For \(s\ne1\), the Rényi entropy \(\log Z_s(n)/(1-s)\), divided by \(\log n\), therefore tends to \((1-t(s))/(1-s)\). At \(s=0\) this is \(1+d\) in the complexity theorem. The following one-sided constant-factor estimates hold at the exponents themselves, with positive constants depending only on \(s\).
\[
 \begin{array}{ll}
 Z_s(n)\ge c_s n^{1-t(s)} & (s<s_*\ \text{or}\ s>1),\\
 Z_s(n)\le C_s n^{1-t(s)} & (s_*<s<1).
 \end{array}                                                     \tag{2}
\]
At the interior index \(s=s_*\), set \(a=2^{-s_*}\). There are explicit two-sided linear bounds for every \(n\ge1\),
\[
 2a+\tfrac12 a(n-1)\ \le Z_{s_*}(n)\le 2a+(1-a)(n-1).              \tag{3}
\]
At \(s=1\), \(Z_1(n)=1\). The Shannon entropy has a separate exact formula below. See [the stopped entropy argument](word_entropy.md) for its asymptotics and the comparison with sampling uniformly from \(\mathcal S_n\).

The main finite result uses just two histograms at each height, even when \(\#\mathcal S_n\) is very large. The derivative \(D\) lists the run lengths and trims a singleton at each exposed end of that list. Let \(H=H(w)\) be the first number of derivatives reducing a nonempty word to length at most one. Let \(e=|D^H w|\) be that terminal length. By the [cylinder rule](returns.md),
\[
                          \rho[w]=3^{-H}2^{-e}.                  \tag{4}
\]

Use **padded integration** as in the complexity proof. Integrate a word by alternating runs of the indicated lengths, choosing the entering color fairly, and attach one extra site on each side with color opposite to the adjacent run. The two images of the empty word are \(12,21\). Define
* \(B_k\) to be the random length after \(k\) padded steps from the empty word,
* \(C_k\) to be the random length after \(k\) padded steps from a fair singleton.

The index here starts at \(B_0=0\). Thus \(B_{k+1}\) is the length in generation \(k\) of [the strong bispecial table](data/strong_levels.csv). For \(n\ge1\) write
\[
 \begin{array}{ll}
 F_k=E(n-1-B_k)_+,&G_k=E(n-1-C_k)_+,\\
 X_k=G_k-F_{k+1},&Y_k=F_k-G_k.
 \end{array}
\]

**Theorem 2.** The number \(N_{j,e}(n)\) of words with a specified pair \((H,e)\) at height \(j\ge1\) is
\[
 \boxed{\begin{aligned}
 N_{j,0}(n)&=2^j(Y_{j-1}-X_{j-1}),\\
 N_{j,1}(n)&=2^j(2X_{j-1}+Y_{j-1}-2Y_j).
 \end{aligned}}                                                  \tag{5}
\]
The only height-zero words here are the two singletons when \(n=1\). In particular
\[
 \boxed{\Pr_\rho(H>k)=q^{-k}Y_k},\qquad 0\le X_k\le Y_k\le q^k,      \tag{6}
\]
and the exact natural-log entropy is
\[
 \mathcal H(n)=\log2+\sum_{k\ge0}q^{-k}
    \left(\tfrac23\log2\, X_k+
               \left(\log3-\tfrac23\log2\right)Y_k\right).         \tag{7}
\]
Only finitely many terms contribute.

## Weighted extension counts

All smooth words extend on either side and every such cylinder has the probability in (4). Sum \(\rho[uwv]^s\) over the legal choices \(u,v\in\{1,2\}\), subtract the two corresponding one-sided sums and add \(\rho[w]^s\). Summing this difference over words \(w\) of length \(m\) gives \(Z_s(m+2)-2Z_s(m+1)+Z_s(m)\). If one side has a unique extension the whole contribution cancels. Indeed that letter is forced even after extension on the other side, with the same cylinder mass by stationarity and extendability.

A word of length at least two allowing both extensions on both sides has singleton end runs. In this case each extension at either end corresponds to adding a digit 1 or 2 to the derivative, including when \(w=12,21\). All four kinds of mass in the difference scale by \(1/3\) under passage from derivative to word. Conversely each padded child of a word allowing both choices on both sides again allows them. This accounts for every possible nonzero difference. See [the unweighted counting proof](complexity.md) for the extension bijections.

Put \(a=2^{-s}, b=3^{-s}, r=2b\). At the empty word the total is
\(\alpha=2ab+2b-4a+1\). At the two singletons together it is
\(\beta=2(ab-2b+a)\), since each singleton has three legal enclosing pairs, each triple of mass \(1/6\). Summing the second differences twice from \(Z_s(0)=1,\ Z_s(1)=2a\) gives
\[
       Z_s(n)=1+(2a-1)n+\sum_{k\ge0} r^k(\alpha F_k+\beta G_k).
\]
As \(\alpha+\beta=(1-2a)(1-r)\) and \(F_0=n-1\), telescoping yields
\[
 \begin{aligned}
 Z_s(n)&=2a+\sum_{k\ge0}r^k(A X_k+B Y_k),\\
 A&=2b(2a-1),\qquad B=2(ab+b-a).
 \end{aligned}                                                   \tag{8}
\]
Here the coefficient \(B\) without a subscript is distinct from the random lengths.

The functions \(3^{-js}2^{-es}\) of real \(s\), for distinct pairs \((j,e)\), are linearly independent in a finite sum. Their bases are distinct by unique prime factorization. Equate coefficients in (8) using (4). This gives (5) and the height-zero coefficient \(2(1-Y_0)\). Multiply (5) by the respective masses and add. The probability at height \(j\ge1\) is \(q^{1-j}Y_{j-1}-q^{-j}Y_j\), proving the survival formula. Differentiating (8) at \(s=1\) gives (7), since both coefficients then vanish.

There are stochastic inequalities \(B_k\le C_k\le B_{k+1}\). In each comparison couple the starting words by prefix, empty to singleton or singleton to the matching first letter of a fair pair. Padded integration with the same entering color preserves the prefix. If there are extra digits, the first site of their integral supplies the closing flank of the shorter word. This works also for the empty input with the two choices labeled by the same left flank. The expectations are \(4q^k-4,\ 5q^k-4,\ 6q^k-4\), since one step on a complementary distribution takes the mean \(l\) to \(ql+2\). Thus \(X_k,Y_k\) are nonnegative, both bounded by \(q^k\) and both eventually equal to \(q^k\) for fixed \(k\) as \(n\) increases. Nonnegative \(N_{k+1,0}\) gives the additional order \(X_k\le Y_k\). This proves Theorem 2. At \(s=s_*\), \(r=1\), \(A=2a-1<B=1-a\), and \(\sum_k(X_k+Y_k)=n-1\). The order gives the lower bound (3) via \((A+B)/2=a/2\).

## Converting moments to first passages

Both coefficients of (8) are positive for \(s<1\), negative for \(s>1\). For the second one use \(B=2a((1/3)^s+(2/3)^s-1)\). When \(s>1\) we have \(rq<1\) and \(A+B=2a(3b-1)\). Thus (8) becomes
\[
  Z_s(n)=\sum_{k\ge0}r^k\big(|A|(q^k-X_k)+|B|(q^k-Y_k)\big).       \tag{9}
\]
On a fair padded branch put \(\tau(x)=\min\{k:B_k>x\}\). The lengths increase strictly. The integral from 0 to \(n-1\) of \(\Pr\{B_k\le x<B_{k+1}\}\) is \(F_k-F_{k+1}=X_k+Y_k\). The integral over the full positive half-line is \(2q^k\). Use (8) for \(s<1\) and (9) for \(s>1\). Up to two positive constants depending only on \(s\) this gives
\[
  Z_s(n)\asymp_s
   \begin{cases}
   1+\displaystyle\int_0^{n-1} E r^{\tau(x)}\,dx & (s<1),\\[4pt]
   \displaystyle\int_{n-1}^\infty E r^{\tau(x)}\,dx & (s>1).
   \end{cases}                                                   \tag{10}
\]
A factor \(1/r\) has been absorbed into the constants.

For the literal seed 2 set \(T=T(x)=\min\{j:L_j>x\}\). By the [seven-step comparison](weak_tails.md),
\[
                      L_k\le B_{k+1}\le L_{k+7}
\]
in stochastic order for every \(k\). Indeed follow the 2 of a pair for the lower comparison. For the upper one embed an interior transition with margins of at least three in the seventh literal row, and expand its padded descendants inside the following rows. The first-passage events are determined at a single height since the lengths are nondecreasing. Hence \(\tau\) is between \(T-6\) and \(T+1\) in stochastic order, so \(E r^\tau\asymp_s E r^T\).

We claim
\[
                         E r^{T(x)}=x^{-t+o(1)},\qquad
                          r=\exp(-\Psi(t)).                       \tag{11}
\]
At large \(x\), \(T\) lies between positive constant multiples of \(\log x\), and \(x<L_T\le2x\). Write \(g_j(t)=E L_j^t\). For the upper bound sum \(r^jg_j(t)\) over the indicated integer range. Each term is \(\exp(o(\log x))\) by the pressure limit. The sum dominates \(E r^T L_T^t\).

For the lower bound suppose first that \(\Psi\) is differentiable at \(t\ne0\), and put \(v=\Psi'(t)>0\). Under the probability with density \(L_j^t/g_j(t)\), we have \(\log L_j/j\to v\) in probability. For example the upper tail at \(v+\eta\) is bounded by \(g_j(t+c)e^{-jc(v+\eta)}/g_j(t)\), exponentially small for small fixed \(c>0\). Use \(t-c\) for the other side. The ordinary probability of the band \(v\pm\eta\) is at least
\[
             (1-o(1))g_j(t)\exp(-j(tv+|t|\eta)).
\]
For \(t>0\) choose \(j=\lceil\log x/(v-2\eta)\rceil\). In the band \(T\le j\), hence \(r^T\ge r^j\). For \(t<0\) use \(j=\lfloor\log x/(v+2\eta)\rfloor\), for which \(T>j\) and again \(r^T\ge r^j\). Apply this bound on the band, cancel \(r^j g_j(t)\) on the logarithmic scale and let \(\eta\downarrow0\). This proves the lower rate \(-t\). At \(t=0\) the assertion is immediate. Differentiability points are dense by convexity. Since \(T\le C\log x\), the normalized logarithm on the left of (11) is uniformly Lipschitz in \(\log r\), proving (11) throughout.

For \(s<1\) we have \(t<1\), while for \(s>1\) we have \(t>1\). Integrate (11) between the appropriate endpoints in (10), bounding the integrand by the powers with exponents \(-t\pm\eta\). This proves (1) with \(s=1\) supplied by normalization.

## Constant-factor bounds at the limiting exponent

Fix \(t\) and set \(a_j=r^j g_j(t)>0\). Since \(\log a_j=o(j)\), for every fixed \(m\) there are arbitrarily large \(j\) such that \(a_{j-i}\le 2a_j\) simultaneously for \(1\le i\le m\). Otherwise one can keep stepping back by at most \(m\) and more than doubling until reaching a fixed finite initial segment. This would force exponential decay of \(a_j\). Applying the same argument to \(1/a_j\) gives arbitrarily large \(j\) with \(a_{j-i}\ge a_j/2\) for all these \(i\).

For large \(x\) take \(m\) an upper bound for \(T(x)\), whose minimum is then at least three. At a stop of height \(i\), the [conditional comparison of literal moments](complexity.md) gives
\[
 E[L_j^t\mid\text{stopped history}]
       \le C_t L_i^t g_{j-i}(t)
                    \quad(t<0\ \text{or}\ t>1,\ j>m).
\]
For \(0<t<1\) the reverse inequality holds with a positive constant. One may reveal the current color before applying the estimate. The length stop is measurable before this extra reveal and the fresh colors are still independent. Thus in the first case \(a_j\le C_t E[r^T L_T^t a_{j-T}]\). Take \(j\) from the first sequence above and divide by \(a_j\). This gives \(E r^T\ge c_t x^{-t}\), with no dependence of the constant on \(m\). Use the second sequence for the reverse bound when \(0<t<1\). Integration proves (2), finishing Theorem 1.

## Finite cylinder distributions

The two trees now run through generation 30 from the pairs \(12,21\) and the singletons \(1,2\), respectively. Their [pair](data/strong_levels.csv) and [singleton](data/single_levels.csv) length histograms are compressed in [strong_hist.csv.gz](data/strong_hist.csv.gz) and [single_hist.csv.gz](data/single_hist.csv.gz). The minimum of \(B_{31}\) is \(1001870\). Thus \(F_{31}=0\) for \(n\le1001871\), and the ordering of the lengths forces every higher hinge to vanish. In particular \(C_{30}\) is needed even though its minimum is only \(747981\).

The tables permit exact evaluation at **any** length up to that cutoff. [verify_renyi.py](verify_renyi.py) computes the [cylinder counts](data/cylinder_counts.csv) and [entropy statistics](data/word_entropy.csv) at selected lengths. At each of them it verifies the count against the unweighted hinges and sums the canonical masses exactly, checking (6) at each height. At each generation it checks the size, first two length sums and complement pairing. Literal expansions of both trees agree through generation 12. Direct enumeration of every smooth word agrees with (5) through length 80.

Here \(U_n\) is uniform on the smooth words, entropy and divergence use natural logarithms and overlap is \(1-\|\rho_n-U_n\|_{\rm TV}\). Values shown are rounded. The downloadable entropy and divergence columns give certified floors in units of \(10^{-12}\).

| \(n\) | Smooth words | \(E_\rho H\) | Entropy | \(D(\rho_n\Vert U_n)\) | Overlap |
|---:|---:|---:|---:|---:|---:|
|10|50|3.000000|3.886296|0.025727|0.931852|
|100|13810|8.085353|9.490171|0.042977|0.922572|
|1000|6867214|13.900476|15.665262|0.077007|0.815713|
|10000|3515336926|19.466766|21.884917|0.095484|0.817087|
|100000|1713660526850|25.062124|28.127424|0.042228|0.939193|
|1000000|912143297883050|30.925767|34.374485|0.072333|0.822307|
|1001871|916161239788458|30.929290|34.379608|0.071605|0.823428|

The variations in overlap are substantial at these lengths. Any limiting assertion about overlap requires its own proof.

The [raw level-set theorem](raw_levels.md) applies these moment bounds to local information along an individual ray. It gives exact Hausdorff and packing dimensions for the levels at the fair and canonical growth rates.
