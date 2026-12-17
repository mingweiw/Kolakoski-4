# A bound on the number of depths with low repetition

15 December 2026

The [summable band estimate](summable_bands.md) can be strengthened. The useful independence is between **separated pieces of the upward trit sequence**. Most of the exceptional event in each band can be placed on just one piece. The rest has exponentially small probability in the height. This gives a factorial tail under the canonical law and a uniform bound for observations on arbitrary smooth words.

All logarithms in this note are natural. Use \(q=3/2\), \(D_k=2\cdot3^k\), and put
\[
 \Lambda=\frac{\log 3}{\log q}=2.7095\ldots .
\]
For a site \(x\) in an interval \(I\) of any smooth hierarchy, put
\[
 m_k(x;I)=\min_{\substack{J\subset I,\ x\in J\\1\le |J|\le D_k}}
 \frac{D_k}{|J|}\#\{y\in J:z_k(y)=z_k(x)\}.
\]
This is at most the number of matches in the site's own aligned \(D_k\)-block whenever such a block is available. The option of shorter intervals requires the displayed normalization.

## A consequence for observations on any row

Take any \(\alpha\ge0\) and any fixed positive nondecreasing schedule \(R(k)\ge1\) satisfying
\[
 \limsup_{k\to\infty}
 \frac{\log R(k)}{\log k\,\log\log k}\le\alpha.
\]
For \(T\ge3\) define the fraction of logarithmic height covered at \(x\) by
\[
 H_T(x;I)=\frac1{\log T}
 \sum_{k=1}^T\frac{\mathbf1_{\{m_k(x;I)\le R(k)\}}}{k}.
\]

**Theorem.** If the canonical horizontal law \(\rho\) is nonergodic, then for every \(\epsilon>0\),
\[
 \boxed{\quad
 \lim_{T_0\to\infty}\sup_{I}
 \Pr_{x\in I}\left\{\sup_{T\ge T_0}H_T(x;I)>
                     \alpha\log\Lambda+\epsilon\right\}=0 .
 \quad} \tag{1}
\]
The outer supremum includes all smooth hierarchies and all nonempty finite intervals, with \(x\) uniform. The horizon \(T\) can depend on the site. For a polynomial schedule \(R(k)\le C k^A\) a stronger conclusion holds. For every \(c>(1+A)\log\Lambda\), the probability of **any**
\[
 H_T(x;I)>c/\log\log T,\qquad T\ge T_0, \tag{2}
\]
tends uniformly to zero. No effective starting height is asserted.

Consequently a violation of (1) or (2) proves canonical ergodicity. For example, even when \(R(k)=\lceil\exp(\tfrac12\log k\log\log k)\rceil\) at large \(k\), any limiting upper mean coverage strictly above \(\tfrac12\log\Lambda\) along any unbounded sequence of horizons and intervals suffices. In fact the probability bound below also gives the corresponding bound on mean coverage in (2).

These conclusions extend to credited fractions in aligned blocks. For each site give weight \(\min(1,R(k)/n_k)\) instead of the indicator, where \(n_k\) counts its matches in its block. This weight is at most the indicator with schedule \(R(k)\log^2(k+2)\) plus \(1/\log^2(k+2)\). The latter costs \(O(1/\log T)\) in \(H_T\). In (2) increase \(A\) by an arbitrarily small amount. Averaging over sites gives exactly the harmonic average of block credits. The [earlier dyadic theorem](../background/689.md) allows a single cap with \(\log R=o(\log H\log\log H)\) for qualitative ergodicity and also contains variance bounds. Here one obtains a quantitative restriction on the *observations*, also for positive coefficients at that growth scale, with arbitrary intervals.

**Scope.** These are tests for the canonical law. For frequencies in the particular word one still needs transfer, for example tight full-prefix multiplicities as in [the half-depth theorem](../entropy/Half_Depth.md). The separate [sparse block theorem](sparse_blocks.md) gives a direct test for the particular word.

## Localization lemma

Assume \(\rho\) is nonergodic. Use the label, prediction martingale \(P_d\), variances \(V_d\), finite predictor \(Y\) of depth \(m\), error envelopes \(R_d^{*}=\max_{m\le t\le d}\|Y-P_t\|\), and component entropy \(r>0\) from the [proof for one band](summable_bands.md). The star avoids confusing that envelope with the cap. The following constants are fixed:
\[
 0<a<1,\quad \lambda\ge1,\quad C>0,\quad
 S>\lambda\max(1,C/\log q),\quad 0<\theta<(1-a)r .
\]
Let \(b_i\to\infty\) be any sequence of positive starting heights with \(b_{i+1}/b_i\) bounded below by a constant greater than one. In band \(i\) consider integer \(k\in[b_i,\lambda b_i]\), and set
\[
 p_i=\lfloor a b_i\rfloor,\qquad s_i=\lceil S b_i\rceil.
\]
The event that some such \(k\) has an interval \(J\ni0\) with \(|J|\le e^{Ck}\) and \(d_k(J,0)\le e^{\theta k}\) is contained in
\[
 B_i\ \cup\ E_i,\quad
 \sum_i\rho(B_i)<\infty,\qquad
 \rho(E_i)\le C_0 e^{-c_0 b_i}. \tag{3}
\]
Crucially, \(B_i\) uses **only trits \(p_i+1,\ldots,s_i\)**. The event \(E_i\) uses at most the full \(s_i\)-address. The inclusion is deterministic for marked smooth hierarchies, including marks near the ends of a finite observation. The probabilities refer to the canonical address law. Constants in this note can depend on the chosen scale parameters and on the canonical predictors.

### Proof

Use the labels \(Y_j=Y(\Phi^j x)\) only for \(p_i<j\le k-m\). Their number \(l=k-m-p_i\) is at least \((1-a)k-m\). Pick \(\theta/(1-a)<r'<r\). For a sufficiently large fixed dyadic \(m\) and small fixed \(\kappa>0\), the independent-block and Hamming-ball estimates of the one-band proof give, for each proposed target word, a list of relative \(k\)-address size at most \(e^{-r'l}\). Outside an event of probability \(O(e^{-c l})\), every address at Hamming distance at most \(\kappa l\) from that target belongs to the list. The exceptional set here consists of atypically probable label strings and is **the same for all targets**. Translation of the first label to \(p_i+1\) is allowed because the input trits are independent identically distributed. More explicitly, retain blocks of \(L\) labels separated by \(m\) unused labels, choosing \(L\) large after \(m\). Their entropy per input label can be made arbitrarily close to \(r\) from below. Hoeffding's inequality for their independent information variables and a Hamming ball of size at most \(\exp(l[b(\kappa)+\kappa\log 2])\) give the stated slack.

Take
\[
 M_i=\frac1{b_i}\sum_{p_i<j\le\lfloor\lambda b_i\rfloor}
               R^{*}_{s_i-j}(\Phi^j x).
\]
Ignore finitely many initial indices for which some cutoff is below \(m\). Each term uses only trits from \(j\) to \(s_i\). Its expectation is \(O(\sqrt{V_m})\) by the maximal estimate in the preceding proof. Increase \(m\) until \(E M_i<\kappa(1-a)/(8\sqrt2)\). As before,
\[
 \sqrt{\operatorname{Var}M_i}\ \le\
 C_1\sqrt{m/b_i}
 + C_1\sum_{\substack{d=2^u\\m\le d<s_i}}
       \sqrt{d/b_i}\sqrt{V_d-V_{2d}}. \tag{4}
\]
For clarity, truncate each increment at the term's own cutoff, using zero if \(s_i-j\le d\) and otherwise \(R^*_{\min(2d,s_i-j)}-R^*_d\). Its squared mean is bounded by \(16(V_d-V_{2d})/3\) by Doob's inequality and the digit tilt. Terms at separation greater than \(2d\) are independent. Sum the remaining covariances and then use the triangle inequality over \(d\). The weights \(\mathbf1_{d<s_i}\sqrt{d/b_i}\) have bounded sums over \(d\) for fixed \(i\), and over \(i\) for fixed \(d\) by geometric growth. Thus (4) has square summable right side by weighted Cauchy–Schwarz and telescoping.

Take \(B_i=\{M_i>\kappa(1-a)/(4\sqrt2)\}\), with all finitely many initial indices allowed as full events. The probabilities sum by Chebyshev. Off \(B_i\), the target consisting of the nearest labels to \(P_{s_i-j}(\Phi^j x)\) differs from the predictor at most \(\sqrt2 b_i M_i\le\kappa l\) times for every sufficiently large index. It is fixed by the unmarked oriented \(s_i\)-tile.

For \(E_i\) include atypical strings at any of the tested heights, marks within \(\lceil e^{C\lambda b_i}\rceil\) of a tile end, and marks belonging to the indicated lists with a witnessing interval wholly inside the tile. The endpoint cost is exponentially small by \(S\log q>C\lambda\). Conditional on the tile, the interval covering argument of the preceding proof costs at most \(2e^{\theta k-r'l}\) for the list at height \(k\). This is exponentially small by \(r'(1-a)>\theta\), even after summing over all heights. All three exceptions are \(s_i\)-address events. This proves (3).

## Factorial tails

First, under \(\rho\) itself the number of bands with any witness in the localization lemma has every finite exponential moment. Split indices into finitely many residue classes making the intervals of trits disjoint within each class. The \(B_i\)'s in a class are independent. For their sum \(Z\), with \(\mu=\sum_i\rho(B_i)\) over that class,
\[
 \Pr\{Z\ge t\}\le \frac{\mu^t}{t!},\qquad t\ge1. \tag{5}
\]
This follows by taking the expectation of \(\binom{Z}{t}\). The chance of \(t\) or more events \(E_i\) is at most the sum of their probabilities from index \(t\) on, decaying at least as fast as \(\exp(-c e^{c't})\), indexing from 1. A union bound proves the claim for the total, with a bound of the form \(\exp(-c t\log t)\) at large \(t\). This strengthens summability of the individual band probabilities.

For the physical word, we need a separate last observation. Given \(k\), any event \(A\) determined by a \(k\)-address, and any \(R\ge1\), one has
\[
 \Pr_{x\in I}\{z_k(x)\in A,\ m_k(x;I)\le R\}
        \le 2R\,U_k(A). \tag{6}
\]
For each address separately, take a witnessing interval at each such site. An inclusion-minimal subfamily covering their union has overlap at most two. Each retained interval contains at most \(R|J|/D_k\) copies. Sum first over intervals, then over the addresses in \(A\). No partition or choice rule independent of the word is needed.

## Counting the bands on the actual word

Choose \(\lambda>1\), \(b_i=\lambda^i\), \(C>\log 3\), \(S>C\lambda/\log q\) and \(0<a<1\). Use half-open bands in counting, with the closed bands of (3) as upper bounds. Choose an integer \(d\) so that \(a\lambda^d>S\). Ignore finitely many initial bands. In each class modulo \(d\) the trit pieces are disjoint, and the events (3) at all earlier bands are visible from every tested address in a later band of that class. Take any allowable \(\theta>0\). The intervals in the definition of \(m_k\) have size \(\le e^{Ck}\) at large \(k\).

At a fixed large horizon \(T\), put
\[
 R_*=\max_{1\le k\le T}R(k),\quad
 L=\log(TR_*),\qquad t=\left\lceil(1+\xi)L/\log L\right\rceil
\]
for an arbitrary constant \(\xi>0\). Disregard all \(b_i<L^2\). At every remaining height \(R_*\le e^{\theta k}\). A hit means an actual site satisfies \(m_k(x;I)\le R(k)\) for some \(k\) in the band up to \(T\). If a class contains \(t+1\) hit bands, use a height \(k\) of its last hit. Either at least \(t\) earlier \(B_i\)'s occurred, or at least one earlier \(E_i\) with \(b_i\ge L^2\) occurred. These are address events at \(k\). **Only the last hit is charged the cap.** By (5), (6) and a union bound over at most \(T\) possible last heights, the probability for any class is at most
\[
 2dTR_*\left(\frac{\mu^t}{t!}+C_2e^{-c_2 L^2}\right)
       \le e^{-\xi L/2} \tag{7}
\]
for large \(T\), taking \(\mu\ge1\) to bound all class sums. Indeed \(t\log t=(1+\xi+o(1))L\). The factor \(T\) explicitly pays for the freedom to choose a last height on the physical grid.

Outside that exception the harmonic sum in the numerator of \(H_T\) is at most
\[
 O(\log L)+dt\log\lambda. \tag{8}
\]
The initial heights cost \(O(\log L)\). Each remaining hit band costs at most \(\log\lambda+O(1/b_i)\), with summable errors. When \(\alpha>0\), the upper limit of \(L/(\log L\,\log T)\) is at most \(\alpha\), and when \(\alpha=0\) it is zero. In the polynomial case it is enough to use \(L\le(1+A)\log T+O(1)\). The product \(d\log\lambda\) can approach \(\log\Lambda\) from above by taking \(C\downarrow\log3\), \(\lambda\downarrow1\), \(S\downarrow\Lambda\), \(a\uparrow1\) and the least admissible \(d\). The constants need only be fixed once for any specified slack. Taking \(\xi\) small proves the single-horizon bounds with slack. The error probability in (7) also makes the exceptional contribution to the mean negligible.

Finally apply those bounds at \(T=2^n\). Since \(L\ge n\log2\), the exceptional probabilities sum uniformly over \(I\). Between consecutive horizons use monotonicity of the numerator and ratios of normalizing factors tending to one. This proves (1) and (2).

### Dyadic observations alone

For the list \(k=2^i\) use singleton bands \(\lambda=1,\ b_i=2^i\). Two residue classes suffice since \(\Lambda<4\). With \(n\) tested heights, a common cap \(R_*\) and \(L=\log(nR_*)\), the union in (7) costs \(n\) in place of \(T\). Thus with probability tending to one uniformly, the number of successes is at most
\[
 O(\log L)+2\left\lceil(1+\xi)L/\log L\right\rceil .
\]
This form is useful when \(L\to\infty\) and \(L=O(n\log n)\). For \(R_*=2^{An}\) with \(A>0\) it gives at most \((2A\log2+o(1))n/\log n\) successes in the upper-bound sense. For \(R_*=1\) the sharper bound is \(O(\log n/\log\log n)\). These conclusions concern success at the sampled **site**. For average cap credit one may again increase the cap, for example by a factor \(n^2\), and add \(1/n^2\) per site and height. No rate for obtaining these asymptotics on the actual word is known.
