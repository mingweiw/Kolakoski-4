# A positive Shannon threshold from complementary ergodic components

In the nonergodic alternative for the canonical Kolakoski law, almost every large oriented expansion tile must put nearly all of its short addresses on a set occupying an exponentially small fraction of the address table. The exponential rate is at least **0.415885 nats per level** with the component and cycle estimates below. This gives a positive threshold in the entropy tests of shannon.md.

## Statement

Write \(\rho\) for the canonical stationary law, \(D_h=2\cdot3^h\), and \(q=3/2\). An address of height \(h\) records the digit and the first \(h\) ancestor trits, each specifying singleton, first in double or second in double. Equivalently it records the oriented \(h\)-tile and the position within it. The reference law is uniform on these \(D_h\) addresses. An oriented tile includes its seed and starting colors. For \(1\le h\le H\) let \(p_T\) be the distribution of \(h\)-addresses at uniform positions of the \(H\)-tile \(T\).

Use natural logarithms and write \(b(t)=-t\log t-(1-t)\log(1-t)\). Set

\[
 \epsilon=\frac{4403}{3\cdot27627163},\qquad
 r_*=\frac{3-\epsilon}{5-\epsilon}\,
               b\left(\frac{1+\epsilon}{2}\right)
       =0.41588536\ldots .
\]

The numerical rate uses [Rao's cycle bound](https://www.arthy.org/kola/kola.php) and the [three-fifths component inequality](https://chatgpt.com/space/page_063964dd70e08191b0e6238e2b67c089). The proof also gives a version using the true entropy of a single backward component choice in place of \(r_*\).

**Concentration theorem.** If \(\rho\) is not horizontally ergodic, then for any \(0<r<r_*\) and \(\delta>0\), as \(h\to\infty\), uniformly for \(H\ge h\), all but \(o(1)\) of the \(H\)-tile law \(\Pr(T)=|T|/D_H\) satisfy

\[
 \exists\,S_T\subseteq\{\text{height-}h\text{ addresses}\},\qquad
 |S_T|\le D_h e^{-rh},\qquad p_T(S_T)\ge1-\delta . \tag{1}
\]

In particular, writing \(I(T)=\sum_z p_T(z)\log(D_hp_T(z))\), for every \(\theta<r_*\),

\[
 \Pr_T\{I(T)\le\theta h\}\longrightarrow0. \tag{2}
\]

One can therefore prove canonical ergodicity by showing just a positive physical fraction of full types violates (1) at unbounded short heights. There is no requirement to estimate a typical entropy deficit to vanishing relative error.

## Consequences in the prescribed word

Take the first \(D_H\) sites of \(W=221121\ldots\) and choose \(h=h(H)\le H\) tending to infinity, for example \(h=\lfloor H/3\rfloor\). Write \(n_z\) for the full address multiplicities and \(N\) for the number of sites in complete \(H\)-tiles. Define

\[
 A_H=\frac1{D_H}\sum_z n_z\log n_z,\qquad
 I_H=\frac1N\sum_{T\ {\rm complete}} |T| I(T),
\]

with repetitions included and zero terms omitted.

* If \(A_H=O(1)\) and \(\liminf I_H/h<r_*\) along any unbounded sequence of heights, the canonical law is ergodic. If \(A_H\) is bounded also on a possibly different set of heights with bounded gaps, every word in \(W\) has its canonical frequency. This includes ordinary half-density.
* The same implications hold with \(I_H\) replaced by \(\log K_H\), where \(K_H=N^{-1}\sum_T |T|D_h\sum_z p_T(z)^2\). Jensen's inequality gives \(I_H\le\log K_H\).
* There is a test without a global entropy hypothesis. Take just one complete occurrence of each distinct \(H\)-tile type in the prefix that satisfies \(I(T)\le\theta h\), for any fixed \(\theta<r_*\). If these copies contain at least \(\gamma D_H\) sites for some \(\gamma>0\) along an unbounded sequence, the canonical law is ergodic. If this holds at heights with bounded gaps, then \(3/2\) is a cluster value of the prefix means, and any ordinary density has to be one half. These last conclusions also hold using the types violating (1) instead.

These are sufficient tests. No such asymptotic hypothesis is proved here for \(W\).

For the first assertion the distribution \(\nu\) of a marked site in the complete tiles has relative entropy at most \((D_H/N)A_H+\log(D_H/N)\) with respect to uniform \(H\)-addresses. Each complete occurrence count is bounded by \(n_z\), and \(D_H-N\le2^H\). Thus if a set has canonical probability \(u\) its \(\nu\)-probability is at most \((D(\nu\|\rho)+\log 2)/\log(1/u)\), by grouping the event against its complement. Applied to (2), this forces \(\liminf I_H/h\ge r_*\) in the nonergodic case. Once canonical ergodicity holds, bounded \(A_H\) on a bounded-gap set gives all frequencies by the entropy truncation estimate (6) of shannon.md.

For the final test, taking one copy gives exactly the canonical mass of those selected types when the number of their sites is divided by \(D_H\). Thus (1) or (2) proves ergodicity. For gaps bounded by \(b_0\), take the previous tested \(D_H\le M\), so \(D_H/M\ge3^{-b_0}\) eventually. Every raw prefix limit at lengths \(M\) contains a stationary submeasure of mass at least \(\gamma3^{-b_0}\) dominated by \(\rho\). Indeed retain just the selected copies within that previous prefix and pass to a subsequential limit, normalizing by \(M\). Starts and ends cost at most \(2\cdot2^{H+1}/M=o(1)\) for stationarity. For a nonnegative local test, omit the fixed boundary strips of each selected tile with the same vanishing cost. Each remaining address appears at most once and its test value is fixed by the marked tile. The canonical expectation bounds the retained integral since \(D_H/M\le1\). This proves domination. By ergodicity the submeasure is a multiple of \(\rho\). The endpoint rule (6) in mass.md now gives the assertions about cluster values and ordinary density.

## The entropy of a backward component choice

Let \(\sigma\) be the law of the horizontal ergodic component \(e\) in \(\rho\), let \(m(e)\) be its mean digit, and let \(\tau=(m/q)\sigma\). Write \(D e\) for the normalized parent law at run starts. Under \(\tau\), \(D\) is measure preserving and mixing, since the component labels are a factor of the independent trit shift under the equivalent digit-tilted marked law. This construction is described in mass.md. If \(e_j\) is the label of the row at ancestor \(j\) of a canonically sampled site, then \(e_j=D^j e_0\) almost surely, \(e_0\sim\sigma\), and \(e_j\sim\tau\) for \(j\ge1\).

We recall the two possible inverse fibers under \(\tau\). At a given parent \(v\), the cut system is the parent shift with a color alternating at each step, and the return time is the current digit of the parent. With independent fair starting color this system is ergodic unless \(v\) has a horizontal period-two factor. Indeed the nonconstant color character of an invariant function would have to be a \(-1\) eigenfunction on the parent. If such an eigenfunction exists, the two graphs of opposite alternating phases are the ergodic pieces, of equal cut probability. Returning to the physical row gives one self-complementary child or two distinct complementary children. Both graphs have the same mean return time \(m(v)\). Thus for \(e\sim\sigma\), conditional on \(D e=v\), the children in a two-point fiber have equal probabilities. Passing to \(\tau\) multiplies those probabilities by \(m(e)/q\); the two complementary means sum to \(2q\). A singleton child has mean \(q\). We denote the resulting probabilities by \(w(e\mid v)\).

Choose a measurable ternary label \(\beta(e)\), zero for a self-complementary component, and \(+\) or \(-\) for the two members of any complementary pair. For example order the probabilities of a fixed enumeration of finite cylinders lexicographically. Thus \(\beta(e)\) and \(D e\) together distinguish the child. Put

\[
 r_0=\int -\log w(e\mid De)\,d\tau(e).
\]

This is the mean conditional entropy of the inverse choice. In the nonergodic case the parent has a period-two factor with \(\tau\)-probability at least \((3-\epsilon)/(5-\epsilon)\) by the three-fifths bound, since \(|m(e)/q-1|\le\epsilon\) by the cycle estimate. Each split then contributes conditional entropy at least \(b((1+\epsilon)/2)\). Hence \(r_0\ge r_*\).

Consider the true word \(B_h=(\beta(e_0),\ldots,\beta(e_{h-1}))\). Under \(\tau\) the probability of any particular label word given \(e_h\) is zero or the product of its \(h\) successive inverse probabilities. Indeed \(D\) is deterministic, and given the terminal component there is at most one inverse path with those labels. Earlier labels are sampled from the inverse conditional law because all later components are determined by the current one.

Fix a small \(\xi>0\). Call a path typical if the sum of its \(h\) negative log inverse probabilities is at least \((r_0-\xi)h\). This event has probability tending to one by the ergodic theorem under \(\tau\), and hence under \(\sigma\) by equivalence. For each fixed word \(b_0\),

\[
 \Pr_\rho(B_h=b_0,\ {\rm typical})
 \le (1-\epsilon)^{-1}\exp(-(r_0-\xi)h). \tag{3}
\]

Here the label word starts under \(\sigma\), so we used \(d\sigma/d\tau\le(1-\epsilon)^{-1}\) after integrating the conditional estimate. No assumption that labels determine a whole row, or the unobserved terminal component, is needed.

## Predicting the labels from a tile alone

For any \(m\ge h\), the oriented \(m\)-tile \(T_m\) containing the marked site admits a deterministic predictor \(P_{m,h}(T_m)\) of \(B_h\) such that

\[
 \sup_{m\ge h}\,\mathbb E_\rho\,
    d_{\rm Ham}\big(P_{m,h}(T_m),B_h\big)=o(h).
 \tag{4}
\]

Here \(d_{\rm Ham}\) counts mismatched coordinates. We detail what information is available. The component label \(\beta\) is a measurable function of the raw row, so a fixed finite window of radius \(R\) predicts it with error at most any prescribed \(\eta>0\) under \(\rho\) for suitable \(R\). At ancestor \(j\ge1\) the digit has probabilities \(1/3,2/3\) and the following trits are independent uniform. Its marked row therefore has density equal to its digit divided by \(q\) relative to \(\rho\). The same window predictor has error at most \(4\eta/3\) there. Given \(T_m\) **and the offset**, we can read that window at ancestor \(j\) unless it meets an end of the \((m-j)\)-tile. This exception has probability at most \((8R/3)q^{-(m-j)}\) by the uniform marked table and the same tilt. Summing over \(j<h\) gives expected Hamming error at most \(4h\eta/3+O(R)\), uniformly for \(m\ge h\).

The offset can be removed. Given \(T_m\), the offset is uniform even conditional on the horizontal component \(e_0\). Translate an occurrence at a tile start to each of its positions within that component and use horizontal stationarity. As \(B_h\) is a function of \(e_0\), the offset is conditionally independent of \(B_h\) given \(T_m\). The coordinatewise most probable label given just the type therefore does at least as well as the preceding procedure. Taking these most probable labels and then letting \(\eta\) decrease proves (4). This is the tile prediction argument of vectors.md, here applied to a fixed ternary label.

## Short addresses conditioned on a large tile

Let \(Z\) be the short address and \(T_h=T_h(Z)\) its tile type. Call a short type good if, conditional on that type, the probability of a typical path with \(d_{\rm Ham}(P_{h,h},B_h)\le\xi h\) is at least \(1/2\). By (3)'s typicality statement and (4), the probability of a type that is not good tends to zero.

For each large type \(T\) let \(S_T\) consist of the short addresses with good type and
\(d_{\rm Ham}(P_{h,h},P_{H,h}(T))\le2\xi h\). This definition uses only the two deterministic predictors and the good-type set. Under the unconditional uniform short-address law, for any fixed ternary target \(b\), the probability of a good type with prediction within \(2\xi h\) of \(b\) is at most twice the probability of a typical true word within \(3\xi h\) of \(b\). This follows by conditioning on the short type. Apply (3) and count the ternary Hamming ball to obtain, for \(3\xi<1/2\),

\[
 \frac{|S_T|}{D_h}
 \le \frac{2}{1-\epsilon}
 \exp\!\left[-h\big(r_0-\xi-b(3\xi)-3\xi\log2\big)\right].
 \tag{5}
\]

Choose \(\xi\) sufficiently small that this is at most \(e^{-rh}\) eventually. The estimate is uniform in the target, hence in \(T\).

In the joint canonical experiment the predictions from \(T_h\) and \(T_H\) are both within \(\xi h\) of the same true word with probability tending to one, uniformly in \(H\ge h\). Thus \(\Pr(Z\notin S_{T_H})=o(1)\). Conditional on \(T_H=T\), the short address has exactly the empirical distribution \(p_T\). Averaging and Markov's inequality give (1). Finally, binary grouping of the relative entropy gives \(I(T)\ge p_T(S_T)rh-\log 2\), proving (2). The same proof works for every \(r<r_0\) when the actual inverse entropy is used.

## A tradeoff allowing an increasing global entropy deficit

Take \(h=\lfloor H/3\rfloor\). The following condition suffices for canonical horizontal ergodicity, even if neither normalized deficit tends to zero:

\[
 \boxed{\displaystyle
 \limsup_{H\to\infty}
 \left(\frac{A_H}{\log\log H}+\frac{I_H}{r_* h}\right)<1.} \tag{6}
\]

The upper limit can be restricted to a set of heights with bounded gaps. The deficits can trade off differently at different heights. This extends the concentration argument of entropy_rates.md to local losses of positive linear order. The conclusion here is canonical ergodicity. Transfer to all ordinary frequencies still needs control such as bounded \(A_H\) on a bounded-gap set.

Suppose for contradiction that \(\rho\) is nonergodic. Choose \(0<\zeta<1/8\) such that eventually at every tested height

\[
 a_H+\theta_H\le1-4\zeta,\qquad
 a_H=A_H/\log\log H,\quad \theta_H=I_H/(r_*h).
\]

Let \(d\) be the largest tested height at most \(H/(\log H)^2\), and \(m=h-d\). Thus \(m/h\to1\). For the marked law \(\nu\) on complete native tiles we have
\(D(\nu\|\rho)\le A=(D_H/N)A_H+\log(D_H/N)=A_H+o(1)\)
at the full address level. In particular, by binary grouping, any full-address event of canonical probability at most \(\exp(-c(\log H)^2)\) for fixed \(c>0\) has \(\nu\)-probability tending to zero.

### Local labels with exponentially small exceptional probability

Choose \(u>0\) so small that \(r_*/(r_*-u)<1+\zeta/2\). Approximate \(\beta(e_j)\) by a ternary function \(Y_j\) of the ancestor's digit and a fixed number \(d_0\) of its trits. For \(j\ge1\), this is the same function of trits \(j,\ldots,j+d_0\) at each index. Its error can be made arbitrarily small by increasing \(d_0\), because addresses recover the entire row. In particular every consecutive block of \(L\) labels starting at \(j\ge1\) has entropy at least \(L(r_0-u/8)\). Indeed the true labels have entropy at least \(Lr_0\) by conditioning on their terminal component and using the inverse probabilities. Approximation with error \(v\) per letter loses at most \(b(v)+v\log 2\) per letter, by recording an error flag and one of two alternatives at an error.

There exists a small fixed \(\kappa>0\) depending only on \(u\), and a good event \(G\) determined by \(Y=(Y_1,\ldots,Y_m)\), with \(\rho(G^c)\le e^{-cm}\) for some \(c>0\), such that **every** fixed ternary word \(z\) of length \(m\) satisfies

\[
 \rho\{G,\ d_{\rm Ham}(Y,z)\le\kappa m\}
 \le e^{-(r_*-u)m}. \tag{7}
\]

Indeed take \(L\) fixed and sufficiently large compared with \(d_0/u\). Keep blocks of length \(L\) separated by \(d_0\) omitted labels, stopping before an incomplete block. Kept blocks use disjoint trits and are independent with the same distribution. The sum of their negative log probabilities has expectation at least \((r_0-u/4)m\) for large \(m\). The summands are bounded on their fixed finite support. By the bounded-variable concentration inequality the event that this sum is below \((r_0-u/2)m\) has exponentially small probability. Let \(G\) be its complement. Each word satisfying \(G\) has probability at most \(e^{-(r_0-u/2)m}\). Choose \(0<\kappa<1/2\) with \(b(\kappa)+\kappa\log2<u/2\) and count a ternary Hamming ball to obtain (7). We can make the initial approximation error arbitrarily small for this same \(\kappa\), by increasing \(d_0\) and then \(L\).

### A posterior change costs canonical variance

Encode each ternary label by a unit coordinate vector in \(\mathbb R^3\). Let \(B\) be the vector of \(\beta(e_0)\), \(P_k\) its conditional mean under \(\rho\) given the height-\(k\) address, and \(V_k=\mathbb E_\rho\|B-P_k\|^2\). By the offset independence proved above, \(P_k\) is a function of the \(k\)-tile type alone. Also \(V_k\) decreases and \(\mathbb E_\rho\|P_d-P_l\|^2=V_d-V_l\) for \(l\ge d\), by the increasing address filtration.

Write \(P_{j,k}\) for these same functions evaluated at ancestor \(j\), and put

\[
 E=\frac1m\sum_{j=1}^m\|Y_j-P_{j,d}\|^2,\qquad
 F=\frac1m\sum_{j=1}^m\|P_{j,d}-P_{j,H-j}\|^2.
\]

Both are determined by the full address. For \(d\ge d_0\), the individual summands in the average \(E\) have arbitrarily small canonical expectations for sufficiently accurate \(Y_j\). Under the unweighted ancestor law, projection onto its \(d\)-address bounds the mean squared difference from \(Y_j\) by the mean squared error of \(Y_j\) for the true label. The digit tilt increases this bound by at most \(4/3\). The approximation error can be made small under both laws since their density ratios are bounded. The summands lie in \([0,2]\) and are independent within each residue class modulo \(d+1\). Taking expectations below \(\kappa/16\), concentration within each class and a union bound give, eventually,

\[
 \rho\{E>\kappa/8\}\le (d+1)\exp(-c' m/(d+1))
           \le\exp(-c''(\log H)^2)
\]

for positive constants \(c',c''\). Thus \(G^c\) and \(\{E>\kappa/8\}\) have \(\nu\)-probability tending to zero.

The vectors \(P_{j,H-j}\) are determined by the full type \(T\), because undoing \(j\) expansions gives the whole ancestor type. Let \(z_j(T)\) be an index of a largest coordinate. If \(Y_j\ne z_j(T)\), the squared distance from its unit vector to \(P_{j,H-j}\) is at least \(1/2\). Thus \(E,F\le\kappa/8\) imply \(d_{\rm Ham}(Y,z(T))\le\kappa m\). The word \(Y\) uses only the short address since \(m+d_0\le h\). For each \(T\), (7) bounds the **uniform short-address** probability of \(G\) and this proximity by \(e^{-(r_*-u)m}\). Grouping that event in the entropy of \(p_T\) and averaging over the native types gives

\[
 \nu\{F>\kappa/8\}\ge
 1-\frac{I_H+\log2}{(r_*-u)m}-o(1)
 \ge a_H+2\zeta
\]

eventually. This is where the global and local losses interact.

On the other hand, the tilt at each ancestor and the posterior variance identity give
\(\mathbb E_\rho F\le(4/3)(V_d-V_H)\).
Binary grouping for the full law now yields

\[
 V_d-V_H\ge\frac{3\kappa}{32}
       \exp\left(-\frac{A+\log2}{a_H+2\zeta}\right)
 \ge\frac{3\kappa}{32}(\log H)^{-1+\zeta}
\]

eventually, using \(0\le a_H\le1-4\zeta\). From a large tested height \(H\), iterate the step to \(d\) until falling below \(\sqrt H\). There are at least a constant times \(\log H/\log\log H\) steps since each reduces log height by \(O(\log\log H)\). The lower bounds would sum to infinity as the starting height grows, whereas the posterior variance lies between zero and one. This proves (6).
