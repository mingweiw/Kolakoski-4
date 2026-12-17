# An exact threshold for growing windows

15 December 2026

The archive compares the distribution of the sites' ancestral addresses with the uniform distribution. This note relates that test to the entire distribution of **ordinary consecutive words** of increasing length. There are two simplifications. We may discard the bottom digit of each address, and we can use just one geometric sequence of prefix lengths. The transfer back to *all* prefixes uses the fact that two logarithmic scales are incommensurable.

We obtain an equality of critical exponents. It does not presume that every smooth word occurs, that canonical horizontal sampling is ergodic, or even that the digit mean of the classical word exists.

## 1. Two experiments

Use \(W=221121\ldots,\ K=1W,\ D_N=2\cdot3^N,\ q=3/2\). Let \(\rho\) be the canonical stationary law on smooth rows. Sample a site uniformly among the first \(m\) sites of \(W\).

* \(T_l(m)\) is the total variation distance between the distribution of the \(l\) raw letters **starting at that site** and the canonical distribution \(\rho_l\). Read through the end when necessary. For windows wholly inside the prefix the distance changes by at most \((l-1)/m\) when \(l\le m\).
* The position within the run has three possible labels, namely singleton, first of double and second of double. Take this label and move to its parent in the row of run lengths, which is again \(W\). Repeat \(h\) times. Write \(A_h(m)\) for the distance of the \(h\) labels from the uniform law on \(3^h\) strings. These labels are called trits. Write \(U_h(m)\) for the distance including also the **raw digit at the starting site**, now from the uniform law on \(2\cdot3^h\) strings.

These are distances between probability distributions, each in \([0,1]\). They are nondecreasing in \(l\) or \(h\), respectively. We have \(A_h\le U_h\). At a canonical mark the trits and the digit have exactly these uniform laws. Indeed inducing to the parent at a run start gives \(\rho/q\), the two color choices are equally likely conditional on the parent, and either parent digit is fair. Equivalently this is the [address construction](../entropy/README.md).

For a fair seed and \(h\) fair entering colors let \(L_h\) be the length of the resulting tile. Write \(P\) for this sampling and \(dQ_h=(L_h/q^h)dP\) for the law at a uniform canonical site. Its offset in the tile is uniform given the type. Put
\[
        \chi=\log q+J=\Psi'_+(1),\qquad \gamma=\log3/\log q .
\]
By the [two growth laws](fair_speed.md), \((\log L_h)/h\to\chi\) in \(Q_h\)-probability. We need only the one-height distributions of the containing tile. Here \(\log q\le\chi<\log 2\).

Define
\[
 \eta=\sup\{\theta\in[0,1]: A_{\lfloor\theta N\rfloor}(D_N)\to0\},
 \qquad
 \beta=\sup\big(\{0\}\cup
  \{\alpha\in(0,1):T_{\lfloor m^\alpha\rfloor}(m)\to0\}\big).
\]

**Theorem 1.**
\[
                  \boxed{\displaystyle \beta=\frac{\chi}{\log3}\,\eta .}      \tag{1}
\]
The same exponents result with \(K\), with full addresses \(U\) in place of \(A\), and with the raw-word test restricted to \(m=D_N\). They are also unchanged if we symmetrize the empirical raw window law by giving half the weight to its digit complement. For every \(\alpha>\chi/\log3\), the raw distance tends to **one**, unconditionally.

For example the single bound \(A_{N-d_N}(D_N)\to0\) for *some* nonnegative integers \(d_N=o(N)\) would give the largest possible exponent. It would imply all ordinary canonical frequencies, including half-density, and convergence in total variation simultaneously for all window lengths through \(m^\alpha\) at every fixed \(\alpha<\chi/\log3\). This includes every \(\alpha<\log(3/2)/\log3\), approximately \(0.36907\). No positive value of \(\eta\) is proved here.

## 2. Three finite inequalities

Write \(S(p)=\sum_{i<p}W_i\), \(c_j(m)=\min\{p:S^j(p)\ge m\}\). This is the number of \(j\)-tile starts strictly before \(m\). For \(1\le j\le h\),
\[
 \boxed{\quad
       |c_j(m)/m-q^{-j}|\le A_h(m),\qquad
       U_{h-j}(c_j(m))\le q^j A_h(m) .\quad}                      \tag{2}
\]
Indeed require that the first \(j\) trits are all singleton or first of double. This is exactly the event of a \(j\)-tile start. Its reference probability is \((2/3)^j\). On that event the \(j\)-th trit tells the parent digit at height \(j\). Together with the last \(h-j\) trits this gives the full shorter address there. The observed distribution is uniform sampling of the first \(c_j(m)\) parent sites. Under uniform trits it is the uniform full-address law. Conditioning on an event with probabilities \(p,p'>0\) increases total variation by at most the factor \(1/\max(p,p')\). To see this, the overlap inside the event is at least \(\max(p,p')\) minus the original distance. Divide by \(\max(p,p')\) for a lower bound on the conditional overlap. This proves (2).

For all \(h\ge1,\ l\ge1\),
\[
 \boxed{\quad T_l(m)\le U_h(m)+
       E_{Q_h}\min(1,(l-1)/L_h)\le U_h(m)+(l-1)/q^h .\quad}     \tag{3}
\]
The full address is in bijection with the oriented tile type and the offset of its mark. To reconstruct, each trit gives the corresponding parent digit and the offset in its run. From the top down the colors at a marked run give the entering colors of the successive expansions, by flipping according to the number of runs to the left. Couple observed and canonical addresses with disagreement probability \(U_h(m)\). When they agree, the window agrees if it fits in the remaining part of the canonical tile. Counting the last \(l-1\) positions of a tile proves (3).

We also have the reverse estimate for every integer \(l\ge1\),
\[
 \boxed{\quad U_h(m)\le T_{2l+1}(m)+\frac{l}{m}
                      +7Q_h\{L_h>\lfloor l/4\rfloor\} .\quad}   \tag{4}
\]
Place the mark at the center of a raw window. Take the run lengths, dropping an exposed singleton at either end. If the marked run survives, its position label is known and the mark moves to the retained parent letter. Repeat. When this procedure survives \(h\) steps, the full address is determined in **every** smooth extension with this window. Indeed every retained run is complete. Edge doubles cannot be extended.

It suffices that the window contains the entire \(h\)-tile of the mark and the three preceding and three following \(h\)-tiles. To see this, expand the seven-letter driver interval, then trim back from the raw word. At each intermediate row at most three letters can have been lost from each edge of the corresponding interval. In fact the first three letters at the parent row give at least four sites before trimming, since the row has no triple. Even removing three of these leaves a site preceding the complete runs for the interior of that parent interval. Those runs are retained. The right end has the same property. At the last step the central driver letter survives. Its entire retained lineage includes the mark.

Let \(b=\lfloor l/4\rfloor\). If all seven tile lengths are at most \(b\), the centered window covers them. The central tile exceeds \(b\) with probability \(Q_h\{L_h>b\}\). At a uniform canonical \(h\)-cut the successive tile lengths have shift-invariant joint law, by moving from a cut to the next cut. Their common marginal is the fair length law. Passing to a physical mark weights by the central length divided by \(q^h\). Thus when the central length is at most \(b\), a specified neighboring tile exceeds \(b\) with probability at most
\[
                 bP\{L_h>b\}/q^h\le Q_h\{L_h>b\}.
\]
No independence is needed. Couple the centered word with a canonical one and charge this failure probability. The shift from the first \(m\) starts to their centers costs at most \(l/m\) in total variation. This proves (4).

Both (3) and (4) work in the symmetrized experiment by replacing \(U_h\) with \(A_h\) and \(T\) with the symmetrized distance. Giving the word an independent fair complement makes the bottom digit fair conditional on the trits, and complements at the bottom leave all higher run lengths unchanged.

## 3. Paying a bounded number of levels for arbitrary endpoints

For \(0<\theta\le1\), set
\[
    a_{\theta,d}=\limsup_N A_{\max(0,\lfloor\theta N\rfloor-d)}(D_N).
\]
If \(a_{\theta,d}\to0\) as \(d\to\infty\), then
\[
  \lim_{d\to\infty}\limsup_{m\to\infty}
       U_{\max(0,\lfloor\theta\log_3 m\rfloor-d)}(m)=0 .           \tag{5}
\]
Conversely (5) implies the first condition by restriction to \(D_N\) and projection, since \(\log_3D_N=N+\log_3 2\).

Fix a small tolerance \(\delta>0\). Irrationality of \(\log3/\log q\) gives a finite \(J_0\) such that every large \(m\) admits \(1\le j\le J_0\) and \(N\) with
\[
                    |\log(mq^j/D_N)|<\delta .
\]
This is the [geometric grid](sparse_clocks.md) argument. Choose a fixed \(d_0\) so that \(q^{J_0}a_{\theta,d_0}<\delta\). For all sufficiently large \(N\) use (2) with \(h=\lfloor\theta N\rfloor-d_0\). Both the relative error in \(c_j(D_N)/(D_N/q^j)\) and the full-address distance at height \(h-j\) there are at most \(2\delta\). The prefix-length change to \(m\) costs \(O(\delta)\), since uniform distributions on nested sets of sites have distance one minus their size ratio. Finally \(N-\log_3 m\) is bounded in terms of \(J_0,\delta\). Thus \(h-j\ge\lfloor\theta\log_3 m\rfloor-d\) for a fixed sufficiently large \(d\). Projecting addresses proves (5).

The same proof works for \(n_N\sim Cb^N\) if \(\log b/\log q\) is irrational, indexing height by \(\lfloor\theta\log_3 n_N\rfloor\). All limit comparisons in this section first fix the tolerance, hence the number of deleted levels, before letting the prefix tend to infinity.

## 4. Proof of the threshold formula

Take \(0<\alpha<\theta\chi/\log3\) where \(A_{\lfloor\theta N\rfloor}(D_N)\to0\). By (5) the full-address distance at all \(m\) tends to zero at height \(h=\lfloor\theta'\log_3 m\rfloor\) for any fixed \(\theta'<\theta\). Choose \(\theta'\) still satisfying \(\alpha<\theta'\chi/\log3\). Then
\[
               \frac{m^\alpha}{L_h}\longrightarrow0
                       \quad\text{in }Q_h\text{-probability}.
\]
Use the first inequality of (3) and bounded convergence in probability to obtain \(T_{\lfloor m^\alpha\rfloor}(m)\to0\).

Conversely suppose the raw distance tends to zero at \(m=D_N\) for some \(0<\alpha<1\), even if only after symmetrizing. Use \(h=\lfloor\theta N\rfloor\) for \(0<\theta<\alpha\log3/\chi\). With \(l=\lfloor(m^\alpha-1)/2\rfloor\), the last two terms in (4) tend to zero. This gives \(A_h(D_N)\to0\). If \(\alpha>\chi/\log3\), choose \(\theta>1\) still satisfying the strict inequality. There are at most \(m\) observed trit strings and \(3^h\) uniformly likely strings. Hence \(A_h(D_N)\ge1-m/3^h\to1\). The same argument uses \(h=\lfloor\theta\log_3 m\rfloor\) at **every** \(m\). By (4) the distance tends to one. For \(\alpha\ge1\) project to a smaller exponent first, using windows that read on. These results prove (1) and the invariance statements. The address of site \(i+1\) of \(K\) is the address of site \(i\) of \(W\) at every height, since the initial singleton regenerates. Changing the convention therefore costs at most \(1/m\).

The unconditional upper threshold uses the typical height of a canonical window, as opposed to the total count of possible words. In particular it does not require equality of the Shannon and counting exponents.

## 5. Approaching the endpoint on a finer scale

**Theorem 2.** For \(0<\theta\le1\), the condition \(a_{\theta,d}\to0\) implies the following statement for every integer-valued \(l(m)\ge1\):
\[
           l(m)=o(m^{\theta/\gamma})
           \quad\Longrightarrow\quad T_{l(m)}(m)\to0 .            \tag{6}
\]
In the [regular case](regularity.md) this is an equivalence. In the singular case the same condition gives convergence even for \(l(m)=O(m^{\theta/\gamma})\).

Indeed for fixed \(d\) take \(h=\lfloor\theta\log_3 m\rfloor-d\). In (6) the last term of (3) tends to zero because \(q^h\ge q^{-d-1}m^{\theta/\gamma}\). Now use (5) and increase \(d\). In the singular case \(L_h/q^h\to\infty\) in \(Q_h\)-probability. The first inequality of (3) then gives the claim even for the stated big-O scale.

In the regular case \(L_h/q^h\) is tight under \(Q_h\), by uniform integrability under \(P\). If \(a_{\theta,d}\) did not tend to zero, choose \(d_i\to\infty\) and sufficiently rapidly increasing \(N_i\) for which \(h_i=\lfloor\theta N_i\rfloor-d_i\to\infty\) and the trit distances stay bounded below. At \(m_i=D_{N_i}\) use \(l_i=\lfloor q^{h_i+d_i/2}\rfloor\). The lengths \(2l_i+1\) are \(o(m_i^{\theta/\gamma})\). Define them arbitrarily, for instance as 1, off this subsequence. In (4), tightness drives the last term to zero, contradicting the lower bound. This proves the equivalence.

## 6. A count test and what it would settle

Use any common initial prefix of length \(M_N\sim D_N\) tiled completely to height \(N\). At each height \(h\le N\), let \(c_u,L_u\) be the occurrence count and length for a complementary pair of tiles. An offset of a pair specifies exactly one trit string. The identities and bound are
\[
 \begin{aligned}
 A_h(M_N)&=\frac{1}{2M_N}\sum_u L_u\left|c_u-\frac{M_N}{3^h}\right|,\\
 4A_h(M_N)^2&\le
       \frac{3^h}{M_N^2}\sum_u c_u^2 L_u-1 .
 \end{aligned}                                                    \tag{7}
\]
The right side is the excess of the [trit collision factor](data/moment_summary.csv) over one. The difference between \(M_N\) and \(D_N\) changes the distance by \(o(1)\), uniformly in \(h\). Thus it would suffice for the right side of (7) at \(h=N-d\) to have limsup in \(N\) tending to zero as \(d\to\infty\). Even a bound holding only at \(h=N-d_N\) with \(d_N=o(N)\) and tending to zero there gives \(\eta=1\) and the threshold conclusion. This latter rate by itself does not imply (6) at \(\theta=1\).

At height \(h=N\) a bounded collision factor alone need not give a vanishing error in (7). The sufficient condition concerns its approach to **one** on projecting to shorter addresses. The [finite checks](sharp_windows.py) test the conversions using directly generated windows, actual ancestor positions, and fair length histograms. No limiting count assumption in this section has been proved.
