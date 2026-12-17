# Accounting for the information in an ancestor path

17 December 2026 · Proposed proof for review

This extends the [component entropy argument in the original journal](../background/985.md) to other probabilities and to nonergodic distributions of components. We use the [ancestor setting](ancestor_law.md), with a \(D\)-invariant distribution \(\tau\) of horizontal ergodic laws \(e\), the mixture \(\mu=\int e\,d\tau\), and a \(P\)-invariant \(m=h\mu\) inducing \(\tau\) on components. Existence of \(m\) is an assumption. The overlap test in that reference is sufficient when \(\tau\) is ergodic.

At a given parent component \(e'\) there are at most two ergodic child components. Write \(q(e\mid e')\) for the conditional probabilities under \(\tau\), with \(e'=De\). An integration producing \(e\) is called **fair** if the entire parent row leaves its entering color fair when the child component is known. Put \(b(e)=1\) in this case and \(b(e)=0\) otherwise. Define
\[
 \begin{aligned}
       \chi(e)&=E_\tau[\log\lambda\mid\mathcal J](e),\\
       F(e)&=E_\tau[b\mid\mathcal J](e),\\
       C(e)&=E_\tau[-\log q(e\mid De)\mid\mathcal J](e),
 \end{aligned}                                                     \tag{1}
\]
where \(\mathcal J\) is the invariant field of \(D\) and \(\lambda(e)=\int x_0\,de\). The last integrand is taken at the sampled pair. Its mean is at most \(\log 2\).

For a site in a row \(x\), let \(U_n(x)\) specify the digit and the first \(n\) trits, in order from the site upward. The trit says whether the site is a singleton, first of a double, or second of a double in its row. Thus \(U_n\) is an event on marked rows. We use nats.

**Theorem.** At \(\mu\)-almost every mark, with \(e=e(x)\),
\[
 \boxed{\begin{aligned}
    \lim_n -n^{-1}\log e(U_n(x))&=\chi(e)+F(e)\log 2,\\
    \lim_n -n^{-1}\log\mu(U_n(x))&=\chi(e)+F(e)\log 2+C(e).
 \end{aligned}}                                                    \tag{2}
\]
The same limits hold \(m\)-almost surely. The component system has entropy
\[
          h_\tau(D)=\int C\,d\tau=H_\tau(e\mid De).                 \tag{3}
\]
In particular if the parent determines the child almost surely then \(D\) has zero entropy in this distribution. The [ordinary word version](ancestor_words.md) uses the same numerators, divided by \(\chi(e)\).

## 1. How to choose a preimage

At run starts of a given ergodic law \(e\), the induced shift acts on the parent row \(y\) and the entering color by shifting \(y\) and flipping the color. The parent has law \(De\). The difference of the two conditional color probabilities changes sign under that shift. If there is no measurable eigenvalue \(-1\) of the parent shift, this difference is zero and the fair product is ergodic. If there is such an eigenvalue, a binary sign function alternating under the shift splits the product into two invariant graphs. Ergodicity then selects one, and each graph gives one ergodic child by counting the sites of each run. The children are complementary. These are the [two cases for colors](periodic_spectrum.md#1-transfer-of-horizontal-frequencies).

Thus in the fair case there is a unique child law and the two orientations cost one bit even after the law is specified. Otherwise the two laws each give a single orientation. A measurable binary label distinguishing the latter can be obtained by comparing the probabilities of the first cylinder on which a law and its complement differ, using a fixed enumeration. Give the sole law in the fair case label zero. The disintegrations may be taken jointly measurable. For instance the conditional probabilities of the two colors at starts are limits from the increasing finite parent windows.

Let \(X\) have law \(m\), \(Y=PX\) and \(e'=e(Y)\). Given \(Y=y\), each preimage \(x\) is specified by the color and position in the run of length \(y_0\). Its conditional probability is
\[
        \frac{q(e\mid e')\,2^{-b(e)}h(x)}
                  {\lambda(e')h(y)},\qquad e=e(x).                 \tag{4}
\]
Indeed under the original mixture the start measure from \(e\) has multiplier \(1/\lambda(e')\) relative to the parent. Each offset in the run is used once. Integrate over \(e\) conditional on \(e'\), then multiply the contribution by \(h(x)\). The sum equals \(h(y)\) by invariance of \(m\). For a fixed \(y\) the possible child components in the graph case select opposite colors, almost everywhere. Thus no two branches here contribute the same preimage. All probabilities used at sampled pairs are positive.

## 2. Entropy of the vertical generator

Use as a generator \(A(x)\) the digit and first trit. Its first \(n\) observations under \(P\) give exactly \(U_n\), since a trit determines the digit in the parent. From an address one recovers the complete \(n\)-tile and the offset, by coming down from the top marked digit. The colors at each step are the then marked digits transported by alternation to the beginning of the word. The distances from the mark to both ends tend to infinity almost surely by (5) of the [ancestor argument](ancestor_law.md#1-the-operator-and-the-horizontal-average), since a boundary at bounded distance has summable probability. Hence the full address determines the bilateral row both for \(\mu\) and for \(m\).

The conditional information of \(A(x)\) given the entire future under \(P\) is therefore minus the logarithm of (4). Its mean is finite, by the finite alphabet. The extra term \(\log h(y)-\log h(x)\) is integrable because all the other terms in (4) after taking logarithms are integrable. It has zero conditional mean on the invariant field. To see this, truncate both logarithms to the same interval \([-R,R]\). Their difference has zero conditional mean by invariance and is dominated in absolute value by the original difference. Pass to the limit. This works even when \(\int h|\log h|\,d\mu\) is infinite.

The nonergodic Shannon–McMillan–Breiman theorem now gives
\[
             -n^{-1}\log m(U_n(x))\to\chi(e)+F(e)\log 2+C(e)
                          \quad (m\text{-almost surely}).          \tag{5}
\]
Here the invariant field is the pullback of \(\mathcal J\) by the [invariant-event argument](ancestor_law.md#3-invariant-events-and-the-domain-of-the-formulas). Equivalently apply the theorem on the stationary two-sided extension in the direction in which conditioning uses the future. The invariant information rate is the invariant conditional expectation of the one-step information given the full future.

## 3. After specifying the horizontal component

For a mark in component \(e\), every address of length \(n\) has mass under \(e\) at most
\[
        \prod_{i=1}^n \frac{2^{-b(D^{i-1}e)}}{\lambda(D^i e)} .    \tag{6}
\]
One proof reads the address from the bottom. The position and digit specify the color at a run start at a prescribed offset. Counting this start costs the reciprocal of the parent mean. At a fair step the conditional color costs a factor \(1/2\) even given the parent row. At a graph step drop the orientation condition to get an upper bound. Continue on the parent address. By Birkhoff the lower information rate in (2) is at least \(\chi+F\log 2\).

For the opposite inequality fix a finite measurable partition \(B\) of the component space. The bottom component determines its entire \(n\)-term name \(B^n\) under \(D\). For each name use the probability vector
\[
                  R(\cdot\mid B^n)=m(U_n=\cdot\mid B^n).
\]
For \(\mu\)-random \(x\) the event
\[
                   e(U_n(x))<e^{-\epsilon n} R(U_n(x)\mid B^n)
\]
has probability at most \(e^{-\epsilon n}\) by summing the vector for each fixed \(e\), then integrating. Thus almost surely the inequality occurs only finitely often. This conclusion transfers to \(m\) by absolute continuity. The joint process \((A,B)\) has the same entropy rate as \(A\), since \(A\) generates the entire row and the component is a function of it. Their pointwise information rates agree almost surely as well, since the joint rate dominates that of \(A\) and the integrals agree. Apply Shannon–McMillan–Breiman to the joint and the \(B\) processes and let \(\epsilon\) decrease. With \(h_B(e)\) the pointwise rate of the component name,
\[
       \limsup_n -n^{-1}\log e(U_n(x))
                  \le\chi(e)+F(e)\log 2+C(e)-h_B(e)              \tag{7}
\]
at \(m\)-almost every point.

By (6) we have \(h_B\le C\) almost surely under \(\tau\). For the binary label of §1 the entropy rate is at least the conditional entropy of the label given the full parent, since the parent determines every future label. This conditional entropy is \(\int C\,d\tau\). Thus for this label \(h_B=C\) almost surely, proving (3) and equality in (7). The proof bounds every finite partition before passing to the entropy supremum.

## 4. Transferring the pointwise assertion

The ratio \(m(U_n)/\mu(U_n)\) converges to \(h(x)\) by martingale convergence, and this limit is finite and positive \(m\)-almost surely. Thus (5) gives the second rate in (2) for the reference masses \(\mu(U_n)\) at \(m\)-typical points. The conditional statement in (7) already used the reference masses \(e(U_n)\). To extend the rates to \(\mu\)-typical points it remains to pass down any fixed finite number of steps.

For \(\xi=\mu\) or \(\xi=e\), write \(\xi'=\mu\) or \(De\) respectively. The ratio
\[
         \frac{\xi(U_{n+1}(x))}{\xi'(U_n(Px))}
\]
is the conditional probability of the observed first symbol given the next \(n\) symbols under \(\xi\), multiplied by the ratio of \(P_*\xi\) to \(\xi'\) on that future cylinder. The conditional probability converges to a positive number \(\xi\)-almost surely by the finite-alphabet conditional probability martingale. The other factor lies between \(1/2\) and 2 by §1 of the [ancestor argument](ancestor_law.md). Apply this simultaneously along the first finitely many ancestors, using nonsingularity and \(D_*\tau=\tau\). The normalized logarithmic rates therefore transfer in either direction. Almost every \(\mu\)-sample reaches \(\{h>0\}\), where the assertions already hold, and the right sides of (2) are \(D\)-invariant. This completes the proof.
