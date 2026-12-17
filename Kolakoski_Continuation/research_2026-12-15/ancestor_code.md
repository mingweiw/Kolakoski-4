# Reading the component history inside one tile

17 December 2026 · Proposed proof for review

The [stationary ancestor proof](ancestor_entropy.md) uses a probability on pointed rows invariant under taking the parent. Here we give another sufficient condition which does not require constructing that probability. The test looks at the words along **one sequence of integrations**, sampled with the final physical length as weight. An intermediate word should usually have the empirical frequencies of its own horizontal component. We give three ways to verify the test in [the next note](ancestor_tests.md).

## 1. The statement

Let \(\tau\) be a probability on ergodic horizontal laws of bilateral smooth rows, invariant and ergodic under taking the run-length law \(D\). Write \(\mu=\int e\,d\tau(e)\). Use the [two cases for lifting a parent](ancestor_entropy.md#1-how-to-choose-a-preimage). Either the one child is a fair lift, or the two possible ergodic children are distinct complements, each with a prescribed orientation given the entire parent row. A possible child may have zero conditional probability under \(\tau\). Put
\[
 \lambda(e)=\int x_0\,de(x),\quad
 \chi=\int\log\lambda\,d\tau,\quad
 F=\Pr_\tau\{\text{fair lift}\},\quad C=H_\tau(e\mid De)
\]
in nats, with \(F\) a probability. Thus \(0\le C\le(1-F)\log 2\). A fair lift has mean \(3/2\).

Draw the bottom component \(e_n\) with law \(\tau\), then a physical site with law \(e_n\). Put \(e_j=D^{n-j}e_n\). Take the complete \(n\)-tile containing the site and read it from top to bottom as a digit \(v_0\), then \(n\) successive words \(v_1,\ldots,v_n\), each a full integration of the preceding word. The letters of \(v_j\) belong to the row of component \(e_j\). Write \(L_j=|v_j|\). Denote by \(\eta(v)\) the empirical law formed by closing a finite word periodically and choosing a uniform position in it. Use any bounded metric \(d\) for weak convergence on probabilities on all bilateral binary rows. The hypothesis is
\[
        \boxed{\qquad
        \frac1n\sum_{j=0}^{n-1} E\, d(\eta(v_j),e_j)\longrightarrow 0 .
        \qquad}                                                     \tag{1}
\]
In particular the sampling of \(v_j\) in (1) depends on \(n\), not just on \(j\).

**Theorem.** Under (1),
\[
                    h_\tau(D)=C.                                   \tag{2}
\]
Let \(U_n\) be the digit and \(n\) trits of the marked site, and \(V_N=x[0:N]\) its ordinary one-sided word. With \(e\) the component of \(x\) at the bottom,
\[
\begin{array}{c|cc}
 &-\log e(\cdot)&-\log\mu(\cdot)\\ \hline
 U_n\quad\text{divided by }n&\chi+F\log2&\chi+F\log2+C\\
 V_N\quad\text{divided by }\log N&
              1+F\log2/\chi&1+(F\log2+C)/\chi .
\end{array}                                                        \tag{3}
\]
These are limits in probability and in \(L^1\) under the joint sampling of the component and the site. In particular they give the corresponding Shannon entropy limits, averaged over \(e\) in the first column. The height of \(V_N\) divided by \(\log N\) tends to \(1/\chi\) in probability. We do not assert almost sure convergence from (1) alone. The [stationary ancestor method](ancestor_words.md) gives almost sure results under its own hypothesis.

If the component means are strictly on the same side of \(3/2\) almost surely, then both \(C\) and \(F\) vanish. The component map has zero entropy and both ordinary information rates are one. There is no assumption about a rate of convergence of the sample digit frequencies in a component in the statement of (1).

## 2. Sampling at the left boundary

We give the details of the change of sampling law. It will also be used in the [tests for (1)](ancestor_tests.md). Start with \(e_n\sim\tau\), now choosing a **typical \(n\)-cut in that component**. Its intensity there is
\[
 R_n^{-1},\qquad R_j=\prod_{i=0}^{j-1}\lambda(e_i),\qquad R_0=1 .
\]
Indeed a run start has intensity \(1/\lambda(De)\), and imposing the next cut on the induced parent repeats the operation. Conditional on the sequence of components, the top row has law \(e_0\). At step \(j+1\), given the parent row with its mark at the left boundary, choose the entering color from the fair pair or the prescribed graph for the selected child. In fact conditioning on any of the higher cuts is a condition on that parent, so the color kernel at a start is unchanged. This generates the whole finite hierarchy at its common start.

These experiments are consistent when the final step is dropped. The component \(e_{n-1}\) has law \(\tau\), the conditional parent law given the components does not depend on the final lift, and all earlier transitions are unchanged. Denote the resulting law on infinite forward histories by \(\pi\). Its component process in this order is the stationary reverse of the \(D\)-process. Let \(\nu_j=M_j\pi\), where \(M_j=L_j/R_j\). Given the component sequence, \(E_\pi L_j=R_j\) by the partition into \(j\)-tiles. Thus the component sequence has the same law under each \(\nu_j\). The experiment in (1) is \(\nu_n\) through \(n\), followed by a uniform choice of offset in \(v_n\). At a specified offset inside the tile the length factor cancels.

A key \(k_n\) consists of the top digit and the \(n\) chosen colors. It determines all the \(v_j\). A key together with one legal offset is equivalent to \(U_n\). To invert, use the trits first to recover the digits of the successive ancestors. Starting with the top digit and offset zero, recover the color beginning each expansion from the child's digit at the mark and the parity of the parent offset. The full runs before that offset and the next trit give the new offset.

The component itinerary gives \(\log R_n/n\to\chi\) by the ergodic theorem. Further,
\[
 \log L_n=\sum_{j=0}^{n-1}\log m(v_j),\qquad
 m(v)=|v|^{-1}\sum_i v_i.
\]
The digit is a continuous observable. By (1), uniform continuity and boundedness of its log average give \((\log L_n-\log R_n)/n\to0\) in \(L^1(\nu_n)\). In particular the log cost of specifying the offset is at most \(n\chi+o(n)\) in probability.

## 3. A code for the choices

Distinguish the two graph children of a parent by a measurable label \(l=0,1\), using the first cylinder in a fixed list that distinguishes a child from its complement. In the fair case give the sole child label zero. For a parent \(f\), let \(b(f)\) indicate the fair case and let \(p_l(f)\) be the probabilities of the child labels conditional on the parent. Then \(C\) is the average entropy of this pair. At almost every sampled pair of components, the conditional probabilities exist and the observed label has positive probability.

We first encode the colors with **no component supplied**. A probability on finite keys will serve as a code, with cost the negative log probability. The top digit can be encoded fairly. Predict \(b(e_j)\) from \(\eta(v_j)\). Where a fair step is predicted give the two colors probability \(1/2\). Otherwise predict the two label probabilities from \(\eta(v_j)\) and assign labels to the two possible expansions by an estimate from their empirical laws. When the estimates do not distinguish the expansions, use any fixed bijection with the two labels. Assign the estimated label probabilities according to this bijection.

Here and below the estimates can be chosen with the following precision. Fix \(0<a<1/2\) and smooth the target probabilities to \(p_l^a=(1-2a)p_l+a\). Approximate \(p_0^a\) by a continuous function taking values in \([a,1-a]\), with arbitrarily small \(L^1(\tau)\) error, and use its complement for the other label. Approximate the indicator of the fair case and the graph label function by continuous functions followed by thresholding at \(1/2\). For graph labels take the approximation in the sum of the component law and its image by complement, restricted to graph children and their complements. All estimates can be made on the ambient compact space of probability laws, by regularity and continuous approximation. The mean fraction of errors on the actual empirical inputs can be made arbitrarily small as \(n\to\infty\). Indeed outside a set of small probability the continuous estimates at the true laws are within \(1/4\) of the target indicators, and (1) controls their change on empirical inputs. At a graph step the unused expansion is exactly the complement of the used one. Hence the same argument works simultaneously for both label estimates, even if only one child has positive conditional probability. The missing endpoint \(j=n\) in (1) costs just one step.

The ideal costs at the true components are \(\log 2\) at a fair step and \(-\log p_l^a(e_j)\) at a graph step. Their averages converge in probability to their expectations by the ergodic theorem on the component itinerary, since the component law is unchanged by the tilt. For fixed \(a\) all costs are bounded by \(-\log a\) and the logarithm is Lipschitz on the indicated interval. Thus the expected absolute difference between the actual and ideal average costs can be made arbitrarily small. Finally let \(a\downarrow0\). The expected graph cost tends to \(C\), since it is at most the true graph entropy plus \(-\log(1-2a)\), and is at least that entropy. A diagonal choice gives probability codes with cost at most
\[
                         n(F\log 2+C)+o(n)                            \tag{4}
\]
in probability, in the sense that the positive part of the excess divided by \(n\) tends to zero.

If the bottom component is supplied, all \(e_j\) and the labels are known. At a graph step put probability \(1-a\) on the expansion estimated to have the prescribed label, and \(a\) on the other. Use the fair pair at every fair step. The same argument gives cost at most \(nF\log2+o(n)\). The estimates depend measurably on the supplied component.

In either code split the key probability equally among its offsets. For any probability code \(Q\) and true law \(P\), the probability under \(P\) of \(-\log P>-\log Q+t\) is at most \(e^{-t}\) by summation. Apply also conditionally on the component. Using §2 proves the upper bounds for the two address limits in (3).

## 4. How much information must be present

For the supplied component, fix an address. Its mass in \(e_n\) is at most
\[
                 R_n^{-1}2^{-B_n},\qquad
                 B_n=\sum_{j=0}^{n-1} b(e_j).                       \tag{5}
\]
Each fair step at the common cut must give the specified color, conditional on all the earlier choices and the top row. The specified legal offset contributes one site per occurrence at a cut. Formula (5) and \(B_n/n\to F\) give the lower bound. In particular this step needs no empirical approximation.

For the mixture, choose any finite partition \(\mathcal P\) of the component space with null boundaries for \(\tau\). Its name along \(e_1,\ldots,e_n\) in reverse order is the usual \(D\)-name of \(e_n\). Let \(h_{\mathcal P}=h_\tau(D,\mathcal P)\). By (1) the key predicts this name with \(o(n)\) errors in probability, using nearest continuity sets on the empirical laws. More explicitly take the partition by restricting a finite Borel partition of the ambient space with null boundaries and read it directly on \(\eta(v_j)\). These partitions suffice, as finite joins of balls with null boundaries can generate the Borel field.

Discard the following observations for a fixed \(\epsilon>0\).

* The estimates of \(\log R_n/n\) or \(B_n/n\) are in error by more than \(\epsilon\).
* The component name has probability greater than \(\exp[-n(h_{\mathcal P}-\epsilon)]\).
* The prediction misses more than \(\epsilon n\) symbols.

The discarded probability tends to zero by the ergodic theorem, Shannon–McMillan–Breiman and the prediction bound. For any address the remaining mass is at most
\[
 \exp\!\big[-n(\chi-\epsilon+(F-\epsilon)\log 2+
                         h_{\mathcal P}-\epsilon)\big]\,
             \sum_{i\le\epsilon n}\binom ni |\mathcal P|^i.           \tag{6}
\]
In fact the address specifies the predicted name, so only the stated number of true names can contribute. Use their \(\tau\)-probabilities and (5). The last factor has log divided by \(n\) tending to zero as \(\epsilon\downarrow0\). Replacing remaining mass by full mass costs at most a factor two except on addresses whose combined probability is at most twice the discarded probability. Thus (4) and (6) imply \(h_{\mathcal P}\le C\).

Take the supremum over the generating finite partitions. Conversely, \(h_\tau(D)\ge C\) because conditioning a finite partition at the present time on all its future names gives at least as much entropy as conditioning it on the entire next component. Increasing the partition to distinguish the components gives \(C\). This proves (2), and using partitions with entropies approaching \(C\) in (6) proves the remaining lower bound in (3).

## 5. Reading an ordinary prefix

Let \(R'_n\) be the number of sites remaining to the right in the \(n\)-tile, including the mark. Its conditional law given the tile is uniform from 1 through \(L_n\), so \(\log R'_n/n\to\chi\) in probability. If \(N\le R'_n\) then \(H(V_N)\le n\). In the other direction, if \(H(V_N)\le n\) then at most seven \(n\)-tiles touch the word by the [window estimate](word_entropy.md#the-window-estimate). In the component \(e_n\), the probability that any of the next six \(n\)-tiles has length at least \(N/7\) needs care because the first tile is sampled by length.

Use a typical \(n\)-cut in that component. The next six tiles each have mean length \(R_n\) under induced shift. Returning to site sampling with \(L_n\le A\) multiplies their probabilities by at most \(A/R_n\). Hence
\[
     \Pr\{H(V_N)\le n\}\le \Pr\{L_n>A\}+42 A/N,\qquad A<N/7.
\]
Take \(n=\lfloor(1-\delta)\log N/\chi\rfloor\), \(A=N^{1-\delta/2}\), then use \(R'_n\) at \(n=\lceil(1+\delta)\log N/\chi\rceil\). This proves the height assertion.

At the larger choice of \(n\), except on an event of vanishing probability, \(U_n\) gives \(V_N\). For a fixed word \(w\) the number of addresses giving it by containment is at most \(2\cdot3^{n-H(w)}\) by [canonical counting](ancestor_words.md#2-from-trits-to-one-sided-cylinders). For either law \(\xi\), except on an event of probability at most \(e^{-\delta n}\) among contained words,
\[
     \xi(U_n)\le\xi[V_N]\le
                  2e^{\delta n}3^{n-H(V_N)}\xi(U_n).
\]
This follows by summing the offending address masses for each word, also conditionally in a component. Apply the height and address limits and let \(\delta\) decrease to zero. This proves the second row of (3). Exponential cardinality in \(n\) for addresses and polynomial cardinality in \(N\) for words imply uniform integrability of all four normalized information variables by the elementary bound \(\Pr\{-\log P>t\}\le |\operatorname{supp}P|e^{-t}\) for each finite law \(P\). This gives the \(L^1\) conclusions.
