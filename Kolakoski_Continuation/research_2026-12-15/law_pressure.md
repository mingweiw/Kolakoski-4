# Counting by the ambiguity between a row law and its complement

16 December 2026 · Proposed proof for review

There is a variational formula for the growth of the language of the **prescribed** word \(W=221121\ldots\). Its state is a single stationary probability on ordinary two-sided digit rows. The only entropy it charges is the uncertainty of which of two complementary probabilities was used. This gives exact criteria for language completeness and an optimization problem for each of the two [counting exponents](classical_complexity.md). The same formula works on the full smooth language. On that space its maximizers at order one [detect horizontal ergodicity](law_maximizers.md).

## 1. A probability on probabilities

Take \(X\) to be the bilateral hull of \(W\), or the full bilateral smooth shift. Write \(\mathcal M\) for the compact space of probabilities on \(X\) invariant under horizontal translation. Use \(J\) for complementation, including its action on laws. A complement may be outside \(\mathcal M\). All computations involving it can be carried out in the full smooth space.

Write \(\lambda(\eta)=\int x_0\,d\eta(x)\). The map \(D\) on \(\mathcal M\) takes a typical run start and reads the row of run lengths there. Equivalently, in the notation of [the linear derivative](eigenlaws.md),
\[
             D\eta=A\eta/\|A\eta\|,\qquad
             \|A\eta\|=1/\lambda(D\eta).
\]
It is continuous, since the event of a start and every fixed finite window of run lengths there are local, with start probability at least \(1/2\). It preserves the space even in the classical case by taking runs in the interior of occurrences. We have \(D(J\eta)=D\eta\).

Now take a probability \(\pi\) **on \(\mathcal M\)** invariant under \(D\). This concerns the entire distribution, not just its average row. Such probabilities exist by compactness and Cesàro averaging. Put
\[
 \begin{aligned}
 \chi(\pi)&=\int\log\lambda(\eta)\,d\pi(\eta),
    & m_\pi&=(\pi+J_*\pi)/2,\\
 I(\pi)&=\operatorname{KL}(\pi\Vert m_\pi),
    & h_\pm(\pi)&=\log2-I(\pi).
 \end{aligned}
\]
Here KL denotes relative entropy in nats. Thus \(I\) is the Jensen–Shannon divergence between \(\pi\) and its reflection. On an unordered pair \(\{\eta,J\eta\}\) of different laws, let \(p,1-p\) be the conditional probabilities. Then \(h_\pm\) is the average binary entropy of this choice. On a fixed law \(\eta=J\eta\), count **\(\log2\)**. Even when the output laws coincide the two initial colors are distinct. Equivalently,
\[
           h_\pm(\pi)=\int -\log\frac{d\pi}{d(\pi+J_*\pi)}\,d\pi .
\]
These expressions apply to probabilities without any invariance requirement. The functional \(h_\pm\) is concave and upper semicontinuous for weak convergence. Indeed relative entropy is jointly convex and lower semicontinuous, as follows also by taking the supremum of \(\int f\,d\pi-\log\int e^f\,dm_\pi\) over continuous \(f\). The same properties hold in the ambient compact space of horizontal laws on all binary rows.

## 2. The formula

For the classical case write \(P_X(t)=b(t)\) for \(t\le0\), and \(P_X(t)=a(t)\) for \(t\ge1\), using the [actual-key formulas](classical_complexity.md). The sums for the limit of \(n^{-1}\log\sum L_n^t\) use observed keys of height \(n\) with seed 2 for nonpositive orders, both seeds for orders at least one. For the full case \(P_X(t)=\log2+\Psi(t)\), using [all lists from seed 2](complexity.md). For positive orders adding the seed 1 changes the sum by at most a factor two in the full case, by prefix inclusion.

**Theorem 1.** For \(t\le0\) or \(t\ge1\),
\[
              \boxed{\quad P_X(t)=\max_{D_*\pi=\pi}
                     \{h_\pm(\pi)+t\chi(\pi)\}.\quad}              \tag{1}
\]
A maximizing probability exists. No continuity of the horizontal ergodic decomposition is required. The two ranges of \(t\) are important. In the intermediate range the convexity argument below reverses. In fact on the full space the displayed maximum for \(0<t<1\) is exactly \(\log2+t\log(3/2)\), by convexity in \(t\), the endpoints and the point mass at the canonical law. This does not give the intermediate-order pressure.

Here are some consequences in the classical case. With \(H\) the entropy of the set of keys, \(q=3/2\), and \(d_W,\tau_W\) the two exponents,
\[
 \boxed{\begin{aligned}
   \log2-H&=\min_\pi I(\pi),\\
   d_W&=\max_\pi \frac{\log2-I(\pi)}{\chi(\pi)},\\
   \tau_W-1&=\min_\pi \frac{K(\pi)}{\chi(\pi)},\qquad
       K(\pi)=\operatorname{KL}\left(\pi\ \middle\Vert\
                                 \frac{\lambda}{q}\,m_\pi\right).
 \end{aligned}}                                                    \tag{2}
\]
All extrema are over \(D\)-invariant probabilities as before. Indeed \(P_X(0)=H,\ P_X(-d_W)=0,\ P_X(\tau_W)=\log3\), and
\[
    K(\pi)=I(\pi)+\log q-\chi(\pi)
          =\log3-h_\pm(\pi)-\chi(\pi).
\]
The reference measure in \(K\) has mass one by \(\lambda(\eta)+\lambda(J\eta)=3\), and \(\chi\ge\log(4/3)>0\). In particular every smooth word occurs in \(W\) **if and only if** there is a \(D\)-invariant \(\pi\) on the classical space with \(J_*\pi=\pi\). This is an assertion about a probability on laws. Existence of a single complementary pair of row laws would not suffice. For the equivalence, \(H=\log2\) forces every key and hence every smooth word by [the missing-pattern argument](paired_growth.md). Conversely in the full language the point mass at the canonical row law works.

## 3. From occurrences to an invariant distribution

Give the finite keys in the sum probabilities proportional to \(L_n^t\). Read the seed and orientations in order. The current word \(v\) after \(j\) integrations determines its empirical horizontal probability \(\eta_v\), defined by periodic repetition and uniform translation. The mean \(\lambda(\eta_v)\) is exactly the next length divided by the current length.

There is one minor issue with a seed 1, which can stay a singleton for arbitrarily long. For \(t\ge1\) it suffices to work with keys starting in 2 along a subsequence attaining the pressure. Indeed, with \(B_j\) the sum over seed 2 only, the full sum is between \(B_n\) and \(1+\sum_{j\le n}B_j\), by splitting at the first 2. This gives equality with the limsup of the seed-2 rates since \(B_j\) grows at least geometrically. At \(t\le0\) we use seed 2 by definition.

Let \(\pi_n\) be the law of \(\eta_v\) at a uniform **output** step \(1,\ldots,n\), with these path weights. At each fixed previous history the two possible output words give complementary empirical laws. Even if one orientation is missing, or if both give the same empirical law, the conditional entropy of the next color is at most \(h_\pm\) of its output distribution. Concavity and the chain rule bound the entropy of the key by \(n h_\pm(\pi_n)\). The average log length divided by \(n\) is \(\chi(\pi_n)+O(1/n)\), since the sum of the log growth factors uses steps \(0,\ldots,n-1\). Consequently
\[
           n^{-1}\log B_n\le h_\pm(\pi_n)+t\chi(\pi_n)+O_t(1/n).
\]

All limits of \(\pi_n\) are supported on \(\mathcal M\). The current words occur in the language and their minimum lengths tend uniformly to infinity as the step grows, so joins do not affect any limiting cylinder. Furthermore every such limit satisfies \(D_*\pi=\pi\). To see this take the joint law at two successive steps. Any limit of a pair of empirical probabilities at steps going to infinity satisfies \(D\eta_{\rm out}=\eta_{\rm in}\), since run lengths in the interior are exactly the input word with only bounded endpoint errors on any fixed test window. The two marginals of the joint law have the same limit by telescoping. This avoids applying \(D\) to a possibly nonsmooth periodic word. Upper semicontinuity proves the inequality \(P_X(t)\le\max(h_\pm+t\chi)\).

## 4. Realizing an entire tree of choices at a single site

For the other direction we need a simultaneous realization argument. The input law may have many ergodic components and several lifts. Distinct paths must count distinct keys at the **same seed**, including when they pass through identical row laws.

Suppose a finite chain \(\nu_0,\ldots,\nu_n\) in \(\mathcal M\) satisfies \(D\nu_{j+1}=\nu_j\). Given an input row with law \(\nu_j\), choose a color by conditioning a \(\nu_{j+1}\)-row at a run start on its row of run lengths. The resulting integrated row is marked at the beginning of its zeroth run. This is an ordinary probability kernel from a row to a choice of two colors.

Starting with \(y\sim\nu_0\), successively using these kernels gives precisely a \(\nu_n\)-row conditioned at an \(n\)-cut, marked there and with its ancestors. Indeed at a run start the row of lengths has law \(\nu_{n-1}\). The extra condition of being an \(n\)-cut is the condition of an \((n-1)\)-cut on this row of lengths alone. It does not change the conditional color kernel. Induction proves the assertion. All conditioning events have positive probability. In particular the length \(L\) of the resulting tile satisfies
\[
                 E L=\prod_{j=0}^{n-1}\lambda(\nu_j)=G .             \tag{3}
\]
To verify the mean, the intensity of \(n\)-cuts is \(1/G\) by multiplying the successive start probabilities. The intervals between successive cuts partition the horizontal row, so intensity times the conditional mean length is one.

Now give the chain a tree structure. At each node of law \(\nu\), allow either one child \(\eta\) with \(D\eta=\nu\), or two with laws \(\eta,J\eta\) and this derivative. Two coincident children are allowed. Given the parent's actual row, generate the first child's color by the kernel just described. Assign its **opposite** to the second. This gives exactly the correct marginal kernel there by complementation, including when their laws coincide. Proceed through all nodes. Almost surely every leaf now has a valid marked expansion. In the classical case every resulting key is observed in \(W\), since a sufficiently large two-sided context around the marked cut in its terminal row recovers the key through \(n\) levels and occurs in \(W\). At any split the two paths use distinct colors, hence all the leaf keys are different.

For each fixed tree and each leaf \(w\) write \(G_w\) for (3). If \(t\ge1\), Jensen and this injection give
\[
               \sum_w G_w^t\le E\sum_w L_w^t\le\sum_{\text{all keys}}L_n^t .
\]
For \(t\le0\) put \(p=\Pr_{\nu_0}\{y_0=2\}\ge1/3\), common to the entire tree. By (3), \(G_w\ge p E[L_w\mid y_0=2]\). Therefore
\[
         \sum_w G_w^t
            \le p^t E\left[\sum_w L_w^t\ \middle|\ y_0=2\right]
            \le 3^{-t}\!\!\sum_{\text{seed-2 keys}} L_n^t .        \tag{4}
\]
Averaging first over different root sites for different leaves would lose the injection. Convexity and simultaneous realization are both needed.

## 5. From an invariant distribution to the pressure bound

Fix any admissible \(\pi\). At a root \(\nu\) of law \(\pi\), sample an unordered child pair according to the conditional distribution of \(\{\eta,J\eta\}\) given \(D\eta=\nu\), for \(\eta\sim\pi\). Give the two children their conditional probabilities within the pair, using equal probabilities at a fixed law of \(J\). Delete choices of probability zero, in particular every inadmissible complement. The pair already determines its derivative, so conditioning on that derivative does not change the probabilities within the pair. Repeat at each node down to depth \(n\). All disintegrations used here exist on compact metrizable spaces. An ordering of the pairs, if needed, can be fixed by the first differing cylinder in a countable list. Almost surely all retained nodes are admissible by stationarity and the finite number of choices.

Freeze the resulting tree including the probabilities. Take a random path down it using its indicated probabilities. Averaged over the trees, the law at each visited node is \(\pi\). The conditional path entropy given the tree, averaged over the trees, is exactly \(n h_\pm(\pi)\) by the chain rule. The expected \(\log G_w\) is \(n\chi(\pi)\). On each tree the finite relative entropy inequality gives
\[
    \text{path entropy}+t E_{\rm path}\log G_w
                               \le \log\sum_w G_w^t .
\]
Apply §4 and average. Dividing by \(n\) and taking the limit proves the reverse inequality in (1). Compactness and upper semicontinuity give attainment.

This argument drops all of the auxiliary future coordinates in the [earlier full-language formula](variational.md). It also works when an element of \(\mathcal M\) has many lifts with different allocations among its horizontal ergodic components. No probability distribution on those allocations is counted as an additional choice of a digit.

## 6. An equivalent bound by continuous test functions

For a positive continuous \(f\) on \(\mathcal M\), define
\[
  R_t(f)=\max_{\eta\in\mathcal M}
    \frac{\lambda(\eta)^t f(\eta)+
          {\bf1}_{\{J\eta\in\mathcal M\}}\,\lambda(J\eta)^t f(J\eta)}
         {f(D\eta)} .
\]
Omit an inadmissible second term entirely. A fixed law is counted twice. The maximum exists since the second term is present on a closed set. For the orders in (1),
\[
                         e^{P_X(t)}=\inf_{f>0} R_t(f).              \tag{5}
\]
Indeed, on **all** probabilities \(\pi\) on \(\mathcal M\), maximize
\[
        h_\pm(\pi)+\int(t\log\lambda+g-g\circ D)\,d\pi .
\]
For fixed \(g\in C(\mathcal M)\) the maximum is \(\log R_t(e^g)\), by the two-point entropy identity on each admissible pair. Conversely the infimum over \(g\) is \(-\infty\) unless \(D_*\pi=\pi\), when it gives exactly the objective in (1). Interchange the two operations by the compact convex minimax theorem (Sion). The space of probabilities is compact convex, the expression is concave upper semicontinuous on it and continuous affine in the unconstrained function. This proves (5). A single test function gives an upper bound, with no differentiability assumptions on the pressure.
