# An entropy formula for smooth complexity and the extreme growth rates

15 December 2026

Use natural logarithms, \(q=3/2\), and \(d_0=\log 2/\log q\). Integrating a word \(v\) with entering color \(i\in\{1,2\}\) means writing alternating runs starting with \(i\), with lengths the digits of \(v\). Denote this by \(I_i v\). For a string \(w\) of choices use them in reading order, so \(I_{wi}v=I_i(I_w v)\). Write \(L_h=|I_w 2|\) for independent fair choices of the \(h\) colors.

Recall the [moment exponent and complexity result](complexity.md),
\[
  \Psi(t)=\lim_h h^{-1}\log E L_h^t,\qquad
  \Psi(-d)=-\log 2,\qquad P(n)=n^{1+d+o(1)}.
\]
Here \(P(n)\) counts the full smooth language, and \(d\ge d_0\). This note gives a maximization formula for \(d\) in terms of stationary sequences of integrations. The two extreme exponential growth rates in this formula are realized by eigenmeasures of [the run derivative](eigenlaws.md). All results here are about the full language unless specifically qualified.

## 1. State space and allowed laws

Let \(\nu_v\) be the empirical row law obtained by repeating a nonempty finite word \(v\) periodically in both directions and taking a uniform shift. Write \(\lambda(\nu)=\int x_0\,d\nu(x)\) for the digit mean of a probability on rows. Store in one state \(s(v)\) the whole array
\[
              \big(\nu_{I_w v}\big)_{w\in\{1,2\}^*}.
\]
This is an element of a compact metrizable product of spaces of probabilities, with the weak topology in each coordinate. The coordinate indexed by the empty word is the root. Define \(K\) to consist of limits of \(s(v_j)\) for smooth words with \(|v_j|\to\infty\). Equivalently intersect the closed tails obtained by imposing \(|v|\ge j\). Thus \(K\) is nonempty and compact.

Every coordinate of a state in \(K\) is a horizontally shift-invariant probability supported on two-sided smooth rows. Indeed an integration preserves smoothness, since the trimmed derivative is a factor of the input. Boundary effects from the periodic join vanish on fixed windows. The maps \(F_i\) taking coordinate \(w\) from the old coordinate \(iw\) are continuous, send \(s(v)\) to \(s(I_i v)\) and preserve \(K\). Write \(\nu(s)\) for the root law and \(\lambda(s)=\lambda(\nu(s))\). At every state
\[
  \lambda(F_1s)+\lambda(F_2s)=3,\qquad
  4/3\le\lambda(s)\le5/3 \quad(s\in K).                             \tag{1}
\]
The two root children are complementary. The bounds come from the absence of triples. For \(s_0=s,\ s_{j+1}=F_{i_{j+1}}s_j\) put
\[
  G(s,w)=\prod_{j=0}^{h-1}\lambda(s_j),\qquad w=i_1\cdots i_h .
\]
On finite-word states \(G(s(v),w)=|I_w v|/|v|\). This identity passes to the limit as a continuous function of the state for each fixed \(w\).

An **allowed law** is a probability \(\pi(ds,di)\) on \(K\times\{1,2\}\) such that \(s\) and \(F_i s\) have the same distribution. Denote its state marginal by \(\mu\) and its conditional choice probabilities by \(p_i(s)\). The allowed laws form a compact convex set since the invariance conditions are integrals of continuous functions. Stationary laws exist for every continuous choice rule by taking limit points of Cesàro averages on \(K\). Define
\[
       \chi(\pi)=\int\log\lambda(s)\,d\mu,\qquad
       h(\pi)=\int-\sum_i p_i(s)\log p_i(s)\,d\mu ,
\]
where \(0\log0=0\). The second number is the conditional entropy of a choice given its current state. It is upper semicontinuous and concave in the joint law. For example it is the infimum of the continuous affine functions \(\int-\log b_i(s)\,d\pi\) over continuous positive probability vectors \(b\). The relative entropy inequality proves one direction. For the other first mix the true probabilities with a small positive fraction of the fair rule, then approximate the first coordinate in \(L^1(\mu)\) by continuous functions clipped to the same bounds. The log is Lipschitz there and mixing costs at most minus the log of the retained fraction. This argument also works on the full ambient product, including the finite-word states.

## 2. The formula

For \(t\le0\) or \(t\ge1\),
\[
   \boxed{\quad
       \Psi(t)=\max_{\pi}\{t\chi(\pi)+h(\pi)-\log 2\}.
       \quad}                                                     \tag{2}
\]
For \(0<t<1\) our argument gives only \(\Psi(t)\le\max_\pi\{t\chi+h-\log 2\}\). We make no equality assumption there.

**Upper bound on the expression being maximized.** Start with the stationary state marginal of an allowed law. At each step choose the next color using the conditional probabilities given the current state, with fresh randomness. This is a stationary Markov construction. Conditional on the initial state, the entropy of the \(n\) choices, averaged over that state, is \(nh(\pi)\) by the entropy chain rule. The expected log of \(G(s,w)\) is \(n\chi(\pi)\). The finite entropy inequality (or nonnegativity of divergence from weights proportional to \(G^t\)) gives
\[
 n(t\chi+h-\log2)
       \le\int\log\left(2^{-n}\sum_{|w|=n}G(s,w)^t\right)d\mu(s).
\]
Uniformly in \(s\in K\) the quantity inside the log is at most \(C_t E L_n^t\), with \(C_t=5^{-t}\) for \(t<0\) and 1 for \(t\ge1\) or \(t=0\). To see this first take any smooth input of length at least three. For negative orders retain only the occurrences of 2, at least one fifth of the letters, and apply convexity to their output lengths. For orders at least one use all letters, convexity, and the fact that the expansion of 1 is a prefix of the expansion of 2 with identical entering colors. In both cases the preceding part of the input permutes the entering phase vectors, so each letter has the required fair average. This is precisely [the composition estimate](complexity.md). Take limits of finite-word states for fixed \(n\), then send \(n\) to infinity in the entropy inequality.

**Attainment of at least the moment rate.** Start from \(s(2)\). For each \(n\), assign the \(2^n\) paths probabilities proportional to \(L_n^t\). Let \(H_n\) be their Shannon entropy and \(\pi_n\) the joint law of state and next choice at a uniform index \(0,\ldots,n-1\). This time use the ambient state space. Then
\[
   \frac{\log E_{\rm fair} L_n^t}{n}
      =t\chi(\pi_n)+H_n/n-\log 2
      \le t\chi(\pi_n)+h(\pi_n)-\log 2.
\]
Indeed conditioning additionally on the index and the full past of choices can only decrease conditional entropy. The state is determined by that past. The initial and final state marginals in the stationarity test telescope with error \(O(1/n)\) on bounded observables. Also the minimum length from seed 2 tends uniformly to infinity. Thus every subsequential weak limit is an allowed law on \(K\). Upper semicontinuity of the entropy gives the claimed lower bound for the maximum, valid for every real \(t\). This proves (2).

## 3. The root and two boundary slopes

In particular
\[
        \boxed{\quad d=\max_\pi\frac{h(\pi)}{\chi(\pi)}.\quad}        \tag{3}
\]
At the root the maximum of \(h-d\chi\) is zero and every denominator is positive. This formula uses entropy per choice, with the state recording the possible continuations. It does not identify \(h\) with a horizontal shift entropy.

Call a choice rule fair if \(p_i=1/2\), and call it length weighted if \(p_i(s)=\lambda(F_i s)/3\). The sums equal one by (1). Write \(J\) for the excess canonical speed in [the pressure calculation](length_pressure.md). Then
\[
 \begin{aligned}
    \Psi'_-(0)&=\min_{\pi\ {\rm fair}}\chi(\pi)\le\log q,\\
    \Psi'_+(1)&=\max_{\pi\ {\rm length\ weighted}}\chi(\pi)=\log q+J.
 \end{aligned}                                                     \tag{4}
\]
At zero the maximizing laws in (2) have exactly the fair rule. At one use invariance to replace \(\int\log\lambda(s)\,d\mu\) by \(\int\log\lambda(F_i s)\,d\pi\). Then
\[
  \chi+h-\log2-\log q
          =-\int D\big(p(s)\Vert(\lambda(F_i s)/3)_i\big)\,d\mu .
\]
The optimizing laws are exactly the length-weighted ones. To take a right derivative of a maximum of affine functions at an endpoint, use at the endpoint an optimizer with largest slope. For the reverse inequality take optimizers just to the right. By compactness and upper semicontinuity any cluster law is an optimizer at the endpoint, and the slope is continuous. The left derivative uses the smallest slope. This gives (4), with the identification of \(J\) from \(\Phi(t)+t\log q=\max(-\log2,\Psi(t))\) and the derivative of \(\Phi\) at one from the right.

For every fair stationary rule, the mean of \(\lambda(s)\) is \(q\) by (1) and stationarity. Jensen then gives \(\chi\le\log q\). For the length-weighted rule, stationarity gives \(\chi-\log q=\int D(p(s)\Vert(1/2,1/2))\,d\mu\ge0\). Thus the two endpoints in (4) measure the most that either bias can cost in a stationary law.

The minimum fair speed is also the almost sure log growth rate from any fixed finite word, by [a maximal inequality using several possible durations](fair_speed.md). The [pressure measures](tree_dimension.md) realize other exposed slopes by laws on entire infinite lists of choices.

Several consequences follow.

* If \(d=d_0\), every fair stationary rule has \(\chi=\log q\) by (3). Equality in Jensen gives \(\lambda(s)=q\) almost surely. Every finite sequence of choices has positive conditional probability, so almost surely **all** descendants of the state also have mean \(q\). All their length ratios are \(q^{|w|}\). This last assertion concerns length data and does not force uniqueness of the horizontal row laws.
* If \(d=d_0\), convexity, Jensen at negative orders and \(\Psi(0)=0,\ \Psi(1)=\log q\) force \(\Psi(t)=t\log q\) on \([-d_0,1]\). Indeed there is equality at \(-d_0,0,1\) on a common chord. A corner at one from the right is not excluded by this argument.
* If \(J=0\), every length-weighted stationary law almost surely has \(p_i=1/2\) by the divergence formula, hence also has all its descendant means equal to \(q\).
* For a fair stationary law, write \(Z=(\lambda-q)/q\). The distribution of \(Z\) is symmetric by the two equally likely complementary children. Therefore
\[
    \frac12 E Z^2\le -\tfrac12 E\log(1-Z^2)
     =\log q-\chi\le\log q-\frac{\log2}{d}.
\]
This bounds mean squared bias in every fair stationary **integration** process by the complexity gap.

## 4. Extreme speeds

Let \(l_n\) and \(u_n\) denote the minimum and maximum of \(L_n\) over all colors. Then the limits \(r_-=\lim l_n^{1/n}\), \(r_+=\lim u_n^{1/n}\) exist and
\[
    \boxed{\quad
       \log r_-=\min_\pi\chi(\pi),\qquad
       \log r_+=\max_\pi\chi(\pi).
    \quad}                                                        \tag{5}
\]
One proof is direct from (2). For \(t>1\) the difference between \(n^{-1}\log E L_n^t\) and \(t\,n^{-1}\log u_n\) lies between \(-\log2\) and 0. For \(t<0\) replace \(u_n\) by \(l_n\). The entropy cost in (2) is also between \(-\log2\) and 0. Thus the limsup and liminf of either normalized log extreme differ from the respective optimal slope by at most \(\log2/|t|\). Send \(t\) to the corresponding infinity.

In particular
\[
     4/3\le r_-\le 2^{1/d}\le q\le qe^J\le r_+\le5/3.               \tag{6}
\]
For the second inequality use (3) and \(h\le\log2\). For the next to last use (4). [The simultaneous discrepancy search](growth.md) puts both extreme rates in a much smaller explicit interval. The next note shows that both are also ordinary **means of stationary row laws** satisfying a linear run-induction equation.

[The position-path formula](trit_pressure.md) gives a different entropy maximization for nonnegative orders, over ordinary stationary processes on three symbols. Its endpoint argument gives the dimension at maximum speed.

The [formula on horizontal laws](law_pressure.md) now gives the same two pressure ranges using a single horizontal law per state. It also handles the prescribed language. Its [maximizers at order one](law_maximizers.md) characterize canonical ergodicity.
