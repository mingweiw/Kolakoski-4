# Nonlinear readers with Euclidean contractions

This optional extension uses the [rank argument](irreversible_machines.md) for visibility and [entropy decoding](entropy_machines.md) for the geometry of two passes. It replaces exact recovery of discrete states by a quantitative estimate using observations with Gaussian noise.

## Statement

Fix dimensions $m_+,m_-$, and let $m=m_++m_-$. In the two deterministic passes permit states in arbitrary nonempty compact subsets of the corresponding Euclidean unit balls. At each lower label each pass applies a map of Lipschitz constant at most one to its own state. These maps may be nonlinear. The output is $F(s^+,s^-,a)$ of norm at most one, 1-Lipschitz in the two states for each label. An optional unitary factor per site may depend on the label alone.

For every fixed $m$ the same conclusion as (1) of the rank argument holds, with constants depending on $m$ and no state-count condition. The interval assertion also holds. The dimension and the Euclidean contraction condition matter. This statement uses no continuity in the lower label and no convexity of the state spaces.

## Information under contraction

Every distribution used below has finite support, since it is sampled from a finite computation. Write
$$
 J_r(X)=I(X;X+rG)
$$
for information in a noisy observation in Euclidean space, using independent standard normal noise. For $X$ in the unit ball in $\mathbb R^m$, $0\le J_r(X)\le (m/2)\log(1+r^{-2})$ by comparing the density of $X+rG$ with the centered Gaussian of covariance $(1+r^2)I$ and using nonnegativity of relative entropy.

Let $Y=B(X)$ for a map of Lipschitz constant at most one. With independent noises define
$$
 g(t)=I(X;\sqrt t X+rG,\sqrt{1-t}\,Y+rG'),\qquad 0\le t\le1.
$$
Then $g$ is nondecreasing. In fact for $0<t<1$, take $(X',Y')$ conditionally independent with the same posterior as $(X,Y)$ given both observations. One has
$$
 g'(t)=\frac{E(\|X-X'\|^2-\|Y-Y'\|^2)}{4r^2}\ge0. \tag{1}
$$
For a direct verification let $a=(\sqrt t X,\sqrt{1-t}Y)$ and $Z=a+rG''$ using the concatenated noise. The density $p$ of $Z$ is a finite Gaussian mixture. Its derivative in $t$ is $-\operatorname{div}(p E[\dot a\mid Z])$ and its spatial log derivative is $(E[a\mid Z]-Z)/r^2$. Differentiating $-\int p\log p$ and integrating by parts gives $r^{-2}E\langle\dot a,a-E[a\mid Z]\rangle$. The conditional noise entropy is fixed. Symmetrization with an independent posterior draw proves (1). All integrals and derivatives on closed subintervals of $(0,1)$ are justified by Gaussian tails, and continuity at the endpoints follows directly from the mixture densities. Thus $J_r(X)-J_r(Y)\ge0$, including under conditioning on any fixed context.

A small drop implies approximate recovery. Take $R\ge2$, $t=1/R^2$ and $r'=r/\sqrt{1-t}$. For two independent posterior draws $X,X'$ given just $Z_Y=Y+r'G'$,
$$
 \Pr(\|X-X'\|>Rr)\le C\sqrt{J_r(X)-J_r(Y)+m/R^2}. \tag{2}
$$
Indeed
$$
 I(X;\sqrt t X+rG\mid Z_Y)=g(t)-J_{r'}(Y)
 \le J_r(X)-J_r(Y)+\tfrac m2\log(1/(1-t)).
$$
For the last bound, adding independent Gaussian noise increases the entropy of the output by concavity under translation mixtures, while the noise entropy rises by $m\log(r'/r)$. Conditional on $Z_Y$, the mean relative entropy from the individual $\sqrt t X+rG$ channels to their mixture is the conditional information. By Pinsker's inequality, the triangle inequality and Jensen, the expected total variation between the two individual channels for the posterior pair is bounded by the square root of twice this information averaged over $Z_Y$. When $\|X-X'\|>Rr$ that variation is bounded below by the absolute positive constant $2\Phi(1/2)-1$, by projecting onto the line through the means. Here $\Phi$ is the standard normal distribution function. This proves (2).

## Averaging over windows

Suppose the tile bound fails along a sequence at fixed $m$. Use the tilt $P$ and length law $Q$ from the rank proof and let
$$
 A=-\log(\|S(\mathrm{root})\|/N)=o(h\Delta^2),\qquad
 h\Delta^2\to\infty.
$$
Set $L=\sqrt{h(1+A)}$, $r=e^{-3L}$, $\sigma=e^{-4L}$, $R=e^L$. Then $L=o(h)$, $A/L=o(1)$ and $Rr=e^{-2L}$. By the likelihood inequality stopped at any deterministic level, the expected negative log normalized norm of the sampled node there is at most $A$. For every fixed width and fixed positive visibility threshold, almost every window root therefore has $\|S(x)\|/|x|\ge e^{-L}$ at all visible subnodes. This uses Markov's inequality, the finite union bound over levels and conditional variation from $Q$ as in the rank proof.

Use one reader and one fixed descent depth $d$. As in entropy decoding, write $C$ for the context consisting of the window root type at height $l$ and the position of the sampled tile at height $l-d$. Write $T$ for its type, $X$ for its outgoing state, $Y$ for the root exit of this reader. Thus $T$ is a function of $C$ and $Y=B_C(X)$ is obtained by advancing through the remaining suffix. Let
$$
 E_j(u)=I(O_j;O_j+uG\mid \tau_j)
$$
for outgoing state $O_j$ at height $j$ and type $\tau_j$. Both $u=r,\sigma$ give $E_j(u)=O_m(L)$. The chain rule yields
$$
 I(X+uG;C\mid T)+
 E_C\big[J_u(X\mid C)-J_u(Y\mid C)\big]
 =
 E_{l-d}(u)-E_l(u)+I(Y+uG';C\mid\tau_l). \tag{3}
$$
Here $J_u(X\mid C)$ denotes evaluation on the fixed conditional law at a context. The final information on the right is bounded by the information between the root outgoing state and the sampled position given the root type, hence by the mean relative entropy of these $d$ descents against $Q$ as in the discrete proof. It averages to $o(1)$ for fixed $d$. The $E$ terms telescope with averaged endpoint cost $O_m(dL/h)=o(1)$. Each term on the left is nonnegative by (1). Thus both tend to zero in the average over starts and contexts. The $J_r$ drop remains no larger for **every initial part of the suffix**, again by (1).

## A decoder using just the common segment

Let $p$ be the conditional law of $X$ given $T$ and $q$ its conditional law given $C$. The order of averaging over heights stays fixed as in (3). By the first term there for $u=\sigma$, the distributions of $X+\sigma G$ under $p$ and $q$ differ in mean total variation by $o(1)$. Project each noisy point to a nearest point of the finite support of $p$, with fixed tie choices. Denote the resulting laws by $\bar p,\bar q$. Their mean total variation is still $o(1)$. The projection couples either original state with a new state differing by at most $2\sigma\|G\|$, since the support of $q$ is contained in that of $p$.

Let $B$ be any chosen initial part of the suffix in the given context and let $\tilde y$ be a point within $\sigma$ of $BX$. A decoder using only $T$, this part of the suffix and $\tilde y$ succeeds in estimating $X$ up to $4Rr$ with mean error probability $o(1)$, uniformly for such choices. Here are details of the transfer of (2) to this decoder.

* An ideal randomized decoder takes a noisy observation $BX+r'G'$ and draws a posterior state using the prior $q$. By (2), (3) and Jensen the probability of an error larger than $Rr$ tends to zero in the average.
* Independently project that posterior draw by adding $\sigma G$ and choosing the nearest support point as above. The projected draw differs by more than $Rr$ from the original draw with probability $o(1)$. Its joint law with the observation is the law obtained by taking $X'\sim q$, independently noising $BX'$ to obtain the observation and projecting $X'$ with fresh noise. This identity follows by the definition of posterior sampling.
* This joint law differs in total variation by $O_m(\sigma/r)$ from the law of an input from $\bar q$ and its own noisy observation. Indeed couple $X'$ with its projection and compare the two Gaussian channels conditional on that pair. Their total variation is at most the displacement of the two means divided by $2r'$ by Pinsker, and $B$ is a contraction. Changing $\bar q$ to $\bar p$ now costs at most $\|\bar p-\bar q\|_{\rm TV}$ more.
* Therefore, under the original observation marginal, the conditional law of the projected posterior draw differs from the posterior using $\bar p$ by $o(1)$ in mean total variation. The bound is twice the joint total variation just obtained, by inserting the joint law with the new posterior and old marginal. This justifies using the $\bar p$ posterior instead, keeping the true input $X$ and the original observation. Finally replace that observation by $\tilde y+r'G'$ at cost at most $\sigma/(2r')$ in total variation conditional on $X$. The resulting error exceeds $2Rr$ with vanishing mean probability.

This randomized rule now uses only $p$, $B$ and $\tilde y$. Make it deterministic by choosing a center maximizing the probability that its randomized output falls within $2Rr$ of the center. The candidate centers may be restricted to the support of $p$ since $X$ is one of them. Except with vanishing mean probability, the random output lies within $2Rr$ of the true state with probability greater than $1/2$. The maximizing center must then be within $4Rr$ of the truth. This argument works for each fixed choice of stopping piece. In a fixed width $W$ there are only finitely many stopping endpoints at tile boundaries through that depth, so the union of decoder failures has vanishing mean probability. As in the discrete proof, conditional variation then gives correctness for all visible pieces at almost every root.

## Entropy and comparison

Quantize each outgoing state of the marked tile by a nearest point of a maximal $\sigma$-separated net in its state set. This costs $O_m(L)$ at endpoints. Given the marked type, its upward trits and these quantized outputs, the quantized outputs at the root have at most $5^m$ possibilities by contraction and the disjoint-ball bound in a ball of radius $2\sigma$. Thus the upward entropy lower bound drops by at most $m\log5/n$. Choose a fixed $n\ge10000$ large enough that this is less than $0.002$. The near-resonant threshold in the joint argument may be decreased to $\min(10^{-8},10^{-4}/(n+9))$, keeping the singleton contribution below $0.001|1-w|$ there. All other numerical bounds hold with the same constants, and the record cost only decreases.

Use the three visible pieces per anchor and witness as in entropy decoding. For each fixed auxiliary parameter recover outgoing states of the preceding and following pieces from the common quantized outputs of the marked tile using the decoder above. Advance by contraction to the middle piece. In two matched realizations the recovered states agree, so the actual incoming states at either middle piece differ by $O(Rr)$ for both readers. The argument uses only one of these directions if the other reader is trivial. Follow the same diagonal as in the discrete proof. Since the unitary factors depend only on labels, they agree exactly. The two sums divided by physical length differ by $O(Rr)$ on identical middle pieces by the Lipschitz condition. Their unit directions therefore differ by $O(e^L Rr)=O(e^{-L})=o(\Delta)$. All scalar comparisons follow. The entropy upper bound $<0.397$ contradicts the adjusted lower bound $>0.4046-0.002$. The interval reduction uses the actual incoming state at each end of each complete tile.

The restriction to label-dependent unitaries is essential to this proof. No estimate for a product of arbitrarily many slightly differing unitaries is used.
