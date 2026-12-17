# Oscillation of information in ordinary prefixes

16 December 2026 · Proposed proof for review

Let \(X\) be the one-sided space of all smooth rows in the [raw prefix metric](raw_metric.md), and \(\rho\) the canonical law. For a ray \(y\) put
\[
    V_n(y)=\frac{\log n}{H(y[0:n])},\qquad n\ge2,
\]
where \(H\) is the number of trimmed derivatives to length at most one. Equivalently, \(V_n\) differs by \(o(1)\) from \(\log3\) divided by the observed information \(-\log\rho[y[0:n]]/\log n\). Indeed the numerator of the information is \(H\log3+O(1)\) and \(H\) is bounded above and below by positive multiples of \(\log n\) for long words.

Use the [trit notation](trit_spectrum.md)
\[
   P(t)=\log2+\Psi(t),\qquad
   u_0=P'_+(0),\quad w_1=P'_-(1),\quad w=P'_+(1),\qquad
   F(v)=\min_{0\le t\le1}\{P(t)+(1-t)v\}.
\]
Here \(\Psi\) is the length pressure from 2. For \(u_0\le v\le w\) write \(D(v)=F(v)/v\). It is continuous and decreasing since each expression being minimized after division has the form \(P(t)/v+1-t\), with \(P(t)\ge\log2\).

**Theorem.** Suppose \(a\le b\) and both belong to \([u_0,w_1]\cup\{w\}\). Write \(E(a,b)\) for the rays with \(\liminf V_n=a,\ \limsup V_n=b\). Then
\[
        \boxed{\quad
             \dim_H E(a,b)=D(b),\qquad
             \dim_P E(a,b)=D(a).
           \quad}                                                  \tag{1}
\]
For example this gives every single level at a corner strictly between orders zero and one, including the entire interval of slopes at the corner. It also includes the singleton \(w\), where \(D(w)=\log3/w\). The [earlier level proof](raw_levels.md) covers the extra singleton \(u=P'_-(0)\), potentially outside this range. We make no claim that the speeds are different. For the largest speed and the one-sided slopes at orders above one see [the orbit theorem](orbit_spectrum.md).

This result uses the **full** language. The [Hausdorff dimension of the whole space](raw_dimension.md) and of the classical orbit closure can be obtained without knowing the entire spectrum of levels.

## 1. Upper bounds for arbitrary raw prefixes

For fixed \(0\le t\le1\), put \(s=P(t)/\log3>0\). By the [canonical moment formula](renyi.md),
\[
                       \sum_{|z|=n}\rho[z]^s=n^{1-t+o(1)} .
\]
If \(V_n\ge v>0\), the mass of the prefix is at least \(3^{-\log n/v}/2\). Its number of possibilities is thus at most \(n^{1-t+P(t)/v+o(1)}\). Optimize in \(t\). For packing dimension use \(v=a-\epsilon>0\) eventually, with a countable union over the possible cutoffs. For Hausdorff dimension use \(v=b-\epsilon>0\) infinitely often, decreasing \(v\) by another \(\epsilon\) if needed to restrict to powers of 2 by rounding \(n\) down. Monotonicity of \(H\) permits this rounding. Sum the cylinder costs over dyadic scales and let \(\epsilon\downarrow0\).

## 2. Blocks added in the direction of the ancestors

The direction is important. We construct trits at times \(-1,-2,\ldots\), adding the next block **before** the preceding ones. Inside each block use chronological order from ancestor to descendant. Take the digit at time zero to be 2. As in [the orbit proof](orbit_spectrum.md#4-a-mark-with-a-fixed-end-time), the \(m\) trits before time zero and the final digit specify a nested sequence of marked tiles. Write \(L_m\) for the whole length and \(C_m\) for the length from the mark through the right end, inclusive.

Use block lengths \(i=1,2,\ldots\) with \(m_j=j(j+1)/2\), and the sampling rule of [the trit interval proof, §§2–4](trit_spectrum.md#2-producing-blocks-with-given-local-speeds). For precision, the local length \(X_i\) is that of the expansion according to the \(i\) trits of the block in chronological order. A particular block has probability
\[
       e^{-i P_i(p_i)} X_i^{p_i-1},\qquad
       P_i(p)=i^{-1}\log\sum_{|z|=i} L_i(z)^p .
\]
The sum is over histories of \(i\) bits without the last orientation. The parameter \(p_i\) may depend on the previously added blocks. Choose it to approximate the current target \((t_i,v_i)\) on the graph of subgradients from \((0,u_0)\) to \((1,w_1)\), with
\[
                |p_i-t_i|+|P_i'(p_i)-v_i|=o(1).
\]
This is possible uniformly by the convexity argument in that proof. Move back and forth between the two targets at \(a,b\), clamping \(w\) to \(w_1\). Move \(t_i+v_i\) by \(1/(i\log(i+2))\) or stop at a target. Hold an ordinary target on arrival number \(l\) for at least one block and until both \(\log L_{m_j}/m_j\) and \(\sum_{i\le j}\log X_i/m_j\) are within \(1/l\) of the prescribed speed. Use \(p_i=1\) during a special hold at \(w\) and wait for the first ratio to be within \(1/l\) of \(w\). For a singleton use the fixed rule throughout.

We recall which estimates are unchanged by reversal of the order of the blocks. At \(m=m_j\), \(t=t_j,\ B=\prod_{i\le j}X_i\), the trit cylinder probability is
\[
            \log\beta([\xi]_m)=-m P_m(t)+(t-1)\log B+o(m)          \tag{2}
\]
uniformly. Indeed each prefix was sampled by successive choices of the indicated probabilities, and target variation over the last fixed proportion of the block indices is \(o(1)\). The identity
\(\sum_{\xi:\pi_m(\xi)=z}1/B=1\)
uses any **fixed partition in chronological order**, including the partition \(j,j-1,\ldots,1\). It is a counting identity, independent of the sampling order. The restricted sums and moment comparison of [§3](trit_spectrum.md#3-comparing-local-growth-true-growth-and-information) therefore hold verbatim. The bounded-difference estimate for \(\sum\log X_i\) uses the order of sampling. Consequently at every almost sure accumulation triple
\[
              (t_j,\log L_m/m,\log B/m)\longrightarrow (t,r,d)
\]
we have the following alternatives.

* At \(0<t<1\), \(r=d\) equals the limiting target speed.
* At \(t=0\), \(u_0=d\le r\le u_0\), since no special hold at zero is used.
* At \(t=1\), \(w_1\le r\le d\le w\), and without the special rule \(d=w_1\).

A permanent ordinary hold is thus excluded almost surely. For a special hold one detail changes. Conditional on the finite suffix already drawn, if uniform trits are now used indefinitely, the speed still tends almost surely to \(w\). Indeed this is **fixed-end** growth of independent uniform trits, conditioned on a particular finite suffix of positive probability. Use (6) of [the orbit proof](orbit_spectrum.md#4-a-mark-with-a-fixed-end-time) in the full space at \(P'_+(1)\), or [the independent trit proof](raw_levels.md#3-growth-when-the-end-time-is-fixed) with its growth law replaced by the uniform-trit law. The last color does not affect the length. Coupling until each hold ends proves that the desired speeds are reached.

In particular all cluster speeds of \(\log L_m/m\) at block ends lie in \([a,b]\), and the two endpoints are reached. By (2) the normalized trit information differs from \(F(\log L_m/m)\) by \(o(1)\) there. For \(t=1\) use \(F(r)=\log3\) throughout \([w_1,w]\).

## 3. Why the same speeds apply to the right arm

We show \(\log C_m=\log L_m+o(m)\) almost surely at block ends. Set \(s>0\). In a fixed history fiber of size \(L\) at most \(L e^{-sm}\) trit words have right arm \(\le L e^{-sm}\). By Hölder and the identity of §2 the sum of \(B^{t-1}\) over these words is at most \(L^t e^{-tsm}\). Use (2), rounding \(t\) on a mesh of step \(1/m\) at bounded multiplicative cost, as in the trit interval proof. This excludes the event eventually whenever \(t\) stays bounded away from zero.

To handle \(t\to0\), discard the words with \(B<L e^{-sm/2}\). Almost surely these do not occur along such a subsequence by \(d=r\) at zero. On the remainder with short arm, the sum of \(B^{t-1}\) is at most
\[
             L e^{-sm}\,(Le^{-sm/2})^{t-1}
                          \le L^t e^{-sm/2}.
\]
Sum as before and apply Borel–Cantelli for a sequence \(s\downarrow0\). This explains why the endpoint \(u_0\) is included even when there could be a gap between the two derivatives at zero.

We also need \(H(\text{right arm})/m\to1\). It suffices to see seven first children of doubles in the **oldest individual block of length \(j\)**. Its conditional probability per trit word is at most \(e^{-j P_j(p)}\). We give a strict improvement on \(2^{-j}\) uniformly even near zero, except for paths starting with a long singleton delay.

In detail, under block parameter \(0\le p\le1\), condition first on the block's \(j\) history bits. Compared with fair histories the law is proportional to \(L_j^p\). A delay of at least \(l\) initial 1's has probability at most \(2^{-l}\), since after a delay the remaining length has the shorter fair-seed law before tilting and its \(p\)-moment cannot exceed that at \(j\). Outside a delay of \(j/2\), the block length is at least \(c(4/3)^{j/2}\). For \(p\le1/2\) this gives the strict exponential improvement on individual trit probabilities by \(L_j^{p-1}\). For \(p\ge1/2\) the normalizing sum itself is at least \(c\,2^j(4/3)^{j/2}\) by keeping seed 2. Thus the \(O(j^6 2^j)\) exceptional words with at most six first children have summably small probability, uniformly in the chosen parameter, including the delay bound. The seven added siblings in this oldest block and [the seven-tile argument](word_entropy.md) now give \(m-j < H(\text{right arm})\le m\).

The right arms give an infinite smooth ray. For an arbitrary prefix length \(n\), take \(j\) with \(C_{m_j}\le n<C_{m_{j+1}}\). Monotonicity gives \(H(y[0:n])/m_j\to1\). Along any subsequence on which the two consecutive normalized log arm lengths have limits, at least one below \(w_1\), we have
\[
                  \log C_{m_{j+1}}-\log C_{m_j}=o(m_j).            \tag{3}
\]
To check this, the trit information at successive block ends differs by \(O(j)\) by the finite sampling probabilities. Consequently the two limiting \(F\)-values agree along any convergent subsequence of the pair of speeds. The function \(F\) is strictly increasing below \(w_1\), by the supporting minimizer at the larger speed if below \(w_1\), or by an intermediate point otherwise. This proves (3) unless both speeds lie in \([w_1,w]\).

If both limiting speeds lie in \([w_1,w]\), the entire interval between them has \(F=\log3\). Thus even allowing jumps in this case, we always have
\[
   a-o(1)\le V_n\le b+o(1),\qquad
   -\log\beta([\xi]_{m_j})=m_j(F(V_n)+o(1)).
                                                                    \tag{4}
\]
The endpoint speeds occur by taking the complete arms. No estimate on ratios of lengths of adjacent tiles is needed.

## 4. The mass on raw prefixes

Let \(\nu\) be the image law of the constructed ray. At \(m=m_j\), if a test word \(z\) of length \(n\) contains the arm as a prefix and the arm has height at least \(m-j\), the address already gives the shortest prefix of \(z\) reaching that threshold. Therefore at most \(2\cdot3^j\) depth-\(m\) addresses can contribute for each such \(z\), by the canonical cylinder mass comparison of [the one-sided level proof](raw_levels.md#4-why-missing-the-entire-left-side-costs-no-exponent).

For the Hausdorff lower bound restrict to a positive-mass set where (4) and the arm height bounds hold within a fixed small tolerance \(\epsilon\) from a common cutoff. For a raw word \(z\) of large length \(n\), sum over the possible \(j\) with \(C_{m_j}\le n<C_{m_{j+1}}\). There are \(O(\log n)\) terms since \(a>0\). The preceding count and (4) bound each by \(2\cdot3^j n^{-D(b)+O(\epsilon)}\), and \(j=O(\sqrt{\log n})\). This proves the Hausdorff lower bound on letting \(\epsilon\) tend to zero.

For packing apply the same argument on cylinders where \(|V_n-a|<\epsilon\), for the bound \(n^{-D(a)+O(\epsilon)+o(1)}\). Almost every sampled ray has such prefixes at arbitrarily large **dyadic** lengths. Take lengths \(C_{m_j}\) with rate tending to \(a\) and round up, using monotonicity of \(H\) for the upper bound on \(V_n\) and (4) for its lower bound. In any positive-mass subset of the restriction, such cylinders at \(n=2^i\) capture at least \(i^{-2}\) of its mass for infinitely many \(i\), by Borel–Cantelli. This forces the upper box lower bound \(D(a)-O(\epsilon)\) on the subset. Use the countable-cover characterization of packing dimension, taking closures of covering sets without changing upper box dimension. Let \(\epsilon\downarrow0\). This proves (1).
