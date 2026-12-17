# Cycle counts and the dimension of period levels

16 December 2026

Sample one element \(g\) with Haar law in the [generated phase group](phase_group.md). All the conclusions below use the same \(g\) at successive depths. The alphabet consists of positive integers of opposite parity. For each cycle \(c\) at depth \(n\) put \(D(c)=\log_2|c|\). Define
\[
 Z_n(z)=\sum_{c} z^{D(c)},\qquad
 \lambda(t)=\frac{1+\sqrt{1+4t}}{2},\qquad
 x(t)=\frac12\left(1-\frac1{\sqrt{1+4t}}\right),\qquad
 V(t)=\frac{t}{(1+4t)^{3/2}}.
\]
Use natural logarithms except where a base is indicated.

**Theorem 1.** Almost surely there is a positive real analytic function \(W(t)\) on \(0<t<\infty\) such that
\[
             Z_n(t)=\lambda(t)^n(W(t)+O(e^{-\eta n}))              \tag{1}
\]
locally uniformly, for some \(\eta>0\) on each compact positive interval. In particular the number of cycles grows like a positive multiple of the golden ratio to the \(n\)-th power. For any fixed \(t>0\), give each cycle weight proportional to \(t^{D(c)}\). For almost every \(g\) the distribution of
\[
                    \frac{D(c)-nx(t)}{\sqrt{nV(t)}}
\]
tends to the standard normal. At \(t=1\) we sample a cycle uniformly, with speed \((1-1/\sqrt5)/2\). At \(t=2\) we sample a list uniformly, with speed \(1/3\) and variance per level \(2/27\). Indeed \(Z_n(2)=2^n\) exactly.

There is also a local estimate. Write \(N_{n,k}\) for the number of cycles of length \(2^k\). Almost surely, uniformly for \(k/n\) in any compact subinterval of \((0,1/2)\), taking \(x(t)=k/n\),
\[
             \boxed{\quad N_{n,k}\sim
                 \frac{W(t)\lambda(t)^n t^{-k}}
                      {\sqrt{2\pi n V(t)}} .\quad}                 \tag{2}
\]

**Theorem 2.** On infinite binary lists give a common prefix of \(n\) bits the scale \(2^{-n}\). Write \(D_n(\omega)\) for the binary logarithm of the period of its depth-\(n\) prefix. Almost surely, simultaneously for \(0\le x\le1/2\), the levels \(E_x=\{\omega:D_n(\omega)/n\to x\}\) are nonempty and
\[
 \boxed{\quad
 \dim_H E_x=\dim_P E_x
       =x+\frac{(1-x)H(x/(1-x))}{\log2},\quad
 H(y)=-y\log y-(1-y)\log(1-y) .
 \quad}                                                            \tag{3}
\]
Use continuous endpoint values. Speeds outside this interval are impossible. In particular the level at speed zero has dimension zero. This is consistent with [absence of any finite-period ray](haar_minimum.md).

These are results for group elements uniform at every finite depth. They are not based on the assumption that actual smooth input segments mix to this law.

## 1. Means and the cycle tree

We use the [conditional independence and restart lemmas](haar_sections.md). In the cycle tree a node has either two children of unchanged weight or one child with weight multiplied by \(z\). The choice is determined by the root flip of its residual permutation. Conditional on the triples of all nodes through a level, the residual elements at that level have independent conditional Haar distributions.

Write \(F_n(z)=E Z_n(z)\). From a uniform list with period exponent \(D_n\) one has
\[
               Z_n(z)=2^n E_{\rm list}(z/2)^{D_n}.
\]
Thus the two renewal alternatives give
\[
       F_0=1,\quad F_1=1+z/2,\qquad F_n=F_{n-1}+z F_{n-2}
                                     \quad(n\ge2).                 \tag{4}
\]
Take complex \(z\) near any positive \(t\), with the analytic continuation of \(\lambda\) there. The second root \(\lambda_-=1-\lambda\) is smaller in modulus. The coefficient of \(\lambda^n\) in \(F_n\) is \((1+z/2-\lambda_-)/(\lambda-\lambda_-)\), positive on the positive axis.

Conditional on any initial triple \(\kappa\), the corresponding mean for \(n\ge7\) is a mixture of
\[
                     2^l(z/2)^j F_{n-l}(z),\qquad 0\le j\le l\le7 .
\]
Indeed restart along a random list after \(l\) bits with \(j\) doublings, leaving an unconditional residual element. Consequently the normalized conditional mean on a compact positive interval has a limit bounded above and **below away from zero**, uniformly in \(\kappa\). Moreover for
\[
                       A_n=Z_{n+1}-\lambda Z_n
\]
we have \(|E_\kappa A_n|\le C |\lambda_-|^n\) on small closed complex neighborhoods of any positive \(t\), uniformly in the triple. Finitely many early times enlarge \(C\).

## 2. Almost sure analytic limits

The key strict inequality is
\[
                       \lambda(t^2)<\lambda(t)^2\quad(t>0).
\]
Indeed with \(u=\lambda(t)>1\), \(u^4-u^2-t^2=2u^2(u-1)>0\). Thus on a sufficiently small complex disk about any \(t>0\) both \(\lambda(|z|^2)\) and \(|\lambda_-(z)|^2\) are uniformly smaller than \(|\lambda(z)|^2\) by a fixed factor.

Expand \(A_n\) by the cycle tree as the sum over depth-\(n\) nodes of \(z^{D(c)} A_0(c)\), the final term using the residual permutation at the node. In its squared modulus, pairs at one node cost at most \(C E_\kappa Z_n(|z|^2)\). For a pair of distinct nodes, group by their last common ancestor at depth \(j<n\). This ancestor must have had two children of unchanged weight. Given all the triples through those children, the two descendant sums have independent conditional laws. Their cross term is bounded in expectation by the product of their mean bounds. Therefore
\[
 E_\kappa|A_n|^2\le C\lambda(|z|^2)^n+
       C\sum_{j<n}\lambda(|z|^2)^j\,|\lambda_-|^{2(n-1-j)}.         \tag{5}
\]
Here the mean estimate from §1 bounds the earlier squared weights, uniformly also for small \(j\).

Dividing by \(|\lambda|^{2n+2}\) gives exponential decay for the mean square of successive differences of \(Z_n/\lambda^n\). Cauchy's formula on a smaller disk gives the same exponential bound, with changed constants, for the expected squared supremum there. Summing the differences yields a locally analytic limit \(W\) with finite second moment of the supremum on compact subintervals, uniformly in the initial triple. Exponential convergence almost surely follows by Markov's inequality and Borel–Cantelli at a slightly smaller exponent. Use countably many disks and also apply this argument in all descendant subtrees.

At any fixed real \(t>0\), the lower mean and upper second-moment bounds give a uniform positive lower bound on \(\Pr_\kappa(W(t)>0)\) by Cauchy–Schwarz. The limit satisfies, for every depth \(j\),
\[
       W(t)=\lambda(t)^{-j}\sum_{c\text{ at }j} t^{D(c)}W_c(t),      \tag{6}
\]
where \(W_c\) is the limit in the subtree rooted at \(c\). All terms are nonnegative. There are at least \(2^{\lfloor j/2\rfloor}\) conditionally independent subtrees given their triples and the preceding history. The probability of vanishing is therefore zero. For simultaneous positivity, take two distinct nodes at depth two and condition on the triples through that depth. The positive real zeros of the first limit are at most countable by analyticity and positivity at 1. Independently the second has probability zero to vanish at any of those zeros. Equation (6) gives positivity everywhere for the root. This proves (1).

## 3. Distribution at a single large depth

The first two logarithmic derivatives of \(\lambda\), with respect to \(\log t\), are \(x(t)\) and \(V(t)\). In (1) take the ratio at \(t\exp(iu/\sqrt{nV(t)})\) and \(t\). After centering by \(nx(t)\) the characteristic function tends to \(e^{-u^2/2}\) by Taylor's formula, proving the normal limit.

For the local version it remains to control angles separated from zero. On any compact subset of \(0<|z|<\infty\) away from the positive real axis, both roots of \(w^2=w+z\) have modulus strictly below \(\lambda(|z|)\) by a uniform factor. Indeed \(|w|^2\le|w|+|z|\), with equality at the larger bound only if \(w,z\) point in the same direction and \(w^2\) does too. This requires the positive direction. Thus on small neighborhoods of each point off the positive axis the means in (4), also conditional, are bounded by \(C R^n\) for some \(R<\inf \lambda(|z|)\). A possible double root contributes at most a linear factor, absorbed by a strict margin. This uniform bound follows also by expanding the quotient of a difference of two powers by the difference of their roots as a sum of monomials.

Apply the same last-common-ancestor estimate as in (5), this time to \(Z_n\) itself, with \(R\) in place of \(|\lambda_-|\). Shrinking the neighborhoods if needed, \(\sup \lambda(|z|^2)<\inf\lambda(|z|)^2\). Cauchy's formula and Borel–Cantelli give an exponentially small bound on \(|Z_n(z)|/\lambda(|z|)^n\) locally uniformly away from the positive axis. Use a countable cover of the indicated domain.

To extract \(N_{n,k}\), integrate \(t^{-k}Z_n(te^{i\theta})e^{-ik\theta}\) against \(d\theta/(2\pi)\) on \([-\pi,\pi]\), choosing \(x(t)=k/n\). The estimate just proved handles all angles outside a fixed small neighborhood of zero. Inside use (1) in its analytic form and
\[
 \log\lambda(te^{i\theta})-\log\lambda(t)
      = i x(t)\theta-\tfrac12 V(t)\theta^2+O(|\theta|^3).
\]
The linear term cancels. The real part is at most \(-c\theta^2\) for sufficiently small angles, uniformly on compact positive \(t\)-intervals. Substitution \(\theta=u/\sqrt n\) and Gaussian integration give (2), since \(W(t)\) is bounded below there.

## 4. Dimension at interior speeds

Fix a realization satisfying the preceding conclusions. All \(2^{D(c)}\) prefixes in cycle \(c\) get the same mass in a finite measure \(\nu_t\):
\[
              \nu_t([\omega]_n)
                    =\lambda(t)^{-n}(t/2)^{D(c)}W_c(t).           \tag{7}
\]
Equation (6) gives consistency. In the two-child case each of the two child cycles gives one lift per prefix. In the one-child case each prefix has two lifts in the same doubled cycle. The mass of the whole space is \(W(t)>0\).

We justify simultaneous use for every real \(t>0\). Almost surely for each \(t\), at \(\nu_t\)-almost every ray,
\[
                     \log W_{c_n}(t)=o(n).
\]
For the small values \(W_{c_n}<e^{-\epsilon n}\), (7) bounds the total mass by \(e^{-\epsilon n}Z_n(t)/\lambda(t)^n\), summably. For the large values on any compact interval \([a,b]\subset(0,\infty)\) the mass is at most
\[
 e^{-\epsilon n}\lambda(a)^{-n}
       \sum_c b^{D(c)}\sup_{a\le r\le b} W_c(r)^2 .
\]
Its expectation is summable when \(\lambda(b)/\lambda(a)<e^{\epsilon/2}\), by the uniform conditional second moment and (4). Use countably many sufficiently short intervals with rational endpoints and countably many positive \(\epsilon\downarrow0\). This proves the simultaneous assertion by summing the masses.

Off the large-value events, the \(\nu_t\)-mass of \(D_n/n\ge x(t)+\delta\) is bounded for any \(s>0\) by
\[
        e^{\epsilon n-sn(x(t)+\delta)}\, Z_n(t e^s)/\lambda(t)^n .
\]
Choose \(s\) small and then \(\epsilon\) small. The bound is summable by (1). Use negative \(s\) for the lower tail. Consequently (7) has exact dimension
\[
                x(t)+\frac{\log\lambda(t)-x(t)\log t}{\log 2}
\]
on the level \(E_{x(t)}\). Here and in (3) dimension refers to the binary prefix metric. This yields the claimed Hausdorff lower bound for each interior \(x\), since \(x(t)\) runs from zero to \(1/2\). Substituting \(t=x(1-x)/(1-2x)^2\) gives (3).

For the upper bound, the number of prefixes with \(|D_n/n-x|\le\delta\) is at most
\[
             Z_n(t)\exp\{n(x\log(2/t)+\delta|\log(2/t)|)\}.
\]
For each starting depth this bounds the upper box dimension of the subset staying in the band thereafter. Take their countable union to bound packing dimension, let \(\delta\) decrease and minimize over \(t\). The minimizer is as above in the interior. Taking \(t\downarrow0\) or \(t\to\infty\) covers the endpoints.

## 5. Existence at the two endpoints

In fact one can always construct a ray with limiting speed \(1/2\) in the cycle tree of any group element that has a node with residual \(e=1\) and \(A\) odd. From such a node square and descend two bits. As in [the maximal-orbit proof](orbit_palindromes.md), one of the grandchild return maps again has both properties. The parity calculation there also follows directly from (2)–(3) of [the section note](haar_sections.md) since the product has odd digit sum and its two sections have opposite digit-sum parities. Continue indefinitely. The cycle at each two-level step doubles in size. The nested inverse limit of these cycles, starting at a fixed node, supports uniform mass on each cycle at each depth, consistent by the equal number of lifts per prefix. This gives dimension \(1/2\) for that subset of \(E_{1/2}\). From any initial triple there is probability at least \(1/4\) of finding such a node within seven levels, by restarting along one fixed list. Independent subtrees at arbitrarily deep generations then give existence almost surely.

For speed zero, fix any rational \(\delta\in(0,1/2)\). By the interior result an unconditional residual element has positive probability, at least \(1/2\) for some deterministic \(K_\delta\), of admitting an infinite list with at most \(\delta j\) doublings for every \(j\ge K_\delta\). The event is measurable by finite branching. Restart along a fixed list to obtain, uniformly in the initial triple, probability at least \(1/2\) of a list with at most \(7+K_\delta+\delta j\) doublings for every \(j\ge0\). From any prefix at level \(n\), pass another \(\lceil\sqrt n\rceil\) levels down its cycle tree. There are at least \(2^{\lfloor\lceil\sqrt n\rceil/2\rfloor}\) independent subtrees conditional on their triples. Each descendant cycle has a representative above that prefix, since each projects onto the earlier cycle. Success of a given continuation from one representative transfers to any other representative by a power of the initial element, preserving all periods. Hence the failure probabilities after a union bound over the \(2^n\) prefixes are summable in \(n\).

It follows almost surely that for every such \(\delta\) and every sufficiently large \(n\), **every** length-\(n\) prefix has a continuation with at most \(\lceil\sqrt n\rceil+7+K_\delta+\delta j\) additional doublings through any further \(j\) levels. Apply this at successive dyadic \(n\), extending to \(2n\). Take a sequence of rational \(\delta\)'s tending to zero sufficiently slowly that the property holds and \(K_\delta\le\sqrt n\) at each application. The extra number of doublings on each such interval is \(o(n)\). Summing over the doubling intervals gives a single infinite ray with \(D_n=o(n)\), proving the endpoint assertion.

[verify_haar.py](verify_haar.py) checks the mean polynomials and the joint renewal law at small depths. All the almost sure results above depend on the section and convergence proofs.
