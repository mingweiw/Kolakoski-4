# Short cycles in a uniformly sampled phase permutation

16 December 2026

Use one Haar element \(g\) of the [generated decoder group](phase_group.md) with an opposite-parity positive alphabet. Let \(M_n\) be its **shortest period** among all lists of \(n\) entering colors, \(m_n=\log_2 M_n\), and \(X_n\) its number of fixed lists. The coupling over \(n\) is by projection from \(g\). Natural logarithms are written \(\log\).

**Theorem.** For every fixed integer \(k\ge0\),
\[
                \boxed{\quad
        \Pr(M_n\le2^k)\sim\tfrac12 n^{-1/2^k}.
                  \quad}                                          \tag{1}
\]
In particular the probability of a fixed list is asymptotic to \(1/(2n)\). Given that one exists, \(X_n/(2n)\) tends in distribution to an exponential variable of mean one.

There are absolute positive constants \(c,C\) such that for \(n\ge3,\ t\ge0\),
\[
    \Pr\{ |m_n-\log_2\log n|>t\}\le C\exp(-c2^t).                    \tag{2}
\]
Consequently \(M_n/\log n\) and its reciprocal are tight and have bounded moments of every fixed order. Almost surely,
\[
                        M_n=(\log n)^{1+o(1)} .                     \tag{3}
\]
In particular there is almost surely no infinite entering-color ray having finite period. This concerns uniformly sampled group elements. A return event for a particular input word does not have this probability law.

## 1. The recursion for the survival probability

Use the [conditional section laws](haar_sections.md). Write \(\kappa=(e,a,b)\) for the root triple and angled brackets for integration over its Haar law. Let \(x,y\) be the two sections and write \(f(x)\) for \(f(K(x))\) when \(f\) is a function of the triple. Define the operators
\[
 \begin{aligned}
 Lf(\kappa)&={\bf1}_{e=0} E_\kappa[f(x)+f(y)],\\
 B(f,g)(\kappa)&={\bf1}_{e=0} E_\kappa[f(x)g(y)],\\
 Tf(\kappa)&={\bf1}_{e=1} E_\kappa f(xy).
 \end{aligned}
\]
The notation \(B(f,g)\) is for the bilinear term only. The alternating coordinate of a group element will be called its alternating sum.

Put \(f_{n,k}(\kappa)=\Pr_\kappa(m_n\le k)\) and \(a_{n,k}=\langle f_{n,k}\rangle\), with the functions zero for \(k<0\) and \(f_{0,k}=1\) for \(k\ge0\). The cycle decomposition by the first bit and conditional independence give
\[
          f_{n+1,k}=Lf_{n,k}-B(f_{n,k},f_{n,k})+Tf_{n,k-1}.       \tag{4}
\]
Indeed at a root swap one uses the product in just one of the two orders. The other gives conjugate return permutations and the same periods.

The essential simplification is **exact** after three levels:
\[
      \langle Lf\rangle=\langle f\rangle,\qquad
      L^3 f=v\langle f\rangle,\qquad v=8{\bf1}_{\mathcal D},\qquad
      Lv=v,\quad \langle v\rangle=1 .                              \tag{5}
\]
Here \(\mathcal D\) is the event of no doubling for the first three bits, given in (5) of the section note. On \(\mathcal D\), the residual permutation for each of the eight depth-three lists has unconditional Haar law. This proves the formula for all bounded \(f\). The first identity uses the two Haar marginals when \(e=0\).

We will need the two constants
\[
                  \langle B(v,v)\rangle=2,\qquad
                  \langle Tv\rangle=1 .                           \tag{6}
\]
For the first, the parent must fix the root, and the two child flips must then both be zero, costing two factors of \(1/2\). The alternating sums of the children are now opposite. The first is uniform and must be even, costing \(1/2\). Given these sums the digit sums of the children are independent uniform even integers in the 2-adic sense. Indeed the pair is Haar on the section subgroup, and its fibers over the two dihedral coordinates are products of cosets of the dihedral kernel. Each child now has probability \(1/2\) to meet its remaining condition \(r\equiv0\bmod2\). Thus the probability is \(1/32\) before multiplying by 64. For the second constant we require the root swap, an even parent digit sum, then an even half of that sum by (3) of the section note. Their joint probability is \(1/8\), multiplied by 8.

## 2. Bounds uniform in the period cutoff

For this section write \(a_n=a_{n,k}\) and \(b_n=a_{n,k-1}\). The sequence \(a_n\) is nonincreasing by projection and \(a_{n+1}\ge a_n/2\) by taking a root-fixing parent and its first child. Moreover
\[
              \|f_{n,k}\|_\infty\le C_0 a_n .                     \tag{7}
\]
To see this for \(n\ge7\), expose the first seven levels of the original binary tree, using a union bound over all \(2^7\) prefixes. Follow each of these fixed lists only up to the [uniform restart](haar_sections.md) in at most seven steps. For an extension of the list to have period at most \(2^k\), the unconditional remaining permutation must have a cycle of length at most \(2^k\) at depth at least \(n-7\). Its conditional probability at restart is at most \(a_{n-7}\). The bound follows with \(C_0=2^{14}\), which works also when \(n<7\). This union bound never conditions on the existence of a successful continuation.

For \(n\ge1\) we have
\[
 \begin{aligned}
    \tfrac14 a_n^2
       &\le\langle B(f_{n,k},f_{n,k})\rangle\le C_0^2 a_n^2,\\
    \tfrac12 b_{n-1}
       &\le \langle T f_{n,k-1}\rangle\le b_{n-1}.
 \end{aligned}                                                     \tag{8}
\]
For the first lower bound retain only \(e=0\) with both child flips zero, of combined probability \(1/4\). Given their opposite alternating sums, the children are independent, as in (6). Their mean success probabilities agree because inversion changes the alternating sum of a root-fixing element to its negative and preserves periods. Jensen bounds the mean product below by the square of the success probability under \(U_0\). This last success probability is at least \(a_{n-1}\) by taking one child. The upper bound uses (7). For the second line, given a root swap, the product \(xy\) fixes its root and each of its sections has marginal law \(U\) by (4) of the section note. Use one child or the union of the two, then the parent probability \(1/2\).

When \(k=0\), (4) and (8) give
\(a_n^2/4\le a_n-a_{n+1}\le C_0^2 a_n^2\). Since \(a_{n+1}\ge a_n/2\), differences of reciprocals give \(a_{n,0}\asymp1/n\). For all \(k\ge0,\ n\ge1\), with constants independent of both indices,
\[
              c_1 n^{-1/2^k}\le a_{n,k}\le C_1 n^{-1/2^k}.          \tag{9}
\]
Indeed for \(k\ge1\), nonincrease and (4), (8) imply \(C_0^2 a_n^2\ge b_{n-1}/2\ge b_n/2\). The lower constants thus remain bounded away from zero by iteration. For the upper bound sum \(a_j^2/4\le a_j-a_{j+1}+b_{j-1}\) over \(\lfloor n/2\rfloor\le j<n\). This gives \(a_n^2\le C(1/n+b_{\lfloor n/2\rfloor-1})\). At \(n\ge8\) the index in \(b\) is at least \(n/4\). Thus the induction on \(k\) closes with any sufficiently large fixed \(C_1\), enlarging it also for \(n<8\).

## 3. The leading constants and the conditional fixed count

For fixed \(k\), iteration of (4) over three steps with (5), (7), (9) gives, uniformly in the initial triple,
\[
                  f_{n,k}=v a_{n,k}+O_k(a_{n,k}^2).                \tag{10}
\]
Indeed each bilinear term is \(O(a_n^2)\) by (7) and comparison at a fixed shift. The swap term is \(O_k(a_n^2)\) by (9), or zero for \(k=0\). In particular \(a_{n-3}-a_n=O_k(a_n^2)\). Substituting (10) and (6) into (4) gives
\[
                 a_n-a_{n+1}=2a_n^2-b_n+O_k(a_n^3).                \tag{11}
\]
At \(k=0\) this makes the successive differences of \(1/a_n\) tend to 2, proving (1) in that case. For \(k\ge1\), suppose \(b_n\sim\tfrac12 n^{-2\alpha}\) where \(\alpha=2^{-k}\). Nonincrease gives \(a_n\ge(1-o(1))\sqrt{b_n/2}\). For the reverse bound choose \(\alpha<\beta<1\), sum (11) on the \(\lfloor n^\beta\rfloor\) steps ending at \(n\) and divide by the number of terms. The telescoping difference contributes \(O(n^{-\alpha-\beta})=o(n^{-2\alpha})\) by (9). The mean of the \(b_j\)'s is asymptotic to \(b_n\), while each \(a_j\ge a_n\). This proves \(a_n\sim\sqrt{b_n/2}\), completing the induction.

For the fixed count let \(f_j(\kappa)=1-E_\kappa z^{X_j}\), \(0\le z<1\), and \(u_j=\langle f_j\rangle\). The same recursion holds with \(k=0\) and initial constant \(u_0=1-z\). Fix \(t>0\), set \(z=e^{-t/(2n)}\), and iterate to time \(n\). By (5) and positivity \(\|f_j\|_\infty\le8u_0\) for every \(j\). Also \(u_j\ge c_t/n\) for \(0\le j\le n\) and large \(n\). Here are details of that bound. The unconditional mean \(E X_j=1\) follows by transitivity. Its second factorial moment satisfies
\[
 E X_{j+1}(X_{j+1}-1)
    =E X_j(X_j-1)+2\langle B(L^j1,L^j1)\rangle
\]
by the same two-child calculation. By (5)–(6) the added term is 4 for \(j\ge3\), so \(E X_j^2=O(j+1)\). Truncating \(X_j\) above \(Kn\) loses at most \(1/2\) of its mean for a fixed large \(K\). On \([0,Kn]\), \(1-z^x\ge x(1-e^{-Kt/2})/(Kn)\) by concavity. This proves the bound.

As in (10), \(f_j=v u_j+O_t(n^{-2})\) for \(3\le j\le n\). Thus \(1/u_{j+1}-1/u_j=2+O_t(1/n)\) there, and the first three differences are \(O_t(1)\). Hence
\[
          u_n\sim \frac{1}{2n}\frac{t}{1+t}.
\]
Dividing by \(\Pr(X_n>0)\) proves convergence of the conditional Laplace transform to \(1/(1+t)\), as asserted.

## 4. The moving cutoff

The lower tail in (2) follows from (9) by taking \(k=\lfloor\log_2\log n-t\rfloor\) whenever this is nonnegative. For the other tail assume \(t\ge10\) and \(k=\lfloor\log_2\log n+t\rfloor<\lceil n/2\rceil\), since otherwise a larger constant or the deterministic upper bound suffices. At depth \(2l\) with \(l=\lfloor t\rfloor-8\), there are at least \(2^l\) cycles, each having cost at most \(l\) in the number of doublings. Condition on the triples in the [cycle construction](haar_sections.md). The descendant processes are independent. In each subtree use a single fixed list to restart within seven levels. At worst this costs seven more doublings. If the remaining depth is shorter, the desired bound is automatic. Otherwise each subtree has probability at least
\[
        a_{n,k-l-7}\ge c_1\exp\{-2^{-(k-l-7)}\log n\}\ge c_1/e
\]
to have a successful descendant. A restart followed by any such descendant supplies a valid cycle, since the period through the initial segment is already accounted for. Thus failure has probability at most \((1-c_1/e)^{2^l}\), proving (2).

Finally apply (2) at \(n_j=\lceil\exp(2^j)\rceil\) with \(t_j=\log_2(C'\log j)\) for sufficiently large \(C'\). Borel–Cantelli gives \(m_{n_j}=j+O(\log\log j)\) almost surely. Monotonicity between these points proves (3). Every infinite ray has period at least its period on every finite level, so (3) excludes all rays of finite period simultaneously.
