# How many position paths remain after fixing every color?

16 December 2026 · Proposed proof for review

Start with a digit, then prescribe all the entering colors in successive alternating run integrations. Write \(z=(a,c_1,c_2,\ldots)\) for this history and \(L_n(z)\) for the length after \(n\) integrations. The **position tree** has one root. A digit 1 has one child, a digit 2 two children, labeled by the three trits \(0,1,2\) in that order. Write \(E_z\) for its boundary, the set of infinite trit sequences with that history. It is a subset of the ternary sequence space with distance \(3^{-j}\) for a longest common prefix of \(j\) trits.

This is the converse of the [tree of color choices](tree_dimension.md). Here the color list is fixed and the choices are positions. In particular an initial block of \(n\) trits compatible with \(z\) picks one of exactly \(L_n(z)\) sites. The length \(L_n\) needs only the first \(n\) bits of \(z\), leaving the last orientation hidden.

Let \(P\) be the fair product law on the seed and all the colors, \(q=3/2\) and \(u\) the [almost sure log growth rate under \(P\)](fair_speed.md). Let \(Q\) be the image of independent uniform trits under the history map, so its density relative to \(P\) on the first \(n\) bits is \(L_n/q^n\). Its log speed is \(\chi=\log q+J\).

## Results

1. Almost surely for **fair colors**, with either seed,
   \[
       \dim_{\rm H} E_z=\dim_{\rm P} E_z
            =\dim_{\rm B} E_z=u/\log3 .
   \]
   The symbols denote Hausdorff, packing and box dimensions. Under \(Q\) all three equal \(\chi/\log3\).
2. There is a criterion for **positive measure in the critical dimension** under fair colors. Put \(s=u/\log3\) and
   \[
                C=\sup_{n,z} L_n(z)/q^n .
   \]
   With the Hausdorff cost \((\operatorname{diam} U)^s\), for \(P\)-almost every \(z\),
   \[
     \boxed{\quad
       {\cal H}^{s}(E_z)=
         \begin{cases}
            0,& C=\infty,\\[2pt]
            C^{-1}\displaystyle\lim_n L_n(z)/q^n>0,& C<\infty .
         \end{cases} \quad}                                        \tag{1}
   \]
   In the second case \(u=\chi=\log q\). In particular the critical measure is always finite. Positivity on even a positive-probability set would imply a uniform upper bound over **every** history, including exceptional ones. Whether \(C\) is finite is open here.
3. At a smaller dimension, the lower tail of the cost of arbitrary covers has the **same exponential rate in log cost** as the lower tail from single-generation covers. The precise version in §4 includes divergence of the critical inverse moment.

In (1) the possible inequality \(u<\log q\) cannot give positive measure at its own critical dimension. We prove this using a recursive minimum over cuts and a comparison between its finite and infinite values.

## 1. Cut costs and independent blocks

For \(\lambda>1\) let \(D_\lambda(z)\) be the infimum of
\(\sum_{v\in\pi}\lambda^{-|v|}\) over finite cuts \(\pi\). A cut is a collection of nodes meeting each infinite path exactly once. It can include the root. Write \(D_{\lambda,n}\) when nodes deeper than \(n\) are forbidden. The values decrease to \(D_\lambda\).

For \(s=\log\lambda/\log3\), \(D_\lambda\) is precisely the \(s\)-dimensional Hausdorff content. Each node covers a cylinder of diameter at most \(3^{-|v|}\). Conversely a nonsingleton subset of the boundary lies in the cylinder of its common prefix with that same diameter allowance. Singletons in a countable cover can be replaced by cylinders of arbitrarily small total cost. Compactness gives a finite subcover, then delete redundant nodes. This argument also identifies the cost restricted to nodes at depths at least \(m\) with the Hausdorff cost at scale \(3^{-m}\). It allows unary stretches in the tree.

Use the unnormalized child sum \(A=qT\) of [the one-path argument](one_path.md). In detail, for \(z=(a,c,\phi)\) and \(g_c\) the update of the remaining phases on reading \(c\),
\[
       Af(z)=f(c,\phi)+{\bf1}_{a=2}f(c,g_c\phi),\qquad
       E_P Af=q E_P f,\qquad A^n1=L_n .
\]
These formulas hold for nonnegative functions by monotone convergence. The history at a given descendant is its digit and the later colors corrected for all preceding letters. Write \({\cal F}_n\) for the first \(n\) bits of \(z\). Conditionally on \({\cal F}_n\), **each** of the \(L_n\) descendant histories has law \(P\). The next bit makes the descendant digit fair, and the remaining fresh colors are permuted by reading the preceding letters. There need be no independence between positions. In particular
\[
              E_P[A^n f/L_n\mid{\cal F}_n]=E_P f.                  \tag{2}
\]

To see directly why there are enough paths under \(P\), group the levels into blocks of lengths \(1,2,3,\ldots\). Given a history, from each chosen node select a uniform descendant at the next block end. This defines a probability \(\nu_z\) on \(E_z\). In the joint experiment of history and path, the successive numbers of available descendants are independent with the laws of \(L_1,L_2,L_3,\ldots\) under \(P\), by (2). Indeed a choice uses no bits beyond the block, and the selected position is independent of the unused bits conditional on the exposed history and preceding choices.

At depth \(n=j(j+1)/2\) the negative log cylinder mass is the sum of the \(j\) log counts. Their expectations divided by their respective block lengths tend to \(u\) by bounded convergence. Each summand lies in \([0,i\log2]\) at block \(i\). Hoeffding's inequality at deviation \(\epsilon n\) gives a summable \(2e^{-c_\epsilon j}\). Thus the negative log mass divided by \(n\) tends to \(u\), also between block ends by monotonicity. By disintegration this holds \(\nu_z\)-almost surely for \(P\)-almost every history. It proves the Hausdorff lower bound by restriction to a positive-mass set on which all sufficiently deep cylinders have mass at most \(e^{-n(u-\epsilon)}\).

The number of depth-\(n\) cylinders is \(L_n\). Every one extends infinitely, and a set of diameter at most \(3^{-n}\) cannot meet two of them. The fair speed gives the matching box bound. Under \(Q\) use the [exact-dimensional posterior](ray_offsets.md) for the lower bound and the [tilted speed](tilted_path.md) for the upper one. In both cases the packing dimension lies between the two bounds.

## 2. A lower-tail estimate for an infinite cut

Suppress \(\lambda\) in \(D,D_n\). The root alternative gives
\[
     D_0=1,\qquad D_{n+1}=\min(1,AD_n/\lambda),\qquad
                      D=\min(1,AD/\lambda).                         \tag{3}
\]
The event \(D>0\) contains its inverse image under deletion of the first bit, by taking the first child. The two events have the same probability under \(P\). By shift ergodicity the probability is zero or one.

**Lemma.** If \(D>0\) almost surely then \(E_P D^{-\eta}<\infty\) for some \(\eta>0\).

At depth \(n\) distribute mass \(D_n\) on its \(L_n\) nodes so that the total on the descendants of any node at depth \(i\le n\) is at most \(\lambda^{-i}\). One can construct such a distribution by (3), adding the optimal child distributions with factor \(\lambda^{-1}\) and scaling down if their total exceeds 1. Fix this rule so that the distribution is \({\cal F}_n\)-measurable. Denote its normalized weights by \(w_i\) and the node histories by \(z_i\). Then
\[
                      D(z)\ \ge\ D_n(z)\sum_i w_i D(z_i).            \tag{4}
\]
Indeed on each node attach an optimal distribution to any further finite depth \(k\), with total \(D_k(z_i)\) times the mass assigned to that node. All earlier bounds are preserved by reduction, and the later bounds follow from the original depth-\(n\) cap. Any admissible mass is bounded above by the cost of every cut to the same depth, by summing over its nodes. Let \(k\) tend to infinity.

Take \(b\in(0,1/2)\) with \(P(D<2b)<1/4\). By (2) and Markov, conditionally on \({\cal F}_n\) the chance that the average in (4) is below \(b\) is at most \(1/2\). The estimate also holds at a finite stopping time by splitting according to that time. Since \(D_1\ge1/\lambda\), (3) gives \(D_{n+1}\ge D_n/\lambda\) inductively. At the first \(n\) with \(D_n<x\), for \(0<x<1\), we have \(D_n\ge x/\lambda\). Such an \(n\) exists exactly on \(D<x\). Hence
\[
                      P(D<bx/\lambda)\le \tfrac12 P(D<x).
\]
Iteration proves the lemma, for example for \((\lambda/b)^\eta<2\).

## 3. Rigidity at the critical dimension

Take \(\lambda=e^u\). If \(D=0\) almost surely, then almost surely it vanishes in every descendant too by (2). The cost with the minimum allowed depth \(m\) is \(\lambda^{-m}A^m D\), by cutting separately below each node of that generation. Thus the Hausdorff measure is zero.

Suppose instead \(D>0\) almost surely. Put
\[
                Z_n=\lambda^{-n}A^n D,\qquad B=AD/\lambda-D .
\]
The \(Z_n\) increase from \(D\), and \(0\le B\le2/\lambda\). We have
\[
                E_P\log Z_n\le E_P\log L_n-nu\le0 .
\]
The last inequality follows from superadditivity of \(E_P\log L_n\) in the [fair speed proof](fair_speed.md), or by applying Jensen to (2) with \(f=L_k\). By the lemma \(E_P|\log D|<\infty\), so monotone convergence applied to \(\log Z_n-\log D\) proves that \(Z_n\) has a finite limit almost surely.

In particular
\[
      0\le \frac{A^n B}{L_n}
          =\frac{Z_{n+1}-Z_n}{L_n/\lambda^n}
          \le\frac{Z_{n+1}-Z_n}{D}
          \ \longrightarrow\ 0 .
\]
The left expression is bounded and has expectation \(E_P B\) at **every** \(n\) by (2). Thus \(B=0\) almost surely. Integration yields \(\lambda=q\). We have also proved that the content equals the measure, since \(Z_n=D\).

Now (2) gives \(E_P[D\mid{\cal F}_n]=E_P D\cdot L_n/q^n\). Since \(D\le1\), all histories satisfy \(L_n/q^n\le1/E_P D\). Indeed a violation at any finite depth would have positive probability. This proves the necessity of finite \(C\).

Conversely if \(C<\infty\), the mean-one length martingale \(M_n=L_n/q^n\) converges in \(L^1\) to \(M\), of mean one and bounded by \(C\). It satisfies \(AM=qM\), since \(AM_n=qM_{n+1}\) and \(A\) is bounded on \(L^1\). Positivity has probability one by the same shift argument as for (3). Thus \(u=\log q\), and \(\chi=\log q\) by boundedness of \(M_n\) and the tilted speed theorem. At this \(\lambda\), \(M/C\le D\) by induction in (3) from \(M/C\le1\). The upper bound \(C\le1/E_P D\) just proved gives equality of the integrals. This proves (1).

## 4. A sharp inverse moment threshold for arbitrary cuts

Here start with **seed 2**, with all colors fair. Put \(r_-=\lim_n(\min_z L_n(2,z))^{1/n}\) and \(\Psi(t)=\lim_n n^{-1}\log E L_n(2,z)^t\) using just the colors as the argument after 2. Suppose
\[
      r_-<\lambda<e^u,\qquad \Psi(-\theta)+\theta\log\lambda=0,
                         \qquad\theta>0 .
\]
This range could be empty. The [single-generation lower-deviation result](tree_dimension.md#an-all-height-lower-deviation-probability) gives uniqueness of \(\theta\). With \(D=D_\lambda\), for every \(0<p<\theta\) there are positive constants with
\[
       c e^{-\theta y}\le P(-\log D\ge y\mid a=2)
                     \le C_p e^{-py},\qquad y\ge0 .                 \tag{5}
\]
In particular \(E[D^{-p}\mid a=2]\) is finite exactly for \(0<p<\theta\). The lower bound is immediate from \(D\le\inf_n L_n/\lambda^n\) and the cited result. The upper bound requires handling different stop depths on different branches.

Take \(k\ge3\) so large that
\[
                   5^p\lambda^{kp} E L_k(2,z)^{-p}<1 ,
\]
possible by the strict pressure inequality. Construct a probability on paths by taking blocks of \(k\) levels and at each block end choosing uniformly from the **sites carrying 2**. The available number \(N\) is at least \(L_k/5\), since the length is at least three and there is no triple of 1's. This choice reveals the orientation at that end. The selected digit is 2, and the remaining entering colors are still independent fair bits because the update through earlier letters permutes the fresh colors. Thus the successive \(N_i\) are independent with the same distribution in the joint experiment.

Write \(\mu_z\) for the path law and \(V(t)=\sup_n \lambda^n\mu_z([t]_n)\). Then
\[
 E_{z,t} V(t)^p
        \le\lambda^{kp}\sum_{j\ge0}
                 \big(\lambda^{kp} E N^{-p}\big)^j<\infty .
\]
Here a partial block costs at most \(\lambda^k\) relative to the preceding block endpoint. For any cut, integrate \(1/V\) on the cylinders it selects. Its integral on a depth-\(n\) cylinder is at most \(\lambda^{-n}\), so \(D\ge\int V^{-1}\,d\mu_z\). Jensen gives the required inverse moment and Markov gives (5).

For \(\lambda<r_-\), the same argument with \(L_k/5\ge\lambda^k\) uniformly shows \(D\ge\lambda^{-k}\) on **every** seed-2 tree. A free initial seed can stay unary for an arbitrarily long time, which is why the seed restriction matters in this section.

## 5. Extremal local scales

On either random history law the Assouad dimension of \(E_z\) is \(\log r_+/\log3\), where \(r_+=\lim_n(\max_z L_n(2,z))^{1/n}\). Its lower Assouad dimension is zero. Indeed the number of subcylinders \(n\) levels down from any node is bounded by that seed-2 maximum, by the prefix property. Conversely along the path always taking the first child the successive histories are the ordinary shifts of \(z\). Every prescribed finite history appears there infinitely often almost surely, since each conditional bit has probability at least \(1/3\) under either law. For \(Q\) this follows by the one-step density multiplier in [the length martingale](regularity.md). Thus the maximum is attained locally for every \(n\), and a run of \(n\) initial 1's gives local count one. Covering by balls in the ternary metric is exactly this cylinder count up to rounding the two scales.

[The finite verification](verify_trit_fibres.py) compares exhaustive cuts, a recursive minimum, explicit path flows and the future-history identity. These are tests of the finite steps. The critical measure statement is an argument about infinite trees.

[The trit variational principle](trit_pressure.md) also realizes precise position dimensions at exposed speeds above \(\chi\) and at the maximum speed. [The spectrum of all position paths](trit_spectrum.md) treats the interval between the two sampling laws.
