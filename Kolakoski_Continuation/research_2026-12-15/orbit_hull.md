# A single subgroup for almost every horizontal component

16 December 2026 · Proposed proof for review

**Hypothesis throughout.** The [length martingale](regularity.md) is regular. Equivalently, the tilted and fair laws of the color histories are mutually absolutely continuous. This is an open hypothesis here.

The [bounded product argument](orbit_products.md) puts each countable selection of the return subgroups into a Haar null group on the nonergodic branch. There is a stronger simultaneous statement. We exhibit **one Borel subgroup** of the closed decoder group \(\Gamma\) containing the return subgroups of **every** row in a common set of full measure. We determine both of its dimensions in the finite-quotient metric.

Denote the binary log order of the level-\(h\) group by \(b_h\) and let \(l_h(y)=\log_2 |H_h(y)|\) for the return subgroup at row \(y\). Use the normalized constant
\[
          \beta=\inf_{h\ge0}2^{-h}(1+E_\rho l_h),\qquad
          \delta=6\beta .
\]
This is the limiting relative log order in mean over heights from the product result. Give two distinct elements of \(\Gamma\) distance \(2^{-b_h}\) if \(h\) is the last level at which their actions agree. In this metric the full group has Hausdorff and packing dimension one, by its equal-mass cylinders.

**Theorem.** The subgroup \(\mathcal A\) defined below contains the two digit generators and all the indicated return subgroups. It is dense, and for \(g\in\Gamma\) it contains \(g\) if and only if it contains both sections of \(g\). Moreover
\[
           \boxed{\quad \dim_H\mathcal A=\delta,\qquad
                        \dim_P\mathcal A=1.\quad}                  \tag{1}
\]
If the horizontal law is ergodic then \(\mathcal A=\Gamma\). If it is nonergodic then \(\delta\le 1/5\) by the [shared-information bound](orbit_share.md). Thus in that case the subgroup has Haar measure zero. The full packing dimension in (1) still holds.

The lower bound for Hausdorff dimension needs some care. The height average for a single \(H(y)\) need not by itself control its **lower** growth rate. We give a construction that fills all large levels.

## 1. Comparing marks

Use text order for group multiplication and right actions on color lists. Write \(I_u y\) for integration along list \(u\), marked at the image of the starting cut. Let \(c_k\) be the finite mark of the depth-\(k\) ergodic sheet from [the product argument](orbit_products.md). Its stabilizer at \(y\) is \(H_k(y)\). Define
\[
 E_{j,k}(g;y)=2^{-j}\#\{u:\ |u|=j,\ 
        c_k(I_u y)\ne g|_u\,c_k(I_{ug}y)\}.                          \tag{2}
\]
Here \(g|_u\) is the section at \(u\), acting on the marks by its projection to depth \(k\).

Use a full-measure set of rows \(Y\) on which the mark identities and comparisons of the product theorem hold. We can take the set closed under all finite integrations and shifts by removing countably many null sets. For \(y,z\) in this set and fixed \(k\),
\[
 \frac1n\sum_{j<n}2^{-j}\#\{u: |u|=j,\ c_k(I_u y)\ne c_k(I_u z)\}
                                                    \longrightarrow0.   \tag{3}
\]
The emphasis is on averaging over **uniform** lists. This uses regularity. Let
\[
    \mathcal A=\left\{g\in\Gamma:
             \frac1n\sum_{j<n}E_{j,k}(g;y)\to0
                       \ \text{for every fixed } k\right\}.
\]
By (3) this is independent of \(y\in Y\), because \(u\mapsto ug\) is a permutation. It is Borel by finite-level measurability. The errors are unchanged by inversion and subadditive under products by the section rule. Thus it is a subgroup. Splitting off the first bit in (2) compares sections on possibly different input and output rows. By (3) these rows can both be replaced by \(y\) in Cesàro mean, giving the assertion about the two sections.

Every \(H(y)\) preserves all its marks by the section transport identity, hence belongs as a subgroup to \(\mathcal A\). For a generator \(g_a\) take a row starting at \(a\) and transport the marks to the row shifted once. Equation (3) proves membership. This also gives density. On the ergodic branch \(H(y)=\Gamma\) by the full subgroup conclusion of the product theorem.

## 2. An upper bound by covers

Fix \(y\in Y\), \(k\ge1\), \(\epsilon>0\). For every \(g\in\mathcal A\) the following hold simultaneously at a set of \(j\)'s of density one by (2) and the vertical averaging result for orders,
\[
 E_{j,k}(g;y)\le\epsilon,\qquad
              2^{-j}\sum_{|u|=j} l_k(I_u y)\le E_\rho l_k+\epsilon .
\]
At each \(j\) the admissible actions at height \(j+k\) are covered by at most
\[
                   2^{\,b_j+2^j(1+E_\rho l_k+\epsilon+\epsilon b_k)}
\]
cylinders at that height. Specify the first \(j\) bits of the action, a mask of the exceptional inputs, and the \(k\)-level sections. At a good input the section is confined to a coset of size \(2^{l_k(I_u y)}\). At a bad one allow all \(2^{b_k}\) possibilities.

Since \(b_n/2^n\to1/6\), the sum over \(j\) of the \(s\)-costs of these covers is finite for
\[
              s>6\cdot2^{-k}(1/6+1+E_\rho l_k+\epsilon+\epsilon b_k).
\]
Every element needs to appear infinitely often, so this bounds Hausdorff dimension. Let \(\epsilon\) decrease to zero and then \(k\) grow. The sequence \(2^{-k}(1+E_\rho l_k)\) decreases to \(\beta\) by the product proof. This gives the upper bound in (1).

## 3. Two tools for making compatible extensions

We will change future sections independently at many prescribed heights. First we describe exactly what we keep fixed to preserve all earlier constraints.

**A sparse lift.** Use the coordinates \(\pi(g)=(e(g),A(g),B(g))\) of the [section theorem](phase_group.md), with the multiplication rule of that theorem. Write \(C=\ker\pi\), a closed normal subgroup. For every possible coordinate triple there is a representative for which, at depth \(r\ge1\), the fraction of nonidentity sections is at most
\[
                          (3/4)^{\lfloor(r-1)/2\rfloor}.            \tag{4}
\]

Indeed the allowable triples have arbitrary flip and \(A\equiv B\bmod2\). Given a triple, prescribe child digit sums \(a_0=(3A-B)/2,\ a_1=(3A+B)/2\). Their flips both equal \(e'=A\bmod2\). Take
\[
                    B_0=3a_0,\qquad B_1=3e'-3a_0 .
\]
These have the required parities, sum to \(3e'\), and permit the specified parent. Iterate. Compatibility at every finite level gives the action by compactness, or by the inverse-limit part of the section theorem. A child 0 has \(B_0=3a_0\), so the next child 0 has both sums zero. One further step gives the identity thereafter. Thus any two adjacent zeros among the first \(r-1\) bits kill the section. Testing just disjoint pairs proves (4).

One can first prescribe a compatible action through depth \(m\) and then use this procedure for every section there, keeping its triple from a lift. This leaves the depth-\(m\) action and the root triple unchanged. Bound (4) then holds at depth \(m+r\). More generally, changing the sections at any one level while keeping each of their triples fixed preserves all preceding constraints, by applying the section theorem back up the tree.

**Loss for a prescribed triple.** For any closed subgroup \(H\), the binary log of the size of the depth-\(j\) image of \(H\cap C\) is at least
\[
                     \log_2|H_j|-(2j+1).                          \tag{5}
\]
To prove this, the image of \(\pi\) on \(H\cap\ker e\) is a closed additive subgroup of \(\mathbb Z_2^2\), generated over \(\mathbb Z_2\) by at most two elements. For example choose a generator of its first projection, lift it and then take a generator of the remaining vertical subgroup, omitting zero projections. Every automorphism of the depth-\(j\) binary tree has order dividing \(2^j\) by induction, squaring to fix the root. Thus the coordinate image of the depth-\(j\) kernel in \(H\) contains \(2^j\) times that additive subgroup. Allowing also the flip gives index at most \(2^{2j+1}\) in \(\pi(H)\). The quotient is exactly \(H_j/(H\cap C)_j\), proving (5).

## 4. Finding the levels for a change of sections

The actual cuts of very deep tiles are exceptional points. We will choose a better mark inside each tile and include the motion to that mark in the group action. This avoids claiming that uniform color lists produce the stationary row law at a cut.

Fix a reference \(z_*\in Y\). For \(K,N\ge1\) and a row \(z\), let \(d_j(z)\) be the uniform fraction of lists \(i\) of length \(j\) for which \(c_k(I_i z)\ne c_k(I_i z_*)\) for some \(1\le k\le K\). Set
\[
 D_{K,N}(z)=\sup_{n\ge N}\frac1n\sum_{j<n} d_j(z),\qquad
 F_{K,L,N}(z)=D_{K,N}(z)+2^{-L}\sum_{|a|=L}D_{K,N}(I_a z).
\]
For fixed \(K,L\) these functions are bounded, and \(F_{K,L,N}\to0\) almost surely as \(N\to\infty\), by (3). The law \(\widehat\rho(dz)=(z_0/q)\rho(dz)\), \(q=3/2\), is equivalent to \(\rho\).

We can choose one \(y\in Y\) with the following property. At depth \(t\) let \(z_u=T^{m_u}I_u y\) for \(|u|=t\), where the mark \(m_u\) ranges over the whole expansion of the original digit. For each fixed \(F=F_{K,L,N}\) the optimal averages satisfy
\[
 \limsup_{n\to\infty}\frac1n\sum_{t<n}
         2^{-t}\sum_{|u|=t}\min_{m_u} F(T^{m_u}I_u y)
                           \le \int F\,d\widehat\rho .              \tag{6}
\]
The same bound applies to averages over the intervals \([2^i,3\cdot2^{i-1})\) as \(i\to\infty\).

For the proof use the stationary [two-sided trits](tilted_path.md#a-representation-by-trits). For almost every initial row \(y\), along almost every forward sequence the time averages of \(F\) evaluated at the successive moving marks converge to its integral, simultaneously for these countably many \(F\). This is the ergodic theorem followed by Fubini. It implies the same convergence on the displayed intervals by subtraction. Given the initial row, the law of the color list is the tilted law \(Q_{y_0}\). Change the law of the whole forward sequence by the Radon–Nikodym derivative of the uniform list law with respect to \(Q_{y_0}\), evaluated at that list. This is possible by regularity. The time average conclusions survive the change, and the lists are now uniform. Each moving mark is an allowed choice of \(m_u\). Take expectations of the averages by bounded convergence, and minimize separately at each vertex. This proves (6) and its interval version.

We now fix parameters for each positive integer \(s\), to be used on a sufficiently late block of levels. Set \(K=s\), \(m=s\), \(\epsilon=1/s\). Choose \(L>m\) so that (4) at \(r=L-m\) is at most \(\epsilon\). Choose \(N\) so large that both \(\int F_{K,L,N}\,d\widehat\rho\) and \(\int F_{K,L,N}\,d\rho\) are less than \(\epsilon/4\). Then for all sufficiently large \(i\), in the interval \([2^i,3\cdot2^{i-1})\) we can choose \(t=t_i\) and \(m_u\) with
\[
                2^{-t}\sum_{|u|=t} F_{K,L,N}(z_u)\le\epsilon .      \tag{7}
\]
Choose also auxiliary rows \(w_u\in Y\), one for each \(u\), satisfying
\[
 \begin{aligned}
  2^{-t}\sum_{|u|=t} F_{K,L,N}(w_u)&\le\epsilon,\\
  2^{-t}\sum_{|u|=t}2^{-j} l_j(w_u)&\ge
                      \beta-2^{-j}-\epsilon,\qquad 1\le j\le 8t .
 \end{aligned}                                                     \tag{8}
\]
Independent samples from \(\rho\) work with positive probability. Indeed the first inequality follows with probability greater than \(3/4\) by Markov, and the second follows with probability tending to one by the definition of \(\beta\), boundedness of the normalized orders, Chebyshev and a union bound over \(8t\) tests.

Take \(s=s(i)\to\infty\) sufficiently slowly that all these choices exist and \(K+L+N\le\epsilon\, 2^i\). This is just diagonalization over fixed integer parameters. We have one list of heights \(t_i\) with these data. The even indices and odd indices will each give a separate construction.

## 5. A block with arbitrary boundary constraints

Use just one parity of \(i\) for now. Suppose the action is given through depth \(t=t_i\), and that the triples at each vertex of this depth are specified compatibly. One may start with the identity. Write \(v\) for the image of \(u\) at this level. The next prescribed change is at \(t'=t_{i+2}\), so \(t'>t\), \(t'\le 8t\) and \(t'-t\) is comparable to \(t\).

Write \(d_u\in\Gamma\) for the decoder word taking the cut of \(I_u y\) to the chosen mark of \(z_u\). This word reads the intervening \(m_u\) digits. The notation \(d_u\) here is for a group element, distinct from the numerical fractions \(d_j(z)\) in Section 4. Use as section at \(u\)
\[
                         s_u=d_u\, h_u\, r_u\, d_v^{-1}.             \tag{9}
\]

* Choose \(h_u\) with Haar law in \(H(w_u)\cap C\).
* The required triple of \(r_u\) is uniquely determined, since \(\pi(h_u)\) is trivial. Choose the action of \(r_u\) at depth \(m\) uniformly among all actions admitting that triple. Extend it by the sparse procedure of Section 3. Thus outside a fraction \(\epsilon\) of the lists of length \(L\) its sections there are identity.

Make both choices independently across all vertices and independently of each other, conditional on the incoming data. Arbitrary fixed lifts can be used whenever needed. At each step there are only finitely many distinct finite outcomes if one retains just the projection of \(h_u\) required for the block. For clarity, one can sample the full compact-group elements and choose lifts measurably. A measurable choice of lift follows by taking successively the first possible finite action in fixed orders, since the projections of the compatible compact sets are compact.

Keep the actions down to depth \(t'\) and their actual triples at that depth. Repeat, so later changes leave all earlier actions fixed. All the finite actions are compatible in \(\Gamma\).

**The mark estimate.** For \(0\le j<t'-t-K\), the action through depth \(t+j+K\) will no longer change. For the extensions made here and \(k\le K\), the average errors (2) at levels \(t+j\) have the following bound for every initial portion of length \(n\le t'-t-K\),
\[
           \sum_{0\le j<n} E_{t+j,k}(g;y)
                        \ \le\ 5\epsilon n + 4N+L .               \tag{10}
\]
Indeed, transporting the marks from the input and output cuts to the selected positions by \(d_u,d_v\) changes the uniform list in the section by a permutation. Formula (2) becomes the comparison
\[
      c_k(I_a z_u)
           \ \stackrel{?}{=}\ (h_u r_u)|_a\,
                                 c_k(I_{a h_u r_u} z_v),
                    \qquad |a|=j .
\]
This follows by applying the digit transport identity to each intervening word and using \(s_ud_v=d_u h_u r_u\). Compare first \(z_u\) to \(w_u\) at \(a\) using the reference \(z_*\). This costs at most \(d_j(z_u)+d_j(w_u)\). The transport from \(a\) to \(a h_u\) for \(w_u\) is exact since \(h_u\in H(w_u)\).

Discard \(j<L\) at total cost \(L\). For \(j\ge L\) write \(a h_u=b c\) with \(|b|=L\). Except on a fraction \(\epsilon\) of inputs, \(r_u|_b\) is identity, so \(a h_u r_u=(b r_u)c\) and the remaining comparison is between \(I_b w_u\) and \(I_{b r_u}z_v\) at the same suffix \(c\). Use the reference again at depth \(j-L\). For uniform \(a\) both \(b\) and \(b r_u\) are uniform at depth \(L\), with uniform suffix. The output vertices \(v\) are themselves a permutation of the \(u\)'s. Summing uses exactly the two terms of \(F\) in (7)–(8). A partial sum of length \(p\) is at most \(p D_{K,N}+N\) for each of the four comparisons. This proves (10), even allowing the stated extra slack.

At most \(K\) final levels are untreated per block. Since the block starting heights grow geometrically, \(K+L+N=o(t)\) and \(\epsilon\to0\), (10) gives membership in \(\mathcal A\) for every outcome. For any fixed \(k\), omit the finitely many blocks with \(K<k\), sum (10) over completed blocks and use the initial-portion estimate in the last one. The sum of the \(o(t)\) terms up to any height \(h\) is \(o(h)\).

## 6. Sizes of cylinders

Let \(\mu_0,\mu_1\) denote the two probability measures obtained using even and odd indices \(i\), respectively. For a given block and \(1\le j\le t'-t\), the largest mass of a cylinder through depth \(t+j\) under the corresponding law is at most
\[
  2^{-\sum_{|u|=t}(l_j(w_u)-2j-1)}
          \ \le\ 2^{-2^{t+j}(\beta-\epsilon-(2j+2)2^{-j})}.         \tag{11}
\]
Condition on the incoming state and the choices of \(r_u\). The remaining actions of \(h_u\) are independent uniform subgroup projections. Each specified section of (9) requires one particular such action through \(j\). Use (5) and then (8). A cylinder incompatible with the incoming state has conditional mass zero. This proves (11) also after averaging over that state.

Take the law \(\nu\) of the product of two independent draws from \(\mu_0,\mu_1\). It is carried by \(\mathcal A\). At every finite height its largest cylinder probability is at most the smaller of the two individual maxima, by conditioning on one factor or the other. For \(t_i\le h<t_{i+1}\) take the construction with block beginning at \(t_{i-1}\), so \(j=h-t_{i-1}\to\infty\). Thus by (11),
\[
             \max_{B\ {\rm at\ height}\ h}\nu(B)
                         \le 2^{-2^h(\beta-o(1))}.
\]
Any set of nonzero diameter \(2^{-b_h}\) is contained in a cylinder at height \(h\). The mass distribution bound now gives Hausdorff dimension at least \(6\beta=\delta\), trivial also when \(\beta=0\).

For packing dimension use height \(h=t_i+m\) at each block start. Condition this time on the \(h_u\) and exploit the independent choices of \(r_u\). For each prescribed triple the attainable actions at height \(m\) form one coset of \(C_m\), where here \(C_m\) denotes the image of \(C=\ker\pi\). By (5) applied to \(\Gamma\) the log size is at least \(b_m-2m-1\). Hence at these heights the largest cylinder probability of \(\nu\) is at most
\[
                       2^{-2^{t_i}(b_m-2m-1)}
                              = 2^{-(1-o(1))b_h}.
\]
Every subset of positive outer \(\nu\)-measure therefore has upper box dimension one, by covering at just these levels. In any countable cover of \(\mathcal A\) one member has positive outer measure. The countable-cover characterization of packing dimension gives the lower bound one, completing (1).

The [finite check](verify_sparse_lifts.py) tests the lift against the literal positive-word group at small depths and enumerates its nonidentity sections. The infinite measure and dimension arguments are independent of the computations.
