# From two digits to whole windows in the smooth language

17 December 2026 · Proposed proof for review

Use [the three word samples](bulk_changes.md). On all smooth words, each nonempty word of length \(n\) receives weight \(n^{-s-2}\), normalized to a probability. Write \(c_s\) for the probability of unequal neighbors at a uniform site, \(q=3/2\), and
\[
                 \epsilon_s=\left|q c_s-1\right|+1/Z_B .
\]
Here \(Z_B\) sums \(n^{-s}\) over nonempty strong words. The parameter \(s\) tends to the critical exponent \(d\) from above. All laws of windows use cyclic reading.

**Theorem.** Along any sequence where \(\epsilon_s\to0\), let \(k=k(s)\) be positive integers with
\[
                       \sqrt{\epsilon_s}\log k\longrightarrow0 .
\]
Then the following four distributions of \(k\) digits all approach the [canonical distribution](circular.md) \(\rho_k\) in total variation.

1. A uniform site of the full smooth sample.
2. The first site of that sample.
3. A uniform site of the right-special sample of weights \(n^{-s-1}\).
4. The first site of the right-special sample.

By [the preceding proof](bulk_changes.md), the assumption already forces \(d=d_0=\log_q2\). Our conclusion includes every fixed \(k\). The equality \(c_s\to2/3\) remains a hypothesis.

## 1. The boundary distribution of the right-special tree

Let \(p\) be the probability on nonempty right-special words. Write \(T\) for the linear map on measures sending mass at \(v\) equally in amounts **one third of the input mass** to each child in §2 of the change test. The number of children is \(2v_0\), where \(v_0\) is the first digit. On measures symmetric under exchange of digits, total mass is preserved. On symmetric signed measures the map is a contraction in total absolute mass, since \(|\sigma|\) has the same symmetry and \(|T\sigma|\le T|\sigma|\). The image always has the symmetry.

Write \(v\) of length \(n\), and \(m(v)=q(1+x(v))\) for its digit mean. For a child \(y\),
\[
               p(y)=p(v)\big(m(v)+O(1/n)\big)^{-s-1}.
\]
The finitely many words left over have total mass \(O(1/Z_B)\). Since \(q^{-d_0-1}=1/3\), this gives
\[
\begin{aligned}
 \|p-Tp\|_1
       &\le C\big(E_R|x|+(s-d_0)+1/Z_B\big)
        \le C'\sqrt{\epsilon_s},\\
 \|p-T^hp\|_1&\le C'h\sqrt{\epsilon_s}.                             \tag{1}
\end{aligned}
\]
In fact \(E_R x^2=O(\epsilon_s)\) by (6) of the change test. By its proof the square of \(1-2q^{-s}\) is also \(O(\epsilon_s)\), using \(E_B J_s\ge (E_B(H_s-1))^2/8\) and (4). Thus \(s-d_0=O(\sqrt{\epsilon_s})\). The second bound in (1) follows by telescoping.

## 2. Why a first site becomes a uniform marked site

Fix a nonempty parent \(v\). In successive integrations keep the colors at the literal image of its first digit as reference bits. They need not be the first colors used when left guards have already been added. At each step the difference is a flip by the parity of the number of preceding letters. Thus specifying these bits is equivalent to specifying the actual entering colors, one stage at a time.

With these reference colors fixed, all valid left ends of the descendants fill the **shifted tile** of the original first digit exactly once. Here are details. Take a smooth extension of the original row, and write \(S\) at each step for the cumulative sum from the reference cut in the current row, with negative coordinates to its left. The color at that cut is fixed. At a possible start \(a\) the left choices are
\[
                        [S(a)-1,S(a+1)-1)
\]
on the integers. A first digit 1 has only the compulsory guard. A first digit 2 allows the guard or no guard. Intervals from consecutive \(a\)'s are consecutive and disjoint. Their union after \(h\) steps is the shifted tile obtained by iterating the endpoint rule \(P(a)=S(a)-1\) on the initial interval \([0,1)\). Each right endpoint comes from adding a guard, so it always extends at least to the shifted image of the old right endpoint. Every selected start can therefore read through the end of its shifted tile.

Each of the \(h\)-step descendants receives mass \(p(v)3^{-h}\). Sum over \(v\) with prescribed first digit. Its total initial mass is \(1/2\). For each fixed list of reference colors and each offset in that shifted tile we have mass \(1/(2\cdot3^h)\). Changing from the reference colors to the colors entering the shifted tile is again a triangular sequence of flips determined by earlier rows. In particular we have the uniform slot law of the [shifted construction](single_count.md).

This is also the slot law for the canonical measure. Indeed each slot determines the shortest prefix whose \(h\)-fold trimmed derivative is a singleton. Every such prefix occurs at a slot by smooth extendability and the shifted endpoint construction. There are \(2\cdot3^h\) slots and exactly that many prefixes, each of [canonical probability](sequential.md) \(1/(2\cdot3^h)\). Alternatively one may compare the two laws by matching the stopped prefixes directly.

The first \(k\) digits are fixed by that slot unless fewer than \(k\) letters remain in the tile. There are at most \(k-1\) such offsets per type. Thus the first-window law \(\pi\) under \(p\) satisfies
\[
             \|\pi-\rho_k\|_{\rm TV}
                      \le C h\sqrt{\epsilon_s}+(k-1)q^{-h}.         \tag{2}
\]

## 3. Allowing the tested length to grow

For any of the three word distributions let \(N\) be the word length. We claim, at \(d=d_0\),
\[
 \Pr(N\le M)=O((s-d_0)\log(2M)),\qquad M\ge1 .                     \tag{3}
\]
For the strong distribution with shift four in the weights, [the overlap bound](dirichlet_windows.md) shows that the probability of depth below \(l\) is at most \(1-q^{-l(s-d_0)}\). Each padded step applied to length \(m\) gives length at least \((4m-2)/3+2\), since a whole triple of positions contributes at least four. Hence length at most \(M\) implies depth below \(C\log(2M)\). Removing the shift costs \(O(1/Z_B)=O(s-d_0)\), the latter by the root estimate in the [strong change test](dirichlet.md). This proves (3) for the strong law.

For the other two distributions, cumulate the two differences of cardinalities. The unnormalized short mass for right special is at most
\[
        O(1)+\sum_{m<M}|\mathcal B_m|\sum_{n>m}n^{-s-1},
\]
with \(m\) positive. For all smooth words replace the inner sum by \(\sum_{n>m}(n-m)n^{-s-2}\). Both sums are \(O(m^{-s})\) uniformly near \(d\). Use the comparable normalizers from (2) of the change test. This proves (3).

The errors in those window identities are now uniform in the length \(k\), with bound \(O((s-d_0)\log(2k))\). Indeed all the errors with an extra inverse power are \(O(1/Z_B)\) independently of \(k\). Wrap-around, including the first-window convention on short words, costs at most \(E\min(1,k/N)\), controlled by (3) on \(N\le k\) and on successive dyadic ranges above \(k\). The remaining endpoint term \(k^{-s-1}P(k)/Z_L\) is bounded by a constant times \(\Pr_L(k\le N\le2k)\), by monotonicity of \(P\).

Choose \(h\to\infty\) with \(h\sqrt{\epsilon_s}\to0\) and \(kq^{-h}\to0\), possible by the hypothesis. Equation (2) handles the first site of a right-special word, and the preceding comparison handles the first site of all smooth words. The [strong window estimate](dirichlet_windows.md) gives convergence of \(\beta\) since \((s-d_0)\log k\to0\). The canonical law is invariant under reversal by the cylinder formula. Insert these conclusions in the two linear identities for \(\eta,\mu\) to prove the theorem. All four assertions still hold when we condition on the window fitting without wrap-around, since the probability of a boundary crossing vanishes.

The [finite checker](verify_bulk.py) includes a direct test of the first-site construction. It compares the multiset of stopped strings at all right-special descendants to the complete set of canonical stopped strings for the same height.
