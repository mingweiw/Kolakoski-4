# Information loss on two kinds of phase edges

16 December 2026 · Proposed proof for review

This is a refinement of [the remote phase criterion](phase_tail.md). It uses binary relative entropy to compare the future likelihoods at two phases. A second saving comes from selecting **two kinds of disjoint pairs simultaneously** in a short word. The method bounds the gap needed for a spectral criterion. It does not prove that the phase graphs have such a gap.

The [three-step test](phase_rate.md) instead uses differences of the information gains and a [proved lower bound](phase_transfer.md) on gaps. The [reduced return criterion](reduced_returns.md) gives a form of the implication below involving a single walk length for each height.

## 1. Thresholds

Write \(q=3/2\) and let \(g_a\) advance a list of entering colors on reading digit \(a\). Denote the gaps in increasing order on the odd subspace by \(\delta_{h,k}\), as in [the phase graph test](phase_gap.md). Odd functions change sign when the last bit is flipped. Inner products use uniform phases. The ordinary and an alternative weighted form are
\[
 \begin{aligned}
 {\cal E}(F)&=\tfrac14(\|F-F\circ g_2\|_2^2+\|F-F\circ g_1\|_2^2),\\
 {\cal E}'(F)&=\tfrac16\|F-F\circ g_2\|_2^2+
               \tfrac13\|F-F\circ(g_1\circ g_2)\|_2^2 .
 \end{aligned}
\]
Use \(\delta'_{h,k}\) for the latter. Both forms respect the decomposition by the last nonconstant bit.

Use \(M_j=L_j/q^j\) for a fair seed with fair entering colors, \(U_j\) for its mean sign \(\#_2/L_j-\#_1/L_j\), and \(W_j=M_j\) with seed fixed to 2. Put
\[
 c_m=\min_\phi W_m(\phi),\quad I_j=E M_j\log M_j,\quad
 a_j=I_{j+1}-I_j,\quad J=\lim_j a_j,\qquad
 T_m=\frac{a_m-J}{c_m\log2}.
\]
The last difference \(a_m-J\) is precisely the [mean excess information](posterior.md) when predicting the first trit from \(m+1\) bits instead of the infinite future. Alternatively \(a_j=E M_j G(U_j/3)\), where
\[
 G(b)=\tfrac12((1+b)\log(1+b)+(1-b)\log(1-b)).
\]
This follows by conditioning on the last color. By convexity and tile averaging \(a_j\) decreases, with limit the canonical excess speed \(J\).

**Theorem.** Fix \(m\ge1\), and put \(K=90.681718\). If the canonical horizontal law is nonergodic, then
\[
 \boxed{\quad\limsup_h\delta_{h,k_h}\le (K/4)T_m,\qquad
        \limsup_h\delta'_{h,k_h}\le (81/5)T_m.\quad}               \tag{1}
\]
One may take \(k_h=1\), \(k_h=\lfloor q^h\rfloor\), or any of the ranks \(\lfloor e^{bh}\rfloor\) with \(0\le b\) strictly below the backward component entropy, as in [the counting argument](phase_rank.md).

There is a separate assertion for **regularity of lengths**. If the [length martingale](regularity.md) is not regular, then the same inequalities hold at rank 1 with **liminf** in place of limsup. In particular a lower limit strictly above either threshold forces regularity and exponential decay of the canonical digit variance. For the last conclusion use [the small-gap implication](thin_gap.md), since regularity supplies a bounded inverse moment of some positive order and \({\cal E}'\le4{\cal E}\).

The [certified numbers](data/phase_information.csv) use \(J\ge0\). With the height-33 stack and height-28 interval estimates, \(m=529\) suffices for thresholds
\[
           8.573156\cdot10^{-9},\qquad 6.126268\cdot10^{-9}
\]
respectively. The first replaces \(1.4007231\cdot10^{-8}\) from [the squared-error calculation](finite_energy.md) with the same finite inputs. These implications concern the canonical probability. A transfer to the prescribed word still needs a hypothesis such as one in [the frequency test](spectral_decay.md).

Changing the interval input to [height 35](fixed_cost.md) gives \(m=638\). The new upper thresholds in (1) are
\[
             4.656981\cdot10^{-9},\qquad 3.327819\cdot10^{-9},
\]
respectively. In each case a strict excess on an unbounded sequence of heights at an allowed rank would prove horizontal ergodicity of the canonical law.

## 2. Entropy of two future laws

For fixed \(m\), on each of the two edges let
\[
 \psi=g_2\phi\quad\text{or}\quad \psi=(g_1\circ g_2)\phi,\qquad
 r_j=W_j(\phi)/W_m(\phi),\quad t_j=W_j(\psi)/W_m(\psi),\quad j\ge m.
\]
Both are martingales from 1 on the fields exposing the first \(j-1\) colors. Write
\[
 V(r,t)=r\log\frac{2r}{r+t}+t\log\frac{2t}{r+t}.
\]
We will use
\[
          (\sqrt r-\sqrt t)^2\log2\le V(r,t).                      \tag{2}
\]
Indeed divide by \(r+t\) and set \(w=|r-t|/(r+t)\). The difference \(G(w)-(1-\sqrt{1-w^2})\log2\) vanishes at both ends. Its second derivative has the sign of \(\sqrt{1-w^2}-\log2\), and its first derivative vanishes at zero. This proves (2), including by continuity at zero weights.

Given the currently exposed colors, the two next multipliers are \(1\pm b\) and \(1\pm b'\) with the **same** fair sign. Here \(b,b'\) are the respective mean signs divided by three for one common choice of the next color at \(\phi\). This follows since the permutations respect truncation and commute with flipping the last color. The conditional increment of \(V\) is exactly
\[
         D(r,t)=rG(b)+tG(b')-(r+t)G\left(\frac{rb+tb'}{r+t}\right).
                                                                    \tag{3}
\]
The gap in (3) is nonnegative, homogeneous of degree one and nondecreasing in each weight. For example its derivative in \(r\) is \(G(b)-G(z)-(b-z)G'(z)\ge0\) with \(z=(rb+tb')/(r+t)\). Hence \(D(r_j,t_j)\le D(W_j(\phi),W_j(\psi))/c_m\).

Call \(X_j,Y_j\) the expectations of \(V(r_j,t_j)\) on the two edges, respectively. Both start at zero. We claim
\[
\begin{aligned}
 X_{j+1}-X_j &\le 6(a_j-a_{j+1})/c_m,\\
 25(X_{j+1}-X_j)+50(Y_{j+1}-Y_j)
          &\le486(a_j-a_{j+5})/c_m .                             \tag{4}
\end{aligned}
\]
Use a top piece with \(s\) integrations and keep its full orientation. For \(s=1\), across all such pieces there is one occurrence of \(22\). For \(s=5\), select every pair of endpoints of \(212\), and then every \(22\) disjoint from those endpoints. There are exactly 50 pairs of the former kind and 25 of the latter. They are disjoint within each piece. The total lengths over pieces are \(2\cdot3^s\). These tiny counts are independently enumerated in [phase_information.py](phase_information.py).

Expand the upper word by \(j\) more steps. At each selected pair the two seeds are 2, and the phases at its ends are exactly the edge being tested. The phases at the first end are uniform, by the permutation rule through earlier letters. In each whole expanded piece, use \(G\) on the individual mean signs divided by three, with weights \(L_j/q^j\). The loss on replacing all values by their weighted average is at least the sum of the individual losses on the disjoint pairs. This follows by first averaging on the pairs and then taking one overall average. Summed over the \(2^{s+1}\) upper choices and averaged over lower phases, the total loss is \(2\cdot3^s(a_j-a_{j+s})\). Indeed the whole term has weight \(q^s M_{j+s}\). In the individual terms the upper word and its complement occur equally often, so each position has fair digit and uniform lower phases. This proves (4).

Sum (4) from \(m\) onwards, using monotonicity of \(a_j\). At every \(h\ge m\), if \(x,y\) are the two expected squared differences of square roots, (2) gives
\[
                 x\le6T_m,\qquad 25x+50y\le 2430T_m .              \tag{5}
\]
The triangle inequality after changing variables by \(g_2\) bounds the \(g_1\) squared difference by \((\sqrt x+\sqrt y)^2\). For \(T_m>0\), divide \(x,y\) by \(T_m\). Then \(2x+y+2\sqrt{xy}\) is largest at \(x=6,\ y=45.6\), by substitution on the upper line. Its maximum is \(57.6+2\sqrt{273.6}<K\). The weighted bound in (1) follows directly from (5).

## 3. Turning these into spectral inequalities

For nonergodicity use the odd vector \(C_h\) of [the remote-phase proof](phase_tail.md), with its scalar version at rank 1. That proof gives
\[
 \|\sqrt{r_h}C_h\|_2^2\longrightarrow p>0,\qquad
 E\|\sqrt{r_h}C_h(\phi)-\sqrt{t_h}C_h(\psi)\|^2
                   =p E(\sqrt{r_h}-\sqrt{t_h})^2+o(1).
\]
These two statements and the loss of only \(o(1)\) norm squared on deleting the first \(k_h-1\) modes do not use the previous estimate of the right side. The rank estimate works for arbitrary projections of that rank. Apply (5), the triangle inequality and the variational characterization of the gaps. This proves (1).

For irregularity use just \(Z_h=\sqrt{r_h}\), of squared norm one. The zero-or-one theorem implies \(Z_h\to0\) almost surely for fixed \(m\). The unit \(L^2\) bound implies convergence to zero in \(L^1\), so the projection to any fixed finite level tends to zero. Decompose the rest into the successive odd subspaces above that level. Both graph actions preserve them. The norm left over tends to one and its energy is bounded by (5). Taking the fixed level to infinity proves the liminf assertion.

## 4. Numerical verification

Use the verified lower bound on \(c_m\) and upper bound on \(A_m=E M_m U_m^2\) from [the finite calculation](data/finite_energy.csv). For \(m\ge120\), except for singleton delays exceeding \(m-30\) the tile comes from at least 30 steps on seed 2. Its absolute mean sign divided by three is at most
\[
          b_*=\tfrac13(1/240+4291/(240\cdot95689))<1/680
\]
by the height-12 complete-tile bound and the height-30 minimum seed-2 length. The exceptional physical weight is at most \(3^{-(m-30)}\) by the singleton recursion. The even coefficients of \(G\) starting at degree four are at most \(1/12\). Consequently
\[
             a_m\le\left(\tfrac12+\frac{b_*^2}{12(1-b_*^2)}\right)
                       A_m/9+3^{-(m-30)} .
\]
[The verifier](phase_information.py) uses integers and rational bounds for the logarithm, then rounds the two thresholds outwards.
