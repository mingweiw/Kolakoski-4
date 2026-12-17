# Length bounds with a prescribed number of starting letters

17 December 2026 · Proposed proof with finite inputs

Start with a segment of \(m\) consecutive letters of a smooth row. Integrate with an arbitrary entering color at each step. Let \(L_j\) denote the length of its complete image after \(j\) integrations. No flanking letters are added. In a larger context its image has the same lengths with the appropriate induced colors. Define
\[
             \ell=1.499984389662743,\qquad u=1.500015600271525 .
\]
These decimals are exact rationals. We obtain
\[
\begin{array}{ll}
 L_j\ge 0.900\,m\ell^j & (m\ge74),\\
 L_j\le 1.114\,m u^j & (m\ge28)
\end{array}
\qquad(j\ge0).                                                 \tag{1}
\]
The separate thresholds are useful for [near squares](near_squares.md). No assumption about limiting frequencies enters (1).

## 1. Why a short table is enough

Partition a word of length at least 28 into pieces of length 28 through 55. The ranges \([28k,55k]\) for \(k\ge1\) cover all these integers. For the lower bound we can insist on lengths 37 through 55 once \(m\ge74\), since \([37k,55k]\) and \([37(k+1),55(k+1)]\) overlap or are adjacent for \(k\ge2\). Sum the bounds for the pieces using their actual entering colors. There is no error at a join.

For lengths 1 through 55 and heights 0 through 17, [the short table](data/small_cuts.csv) gives the minima and maxima of the length. [The enumerator](verify_squares.py) supplies the 3,050 smooth words of length 55. Their prefixes exhaust each shorter length by [extendability](complexity.md). [The computation](small_cuts.cpp) visits the distinct prefixes in a tree, carries the outgoing colors at each node, and tests every entering list. Flipping the very last color leaves the length unchanged and is counted only once. The table records how many pairs of word and retained list attain each extremum. The independent Python check integrates literally with both final colors through height 3 at every length and through height 6 at lengths up to 12 in extended mode.

## 2. From height 17 to every later height

For a complete image at depth \(i\ge h\), the [slope calculation](smooth_bound.md) gives
\[
        a_h L_i-c_h\le L_{i+1}\le b_h L_i+c_h,\qquad
        a_h=\frac32-\frac{1}{2Q_h},\quad b_h=\frac32+\frac{1}{2Q_h},
               \quad c_h=\frac{M_h}{2Q_h}.                       \tag{2}
\]
The [inputs](data/slope_summary.csv) are \((Q_h,M_h)=(240,4291)\) at height 12 and \((8192,10356958)\) at height 28. The drivers are smooth since they are consecutive complete images or factors of smooth rows. Apply (2) with \(h=12\) for \(17\le i<28\), then \(h=28\) through \(i=60\). Round the lower bound up and the upper bound down after each step.

For the infinite tail use the height-33 [consecutive-row bound](growth.md). Its recurrence (2) applies from any starting word here. Indeed each successive driver is smooth, so the same [fixed-charge inequality](fixed_cost.md) on the sum of 34 discrepancies holds. Use the coefficients, linear forms and constants \(A_z,B_z,D_z,K\) defined in that proof with auxiliary height 28. The exact rational checks give \(0<A_z\le B_z\) for \(z=\ell,u\). For \(j\ge61\), its recurrence (4) and the comparisons with length give
\[
\begin{split}
 L_j/\ell^j&\ge
 \frac{A_\ell L_{61}-2D_\ell-K/(\ell-1)}{B_\ell\ell^{61}},\\
 L_j/u^j&\le
 \frac{B_u L_{61}+2D_u+K/(u-1)}{A_u u^{61}} .
\end{split}                                                    \tag{3}
\]
For example, carry the lower linear form forward \(j-61\) steps, paying the geometric sum of \(K\). There is at most one \(D_\ell\) at each end after dividing by \(\ell^{j-61}\).

Take the worse of (3) and every directly bounded depth through 61. [The resulting table](data/interval_bounds.csv) is rounded outward in units of \(10^{-6}\) **before** division by \(m\). The last two columns divided by \(10^6m\) give respectively at least 0.900 over lengths 37 through 55 and at most 1.114 over lengths 28 through 55. This proves (1) given the indicated finite searches. [The rational computation](interval_bounds.py) reconstructs these constants.

## 3. An alternative using only height 12

For \(0\le j\le12\), the short table and the same partitions give
\[
 L_j\ge .925m(3/2)^j\quad(m\ge74),\qquad
 L_j\le 1.094m(3/2)^j\quad(m\ge28).
\]
At \(j=12+t\), iterate (2) using height 12 alone. For \(m\ge100\) the loss \(c_{12}/(a_{12}-1)\) is less than \(0.005m(3/2)^{12}\). For \(m\ge53\) the cost \(c_{12}/(b_{12}-1)\) is less than \(0.006m(3/2)^{12}\). Thus
\[
 \begin{split}
 L_{12+t}&\ge .92m(3/2)^{12}(719/480)^t\quad(m\ge100),\\
 L_{12+t}&\le 1.10m(3/2)^{12}(721/480)^t\quad(m\ge53).
 \end{split}                                                    \tag{4}
\]
[The short verification](verify_period_lengths.py) uses (4) for an independent period cutoff of \(10^{31}\). This smaller range requires neither height 28 nor the consecutive-row search at height 33.
