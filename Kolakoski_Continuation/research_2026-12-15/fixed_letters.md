# A test at just two fixed heights with growing counts

17 December 2026 · Proposed proof for review

Use the classical word \(K=122112122\ldots=1W\). Put \(D_j=2\cdot3^j\) and \(q=3/2\). In the first \(D_N\) sites of \(W\) choose one site uniformly. Set \(k=\lfloor N/3\rfloor\). Use the two counts in the [fixed-height experiment](two_blocks.md).

* \(M\) counts starts with the same height-\(N\) forward string in the whole sample.
* \(J\) counts starts with the same height-\(k\) forward string in the aligned block of \(D_k\) starts containing the chosen site.

At height \(j\), stop when \(j\) trimmed run derivatives first leave a singleton, or at \(\lfloor6q^j\rfloor\) digits if earlier. Count the chosen start both times, with lookahead as needed.

**Theorem 1.** Suppose there are deterministic \(B=B_N\ge1,\ A=A_N\ge1\) such that
\[
       \Pr\{M>B\text{ or }J>A\}\longrightarrow0,\qquad
       \boxed{\quad B(1+\log B+\log A)=o(N).\quad}                 \tag{1}
\]
Then **all ordinary word frequencies are canonical**. In particular the fraction of twos tends to \(1/2\). This holds in \(W\) and \(K\), even if the cap is removed from the global count.

For example the condition holds if \(\max(M,J)=o_{\rm p}(N/\log(N+1))\). Use a multiple of this scale tending to zero sufficiently slowly for the probability condition. In this example the [one-count test](persistent_marks.md) using capped \(M\) already gives the digit conclusion. The extra local count gives every fixed word frequency. The required asymptotic bound on the actual counts remains open.

## 1. A version for growing word lengths

Write \(Q_m\) for the law of a shifted tile type at a uniform abstract depth-\(m\) slot. Thus \(Q_m\) is fair bits weighted by \(X_m\), the length divided by \(q^m\). The [test at a random local height](marked_letter.md) gives the tile construction and proofs of the basic identities. Use natural logarithms.

**Theorem 2.** Suppose the probability condition in (1) holds. Take integers \(m=m_N\ge0\) and numbers \(V=V_N\ge1\) satisfying
\[
      Q_m(X_m>V)\to0,\qquad
      \frac{BV(m+1)}{N}(1+\log B+\log A)\to0 .                     \tag{2}
\]
Then total variation tends to zero for words of any length \(\ell=o(q^m)\), uniformly for all prefixes with \(D_N/3\le n\le D_N\) starts. The same holds when counting only words inside the prefix. The global count can again be uncapped.

For Theorem 1 take \(m\to\infty\) slowly enough to use \(V=(4/3)^m\), the elementary bound from doubling at most once per step. If the laws of \(X_j\) under \(Q_j\) are tight, one can simply omit \(V\) in the rate condition and then choose it to diverge slowly. A positive upper limit of the distinct fraction for capped global strings suffices for this by the [length lemma](two_blocks.md). Section 5 gives an alternative for counts of polynomial size.

The difference from the experiment with a random local height is substantive. Here just **one** local height is tested at each sample size. In the proof the comparison groups inside a tile will change when we move to an ancestor. We make the comparisons at several resolutions simultaneously and charge the error to the selected letter in its original group.

## 2. Comparing at several resolutions in a single tile

Use a complete shifted tile \(T\) of depth \(a\ge k\) and a site in it. Take any \(l\) from \(m\) to \(k\). Undo \(l\) integrations of \(T\). For a uniform letter of this earlier word let \(p_l\) be its distribution of depth-\(l\) types. Write such a type as \(u z\), with \(u\) the first \(l-m\) bits (including the seed when nonempty) and \(z\) the last \(d=m+1\) bits. For the actual site use its enclosing type. In the group \(u\) define
\[
     s_z=p_l(z\mid u),\qquad f_z=2^{-d},\qquad
     r_l=s_z/f_z,\qquad
     H_l=1-\sum_{z'}\sqrt{s_{z'}f_{z'}} .
\]
Here \(H_l\) is half the squared distance between the square roots of the two probability vectors. With \(0<\eta\le1/4\), call the site bad at \(l\) if
\[
               r_l>1+\eta \quad\text{or}\quad
               H_l>\tau,\qquad \tau=\eta^2/(32V).                 \tag{3}
\]
We assume \(Q_m(X_m>V)\le\eta/2\) from now on.

Use the letters before the last \(m\) integrations as positions. Each such position has a depth-\(m\) type \(y\), generating its own tile in \(T\). For each \(l\) group these positions by \(u\) **and** the offset \(w\) of the position in the image of its depth-\(l\) ancestor after the first \(l-m\) integrations. The following details ensure that these are genuine nested partitions.

* For fixed \(u\), the image after \(l-m\) integrations is known up to its orientation. Its length is fixed. Each ancestor in the group supplies exactly one position for each \(w\), so the distribution of \(z\) at this offset is \(s_z\) before weighting by the final length.
* For fixed \(u,w\) the map \(z\mapsto y\) is a bijection. The orientation gives the digit at \(w\), and the other colors at \(w\) come from passing through a known preceding word. The colors can be solved successively. At \(l=m\) the map is the identity.
* Increasing \(l\) refines the partition. In the longer history, knowing the image up to its final orientation and the offset locates the particular child of the higher ancestor and the offset in that child's image. The shorter prefix of entering colors is obtained by following this child through the known levels, omitting the unknown last orientation. Thus the shorter group is determined. For \(l=m\) it is just the one group.

In group \((u,w)\) the actual site law weights the positions by \(Y(z)=X_m(y(z))\). Under fair \(z\), \(E_fY=1\). If \(H_l\le\tau\), then \(\mu=\sum_z s_zY(z)\) satisfies
\[
 \begin{aligned}
  1-\mu &\le Q_m(X_m>V)
       +\sum_{Y\le V,\ f_z>s_z}Y(z)(f_z-s_z)\\
        &\le \eta/2+2\sqrt{2H_l V}\le\eta .
 \end{aligned}
\]
In the second term write the difference as a product of the difference and sum of the square roots. Bound the sum of the roots by \(2\sqrt{f_z}\) and use \(\sum_{Y\le V} f_z Y^2\le V\). For any particular \(y\) whose corresponding \(r_l\le1+\eta\), its site probability in the group is therefore at most \(Q_m(y)(1+\eta)/(1-\eta)\).

Choose a nonempty list of resolutions in \([m,k]\). Fix one possible **target** \(y\) before looking at a position. Go from the coarsest partition to the finest. Stop in a group at the first test where this target passes both inequalities, using its unique preimage \(z\) there. The groups stopped for this target are disjoint. Consequently the total probability of sites with that type passing anywhere is at most \(Q_m(y)(1+\eta)/(1-\eta)\). Every offset in a given \(m\)-tile has the same outcome of these tests. The bound holds for individual slots with the uniform slot probability in place of \(Q_m(y)\). Taking positive excess over any event of slots gives
\[
   \boxed{\quad \delta_m(T)\le 3\eta+
     \Pr_{\text{site in }T}\{\text{bad at every listed resolution}\} .\quad}
                                                                    \tag{4}
\]
Different targets can stop in different groups. Only the disjointness **for each fixed target** was used.

## 3. Charging the comparisons to one depth-\(k\) letter

Now cut \(T\) into its depth-\(k\) tiles. Use \(p=p_k\), the uniform letter distribution of their types \(v\) before length weighting. Let \(r=2^{k+1}p(v),\ Z=E_pX_k,\ \widetilde p=pX_k/Z\). For \(i=k,k-d,k-2d,\ldots\) down to \(m\) use the distribution of the first \(i+1\) bits of \(v\) under \(p\). Apply (3) to its last \(d\) bits given the earlier bits. This is exactly the test at resolution \(i\) in the **precursor** \(T_i\) obtained by undoing \(k-i\) integrations. Its upper letters are those used for \(p\). Write \(C\) for the number of bad tests on this path.

For one conditional block, let \(s_z,f_z,H\) be as in §2. With \(c=\eta^2/(256V)\) we have
\[
           \sum_z\sqrt{s_z f_z}\, e^{c\mathbf1_{\rm bad}(z)}\le1.
\]
Indeed if \(H>\tau\), this follows from \(e^c(1-H)\le1\). Otherwise the bad set requires \(s_z>(1+\eta)f_z\). As in [the single-letter estimate](marked_letter.md), \(H\) is at least \(\eta^2/18\) times the \(s\)-mass of this set, whose summands before multiplication are at most \(s_z\). Multiplying the conditional estimates from left to right, and including any unused initial bits with no test, gives
\[
 E_p[e^{cC}/\sqrt r]\le1.
\]
In particular for \(R,U\ge1,\ L>0\),
\[
       \widetilde p\{r/Z\le R,\ X_k\le U,\ C>L\}
            \le U\sqrt{R/Z}\,e^{-cL}.                              \tag{5}
\]
Averaging over uniform depth-\(a\) slots costs at most \(U\sqrt R\,e^{-cL}\), since \(E_{Q_a}(1/Z)=1\). This exact identity holds for every upper depth \(a-k\).

## 4. A common string of trits

Let \(S=\lfloor k/4\rfloor\) and assume \(m\le k-S\), which holds eventually under (2). For \(s=0,\ldots,S\) take tile depth \(a=N-s\). The resolution list in (4) is
\[
            k,\ k-d,\ k-2d,\ \ldots\quad\text{down to }k-S
            \quad\text{(keeping only terms at least }k-S\text{)}.
\]
Let \(G_s\) be the event of failing at every listed resolution **in this tile**, with \(C\le L\) in §3 for this same site and its depth-\(k\) letter. The two sets of tests in this definition differ. In (4) the upper letters vary with the resolution. In \(C\) the upper letters stay fixed and the lower rows vary.

Use \(N\) independent uniform trits, keeping the last \(N-s\) for the test at \(s\). All events are independent of the choice of marked digit in the sense that toggling it leaves the outcomes unchanged. It just exchanges names for the last color or, at depth zero, for the seed. On a single residue class of \(s\) modulo \(d\), take the **first** \(s\) where \(G_s\) holds. For every later \(t\) of that class with \(G_t\), the mark has moved to its ancestor \(t-s\) levels up. The new tile is exactly \(T_i\), \(i=k-(t-s)\), up to final orientation. Since \(k-S\le i\le k\), failure at \(t\) includes failure at this very resolution \(i\). It costs one of the \(C\) tests of the first site. This includes the first site itself. Thus
\[
                \frac1{S+1}\sum_{s=0}^S Q_{N-s}(G_s)
                       \le\frac{dL}{S+1}.                         \tag{6}
\]
Here a type law with a site event means that the offset is chosen uniformly.

Apply (4) to the complete depth-\((N-s)\) tiles in every prefix and average over \(s\). The same global and local counting estimates as in [§5 of the random-height proof](marked_letter.md) apply with local height **always \(k\)**. In particular the likelihood in (5) is \(D_k c_v/|T|\) for \(c_v\) occurrences of the type. The fraction of short outer tiles to allow in that estimate is bounded by \(B D_k/q^{N-S}\). Using (5) and (6) for the remaining sites gives, for \(0\le j\le k\),
\[
 \begin{aligned}
 \Delta_{N,m}\le{}&\frac{1+2^N}{D_N}+3\eta+\Pr\{M>B\text{ or }J>A\}\\
       &+\frac{B D_k}{q^{N-S}}+\frac{3A}R+\frac{6\cdot2^j}U+A3^{-j}\\
       &+B\left(\frac{dL}{S+1}+U\sqrt R\,e^{-cL}\right).
 \end{aligned}                                                      \tag{7}
\]
Here \(\Delta_{N,m}\) is the maximum slot-count error over all events and prefixes through \(D_N\), divided by \(D_N\).

Since \(q^{11/4}>3\) and \(N-S\ge 11k/4\), the short-tile term tends to zero. Choose \(t\to\infty\) sufficiently slowly to retain (2) with \(t\) added inside the parentheses. Use
\[
 j=\left\lceil\frac{\log A+t}{\log3}\right\rceil,\quad
 R=Ae^t,\quad U=2^j e^t,\quad L=c^{-1}(\log(BU\sqrt R)+t).
\]
Then (7) gives an upper limit at most \(3\eta\). Decrease \(\eta\) to zero. Coupling equal slots gives the stated conclusion by the last paragraph of the random-height proof.

## 5. A range for counts of polynomial size

Here is a quantitative consequence for the two **capped** counts. Suppose \(0<\alpha<1\), \(M/N^\alpha\) is tight and \((\log J)/N^\beta\) is tight for some \(0\le\beta<1-\alpha\). Write
\[
                       D=\alpha(1+\log_3 q).
\]
For every \(0<\gamma<1/D\), the conclusion of Theorem 2 holds when
\[
                 \log(\ell+1)=o\big(\log N\,(\log\log N)^\gamma\big).
                                                                    \tag{8}
\]
In particular this covers every fixed power of \(\log n\) as word length. Here \(n\) denotes the physical prefix length, exponential in \(N\).

To prove this, the [distinct-string bound](single_count.md) gives
\[
 c_0N^{-\alpha}\le E(1/M)\le D_N^{-1}+3^{-j}
                          +E_{\rm fair}\min(6q^j,X_{N-j})
\]
for all large \(N\), since at least half the sites have \(M\le C N^\alpha\) for some \(C\). Choose \(j=\lceil\log_3(4N^\alpha/c_0)\rceil\). Dividing the resulting lower bound on the last term by \(6q^j\) gives
\(\Theta_{N-j}=E_{\rm fair}\min(1,X_{N-j})\gg N^{-D}\). Concavity makes \(\Theta_i\) nonincreasing. Using \(N=2i\) gives \(\Theta_i\gg i^{-D}\) for every large \(i\).

We use the [finite-height overlap inequality](overlap.md), specifically (2) and its proof up to (8) there, with shifted integration. For clarity, the inputs of that argument survive this change of cuts as follows.

1. The relative length of the descendants of any one position after revealing a fair orientation and the next colors has the fresh fair length law. The new word is still a concatenation of these descendants. This gives the conditional estimate (4) there and its successive applications.
2. The length ratio at the next step is \(1+U_i/3\), with \(U_i\) the digit-sign average. Its magnitude of deviation from one is known before the orientation is revealed. This gives the same exponential moment estimate.
3. In the [trit-window lower-tail estimate](variance.md) use \(f\) equal to the digit sign. The mean square \(a_i=E_{Q_i}U_i^2\) decreases by conditional averaging over offsets. The trits are independent uniform. Deleting bottom trits gives the corresponding precursor, whose squared mean ignores the final orientation. Thus disjoint windows of these squared means are independent. The one-sided comparison (4) of that estimate uses only uniform offsets and averaging over nested tiles. The lower-deviation recursion uses the corresponding squared difference of the averages, with expectation \(a_d-a_s\) at depths \(d\le s\), by the same averaging. These are unchanged for shifted tiles.

It follows that \(a_i\le(\log i)^{-1/D+o(1)}\). By the one-step entropy identity \(E_{Q_m}\log X_m\le C_1\sum_{i<m}a_i\), obtained by averaging the two orientations. The negative part costs at most \(1/e\) since \(-x\log x\le1/e\) for \(0<x\le1\). For \(\gamma<\gamma'<1/D\), Markov's inequality therefore permits
\[
          m=\lfloor\log N\,(\log\log N)^\gamma\rfloor,\qquad
          V=\exp\big(m/(\log m)^{\gamma'}\big)=N^{o(1)} .
\]
Take \(B=N^{\alpha+\epsilon}\), \(A=\exp(N^{\beta+\epsilon})\) with \(2\epsilon<1-\alpha-\beta\). This proves (2) and (8).

The [small verifier](verify_marked_letter.py) compares the conditional type distributions, the partitions with offsets, their refinements and the charges on common trit strings. The large-height count hypotheses in both theorems still require separate estimates.
