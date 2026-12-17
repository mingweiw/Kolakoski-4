# Signed cancellation with a different address height at each site

Use the two-start word \(W=221121\ldots\) and the actual hierarchy of runs. Let \(D_j=2\cdot3^j\). The height-\(j\) address \(z_j(i)\) at site \(i\) records its digit and the first \(j\) ancestor trits, the three choices being singleton, first in a double or second in a double. It is equivalent to knowing the oriented \(j\)-tile \(T_j(i)\) containing the site and its offset there. Oriented types keep the seed and all colors.

The following rule allows two heights to be chosen separately at every site of a prefix. The first measures how often its full address recurs in the prefix. The second measures the variety of shorter addresses inside that site's tile. No independence of the choices is needed.

## The signed cancellation theorem

In \([0,M)\), let \(n_j(z)\) count occurrences of the height-\(j\) address \(z\), and put
\[
 R_j(i)=D_j n_j(z_j(i))/M.
\]
For an oriented \(j\)-tile \(T\) and \(1\le h\le j\), use its entire expansion, even at a partial terminal occurrence. Let \(p_{T,h}\) be the distribution of height-\(h\) addresses at uniform positions in that expansion, and let
\[
 I(T,h)=\sum_z p_{T,h}(z)\log(D_h p_{T,h}(z)).
\]
Terms with zero count contribute zero. Use any constants \(C>0\) and \(0<\theta<r_*\), where \(r_*=0.41588536\ldots\) is the threshold from component_entropy.md with the cited cycle and component estimates. Fix any \(k(M)\to\infty\).

**Retain** a site \(i<M\) if there is at least one pair of integers
\[
 j\ge h\ge k(M),\qquad
 R_j(i)\le C,\qquad I(T_j(i),h)\le\theta h. \tag{1}
\]
Call the retained set \(E_M\). One may restrict the height pairs to any prescribed family depending on \(M\). For example the short height can be \(\lfloor j/3\rfloor\) and the full height can be in a band below \(\log_3 M\).

Then, without assuming either an ordinary density or canonical ergodicity,
\[
 \boxed{\displaystyle
 \frac1M\sum_{i\in E_M}(2W_i-3)\ \longrightarrow\ 0.} \tag{2}
\]
More generally, for the indicator of any fixed word starting at \(i\), subtract its canonical probability and the same statement holds.

Hence it suffices to prove cancellation on the unretained sites for ordinary half-density. In particular it suffices that for every \(\delta>0\) one can choose a finite \(C\), a threshold \(\theta<r_*\) and a lower height tending to infinity so that the upper limiting unretained fraction is at most \(\delta\). The latter condition also gives every canonical word frequency.

There is a continuous-weight form. Define
\[
 w_M(i)=\sup_{\substack{j\ge h\ge k(M)\\ I(T_j(i),h)\le\theta h}}
              \min\{1,C/R_j(i)\}
\]
with value zero for an empty set. The weighted signed sum divided by \(M\) tends to zero. Thus the ordinary density question is equivalent to vanishing of the signed sum with residual weights \(1-w_M(i)\), divided by \(M\).

The theorem does not prove that many sites are retained. In the nonergodic alternative the retained fraction must itself tend to zero. We give the simultaneous-height details since pointwise upper bounds on a single test probability would not justify selecting a favorable height separately for each site.

## Simultaneous concentration in the nonergodic alternative

Let \(\rho\) be the canonical stationary smooth law. Its distribution of the height-\(j\) address is uniform on \(D_j\) choices. We claim that if \(\rho\) is not horizontally ergodic, then
\[
 \liminf_{h\to\infty}\ \inf_{j\ge h}\frac{I(T_j,h)}h\ \ge r_*
      \quad\text{for }\rho\text{-almost every marked row}. \tag{3}
\]
Here \(T_j\) is the random enclosing type at the marked site. Thus even the short height can vary with the type and the site.

Recall the component notation of component_entropy.md. Let \(e\) be the horizontal ergodic label and let \(\Phi\) be marked run differentiation. The horizontal labels at successive ancestors are \(D^i e\). The trits shift under \(\Phi\), with the deleted trit determining the new digit. Multiplying \(\rho\) by the origin digit divided by \(3/2\) gives an equivalent \(\Phi\)-ergodic law \(\widehat\rho\). A ternary label \(\beta(e)\) distinguishes complementary children given the parent component. Write \(B_h=(\beta(D^i e))_{0\le i<h}\). In the nonergodic case, for every small \(\xi>0\) the typical-path events from the inverse probabilities in that proof hold eventually almost surely by the ergodic theorem. For every particular word \(b\) their intersections with \(B_h=b\) have probability at most
\[
 C_0 e^{-(r_0-\xi)h},\qquad r_0\ge r_* . \tag{4}
\]

Let \(\mathcal A_l\) be the increasing address filtration. Let \(L_l\) predict \(\beta(e)\) by a most probable value given the \(l\)-tile type, with ties broken deterministically. Given the type, the offset is uniform even conditional on \(e\) by horizontal stationarity. Hence this is also a most probable label given \(\mathcal A_l\). The increasing addresses recover all raw coordinates almost surely, so the martingale convergence theorem gives \(L_l\to\beta(e)\) almost surely.

For \(j\ge h\), define \(P_{j,h}\) by predicting the \(i\)th letter using \(L_{j-i}\) on \(\Phi^i x\), for \(0\le i<h\). Each of these predictors uses **only \(T_j\)**. Indeed the ancestor tile type is obtained by undoing the final \(i\) expansions, regardless of the marked position. For any fixed \(s\), let \(Q_s\) be the event of some prediction error at the origin at a height \(l\ge s\). Uniformly in \(j\ge h\),
\[
 \frac{d_{\rm Ham}(P_{j,h},B_h)}h
 \le \frac{s}{h}+\frac1h\sum_{i=0}^{h-1}\mathbf1_{Q_s}(\Phi^i x).
\]
The upper limit is at most \(\widehat\rho(Q_s)\) almost surely, simultaneously for all \(s\). This tends to zero. In particular the prediction errors are \(o(h)\) almost surely, uniformly in the larger height.

Call a short \(h\)-type good if, conditional on the type, the probability that the path is typical and \(P_{h,h}\) differs from \(B_h\) in at most \(\xi h\) positions is at least \(1/2\). Almost surely the actual short types are eventually good. Indeed the event \(F_h\) that either requirement fails depends only on the horizontal component and \(T_h\), so \(\Pr(F_h\mid T_h)=\Pr(F_h\mid\mathcal A_h)\) by offset independence. For fixed \(s\) and all \(h\ge s\), this is bounded by the conditional expectation of \(\mathbf1_{\cup_{l\ge s}F_l}\) given \(\mathcal A_h\). Take \(h\to\infty\) by the increasing martingale theorem, and then \(s\to\infty\), using eventual almost sure success. This proves the claim.

For a given \(j\)-type \(T\), form \(S_{T,h}\) from the good short addresses whose short prediction is within \(2\xi h\) of \(P_{j,h}(T)\). As in (5) of component_entropy.md, conditional goodness and (4) bound its uniform mass by twice \(C_0 e^{-(r_0-\xi)h}\) times the size of a ternary Hamming ball of radius \(3\xi h\). For any \(r<r_*\) we may choose \(\xi\) sufficiently small that
\[
 |S_{T,h}|/D_h\le e^{-rh}
\]
eventually, uniformly over \(j\ge h\) and \(T\). The preceding almost sure estimates show that the marked short address belongs to \(S_{T_j,h}\) eventually for **all** \(j\ge h\).

We now average over the offsets without losing uniformity. Write \(\mathcal F_j\) for the decreasing fields of events constant under changing the marked position within the containing \(j\)-tile of the same row. Conditional averaging is uniform over these positions by horizontal stationarity. Put
\[
 U_s=\bigcup_{j\ge h\ge s}\{z_h\notin S_{T_j,h}\}.
\]
These events decrease to a null event. Simultaneously for every \(j\ge h\ge s\),
\[
 p_{T_j,h}(S_{T_j,h}^{\,c})
   =\mathbb E_\rho[\mathbf1_{\{z_h\notin S_{T_j,h}\}}\mid\mathcal F_j]
   \le\mathbb E_\rho[\mathbf1_{U_s}\mid\mathcal F_j].
\]
For fixed \(s\) the right side converges almost surely as \(j\to\infty\) by the reverse martingale theorem, and the limit decreases to zero as \(s\to\infty\). Thus the left side tends to zero as \(h\to\infty\), uniformly over \(j\ge h\). Grouping \(S_{T_j,h}\) against its complement in the entropy gives
\(I(T_j,h)\ge rh\,p_{T_j,h}(S_{T_j,h})-\log2\).
Taking a countable sequence \(r\uparrow r_*\) proves (3).

## Stopping at the first qualifying full height

Fix the prefix and regard \(R_j(z)=D_j n_j(z)/M\) as a table on all \(j\)-addresses. Use the same tables to test abstract canonical addresses. For each \(j\), the event that \(j\) is the **first** qualifying full height depends only on the \(j\)-address. Earlier addresses are truncations of this address. For definiteness exclude addresses with zero count in the prefix, which does not change the empirical test. Write \(B_j\) for this event. At that height empirical mass is at most \(C\) times uniform mass on every selected address. As the events are disjoint,
\[
 \frac{|E_M|}{M}
 \le C\sum_j\rho(B_j)
 \le C\,\rho\{\exists j\ge h\ge k(M): I(T_j,h)\le\theta h\}.
\]
If \(\rho\) is not ergodic the right side tends to zero by (3).

For the ergodic case the same argument gives domination for any fixed short address event \(B\) of height at most \(k(M)\):
\[
 \frac1M\#\{i\in E_M:z(i)\in B\}
 \le C\sum_j\rho(B\cap B_j)\le C\rho(B). \tag{5}
\]
For a fixed raw window one can work at any sufficiently large but fixed height \(l\), discarding positions close to the tile boundary. For a window of radius \(s\) the discarded event has canonical probability at most \(2s(2/3)^l\), and is itself an address event covered by (5). The retained reading of the window is fixed by the address. It follows on sending \(l\to\infty\) that any limit of the empirical submeasures restricted to \(E_M\), normalized by \(M\), is dominated by \(C\rho\).

## Why the selected submeasure is stationary

For fixed \(j\) the prefix consists of complete \(j\)-tiles and at most one partial terminal tile. In each type the multiplicity of an offset is the number of complete copies, possibly increased by one on an initial segment of offsets if the terminal partial tile has that type. Thus within each occurrence the density condition in (1) changes truth value at most once. The existence of a qualifying short \(h\) for a given \(j\) is constant within the occurrence.

For clarity, any neighboring pair of \(j\)-tiles has total length at least \(c(4/3)^j\) with a common \(c>0\). A pair reaches length at least three within two expansions. After that the number of twos is at least \(\lfloor n/3\rfloor\) at length \(n\), so the length reaches any fixed threshold and the recursion \(n'\ge4n/3-1\) applies. Hence the number of membership boundaries contributed at full height \(j\) is \(O(1+M(3/4)^j)\). Also \(R_j(i)\le C\) at an observed site requires \(D_j\le CM\). Taking the union over all admissible heights therefore contributes at most
\[
 O\big(\log(M+2)+M(3/4)^{k(M)}\big)=o(M)
\]
boundaries. Every subsequential limit of the retained empirical submeasures is horizontally stationary. In the ergodic case, domination by \(C\rho\) then forces each such limit to be a multiple of \(\rho\). This proves (2) and the word version.

Finally the continuous weight is the integral over \(0<t<1\) of the membership indicator in (1) with \(C\) replaced by \(C/t\), up to endpoints of measure zero. Bounded convergence proves the weighted assertion.

## A local return test that also works when the tile entropy deficit is large

There is another sufficient selection rule using only actual multiplicities at two different scales. At a site \(i\) let
\[
 U_h(i)=\#\{0\le t<2^h:z_h(i+t)=z_h(i)\}.
\]
Use the actual continuation of \(W\), even if the window passes the prefix end. Fix
\[
 0<\gamma<r_*-\log(3/2)=0.01042025\ldots .
\]
For example one can take \(\gamma=0.01\). Retain a site if for some \(j\ge 2h\) with \(h\ge k(M)\) one has
\[
                 R_j(i)\le C,\qquad U_h(i)<e^{\gamma h}. \tag{6}
\]
Then the signed cancellation conclusion (2) and its word version hold. The retained sites can also be the union of this selection and (1). No estimate on \(I(T_j,h)\) is required for the new selection.

First assume canonical nonergodicity. The following return estimate follows from the marked component dimension calculation in recurrences.md, or directly as follows. Choose \(r<r_*\) and \(\eta>0\) so that \(r-\eta>\log(3/2)+\gamma\). For a component \(e\), use the true label word \(B_h(e)\) as a fixed target and take all good short types whose prediction is within \(2\xi h\) of it. Just as in (4) and its Hamming ball estimate, the set of such marked addresses has cardinality at most \(D_h e^{-rh}\) for sufficiently small \(\xi\). Almost surely under \(\rho\), the marked address eventually lies in this set for its own component. Conditional on \(e\), the probability of hitting a member with component probability below \(e^{(r-\eta)h}/D_h\) is at most \(e^{-\eta h}\) by counting. Thus by summability, for almost every canonical sample \(x\) with component \(e\), eventually
\[
                         e[z_h=z_h(x)]\ge e^{(r-\eta)h}/D_h.
\]
In each such ergodic law, given membership in an address class of probability \(p\), the expected lag to the \(m\)th future return to that class is \(m/p\). This is Kac's return formula followed by invariance of the induced return map. With \(m=\lceil e^{\gamma h}\rceil\), the probability of lag at least \(2^h\), restricted to classes satisfying the displayed lower bound, is at most \(mD_h e^{-(r-\eta)h}/2^h\). This is summable by the choice of \(r,\eta\). Hence \(U_h\ge e^{\gamma h}\) eventually almost surely.

To implement the first-height stopping argument, at height \(j\) allow a pair \(j,h\) to qualify provisionally if either the forward \(2^h\)-window meets the right boundary of its \(j\)-tile before it is read completely, or it is contained there and the local count is small. In the latter case the \(j\)-address determines every required \(h\)-address. The provisional predicate is thus available at height \(j\) and includes all true successes. The canonical probability of a boundary exception is at most \(2^h q^{-j}\), summable over \(h\ge1,\ j\ge2h\) because \(2/q^2<1\). The probability of any provisional success with \(h\ge k(M)\) tends to zero. Applying the stopped domination to these provisional events shows that the true retained mass tends to zero in the nonergodic case.

In the ergodic case the provisional selection, using the density cap also, gives (5) as an upper bound on the true selected submeasure. For stationarity use the true predicate. The value \(U_h(i)\) is constant as \(i\) moves within one \(h\)-tile. Indeed equal addresses occur precisely at the same offsets of other copies of this same type. Their displacements relative to \(i\) do not change until the next tile. Thus the membership boundaries of (6) are contained in the union of boundaries for the individual \(R_j\) tests and the individual \(U_h\) tests. Each height needs to be counted only once, even if it occurs in many permitted pairs. The earlier boundary estimate is still \(o(M)\), and the stationary domination argument completes the proof. The union with (1) uses the same provisional bound and the union of the boundary sets.

This variant still leaves open the possibility that most sites have many short returns and large local entropy deficits simultaneously, even when the global address ratios are bounded.

## The high-deficit end for the digit alone

There are two further alternatives for retaining sites if only the digit conclusion (2) is sought. Fix any function \(u(h)\ge0\) tending to zero. At a site with \(R_j(i)\le C\) allow **either** of the following at some \(k(M)\le h\le j\):
\[
 \frac{\log |T_h(i)|}{h}\le\log q+u(h),
 \qquad\text{or}\qquad
 \frac{I(T_j(i),h)}h\ge\log2-u(h).
 \tag{7}
\]
One can take the union with (1) and (6). Thus the intermediate entropy deficits and rapid tile growth are the remaining concern for this enlarged test.

Here is the proof. As before let \(\sigma\) denote the distribution of horizontal components \(e\) under \(\rho\), with mean digit \(m(e)\). Put \(g=m/q\) and \(J=\int g\log g\,d\sigma\). Then \(J\ge0\), with equality precisely when all but a null set of components have mean \(q\). Almost surely,
\[
                  \frac1h\log |T_h|\ \longrightarrow\ \log q+J .
 \tag{8}
\]

For a direct proof let \(m_l(x)\) be the mean digit of the enclosing \(l\)-tile. Under \(\rho\), \(m_l(x)\to m(e(x))\) almost surely by the within-tile reverse martingale. Each fixed cut survives to height \(l\) with probability \(q^{-l}\), so the within-tile relations exhaust the horizontal orbit almost surely. The same convergence holds under the equivalent marked law \(\widehat\rho\). Successive length ratios at expansion steps give exactly
\[
 \log |T_h(x)|=\sum_{i=1}^h\log m_{h-i}(\Phi^i x).
\]
For a fixed \(s\) bound the errors in replacing the summands by \(\log m(e(\Phi^i x))\) using the supremum of the absolute error over \(l\ge s\), except for at most \(s\) final terms. Under \(\widehat\rho\) the vertical shift is ergodic, and these bounded suprema tend to zero almost surely as \(s\to\infty\). Taking the two limits in that order proves (8) since the mean of \(\log m(e)\) under \(\widehat\rho\) is \(\int g\log m\,d\sigma=\log q+J\).

At a uniform site in a fixed \(j\)-tile, conditional on its \(h\)-type the offset is uniform, so the short-address entropy is at least the conditional average of \(\log |T_h|\). Consequently
\[
 \frac{I(T_j,h)}h
 \le \log3+\frac{\log2}h
        -\mathbb E_\rho\!\left[\frac{\log |T_h|}{h}\ \middle|\ \mathcal F_j\right].
\]
The conditional expectation tends to \(\log q+J\) almost surely uniformly for \(j\ge h\): apply the reverse martingale theorem to the bounded decreasing envelopes of the absolute error in (8), as in the proof of (3). This proves
\[
 \limsup_{h\to\infty}\sup_{j\ge h} I(T_j,h)/h\le\log2-J .
\]
If \(J>0\), both predicates of (7) therefore fail eventually, simultaneously at all the indicated heights, under \(\rho\). Stopped domination makes their retained mass tend to zero. In this case \(\rho\) is nonergodic, so the earlier selections have vanishing mass as well.

If \(J=0\), the stopped domination and boundary arguments from (5) still hold. In particular the extra length test is constant on each \(h\)-tile. Every limit of the selected submeasures is stationary and dominated by \(C\rho\). Its density is invariant and the component mean is \(q\) almost surely, so its signed digit integral is zero. This proves (2) with the enlargement. The last reasoning does not require every component to have the same word frequencies.

### A single length test with bounded global collisions

For \(M=D_H\), use the collision bound \(B_H=D_H^{-1}\sum_z n_H(z)^2\). Suppose \(B_H\le B<\infty\) on a set of heights with gaps at most \(b\). Then for any \(h=h(H)\le H\) tending to infinity on that set,
\[
 \frac1{D_H}\sum_{i<D_H}
      \frac{\log(|T_h(i)|/q^h)}h \longrightarrow J .
 \tag{9}
\]
Indeed the empirical marked law has squared density norm at most \(B\) on the uniform \(H\)-address space. The bounded variables on the left converge to \(J\) in canonical mean square by (8), and Cauchy–Schwarz transfers this convergence. Even a positive fraction of sites meeting the first inequality of (7) on just one unbounded subsequence of these heights forces \(J=0\) by the same argument.

More quantitatively,
\[
 \limsup_{M\to\infty}
 \left|\frac1M\sum_{i<M}(2W_i-3)\right|
 \le\sqrt{24(3^{2b}B-1)J}.
 \tag{10}
\]
To see this, choose the next tested \(D_H\ge M\), so the marked law up to \(M\) has squared density norm at most \(3^{2b}B\). Replace each digit sign by its average in the containing \(H\)-tile, at total normalized error at most \(2^{H+1}/M\). Under the reference table these averages have mean zero and second moment tending to \(\int(2m-3)^2d\sigma\) by within-tile averaging. Subtract one from the empirical density before Cauchy–Schwarz. Finally \(t\log t-t+1\ge(3/8)(t-1)^2\) for \(2/3\le t\le4/3\) by the lower bound on the second derivative, and \(2m-3=3(g-1)\). This proves (10).

In particular a zero lower limit of the measured quantity in (9) on the tested heights gives ordinary half-density. A subexponential upper bound on any fixed positive empirical moment of \(|T_h|/q^h\) along one such subsequence suffices by Jensen's inequality. These moment or length hypotheses are unproved.
