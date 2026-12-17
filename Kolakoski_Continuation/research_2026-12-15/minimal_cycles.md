# Minimal sets that return under run differentiation

16 December 2026 · Proposed proof for review

A minimal set of rows is a nonempty closed shift-invariant set of bilateral sequences with no smaller such set. Equivalently each of its words occurs with bounded gaps throughout the set. Use the smooth alphabet \(\{1,2\}\), with run lengths again in that alphabet at every derivative. Let \(X_W\) be the bilateral hull of \(W=221121\ldots\). We may work inside \(X_W\) or in the full bilateral smooth space \(X\). For a subshift \(Y\) let \(\partial Y\) be the set of its run-length rows, reading from a run start. A **minimal cycle** consists of minimal subshifts
\[
             Y_0,\ldots,Y_{s-1},\qquad \partial Y_{i+1}=Y_i
                          \quad(i\bmod s).                         \tag{1}
\]
No assumption of unique ergodicity is made. Differentiation preserves minimality by inducing at the clopen set of starts and then taking a continuous factor.

Put \(q=3/2\), \(S(n)=\sum_{j<n}W_j\). The largest normalized error over all translated intervals of length \(m\) is
\[
          B_t(m)=\sup_{p\ge0}
             \left|q^{-t}\big(S^t(p+m)-S^t(p)\big)-m\right|.
\]

**Theorem 1.** A minimal cycle inside \(X_W\) has one of the following two consequences.

* Every \(Y_i\) is the full smooth space. In particular the full smooth space is minimal and every smooth word occurs with bounded gaps in \(W\).
* There is a real algebraic number \(r\in(1,2)\), different from \(q\), such that
  \[
                  \boxed{\qquad B_t(m)\ \ge\
                            m\left|(r/q)^t-1\right|
                            \quad(m,t\ge1).\qquad}                  \tag{2}
  \]
  For an integer \(0\le b\le\lfloor s/2\rfloor\), the number \(2^b r^s\) is a Perron number, meaning a real algebraic integer larger than one strictly dominating its other conjugates in modulus. In particular if \(r^s\) is rational its reduced denominator divides \(2^b\).

The alternatives describe the cycle. No frequency assertion is made for the full minimal case without additional assumptions. The bound also holds in the second case with \(K=1W\), since its positive-index intervals reproduce those in \(W\).

A useful consequence is that if \(B_t(m)=o(m)\) for **any one fixed** \(t\), and there are only finitely many minimal subshifts in \(X_W\), then every smooth word occurs with bounded gaps in \(W\). The finite-set hypothesis here concerns minimal subshifts, even ones with infinitely many ergodic laws. Without it, every minimal subshift must be nonperiodic under differentiation unless the full conclusion holds. A conclusion about a single growing prefix would require a different argument.

## 1. The two possibilities at a step

Let \(H\) denote horizontal shift and \(J\) complementation. For \(x\in Y_i\) consider its two possible integrations at a marked run start. Keep only those lying in \(Y_{i+1}\). There is at least one by (1). If both occur for one input, \(Y_{i+1}\cap JY_{i+1}\) is a nonempty closed invariant set. Minimality forces \(JY_{i+1}=Y_{i+1}\), so both choices occur for **every** input. Call this a free step. Otherwise the entering color is uniquely determined and is continuous by compactness. Moving the parent mark by one site flips this color.

The latter color is determined by a long enough window to the **right** of the parent mark. Indeed a centered window of radius \(a\) determines it by continuity. Evaluate it \(a\) sites later and flip back according to the parity of \(a\). Choose one common right window length \(L\ge4\) valid at all determined steps.

An equivalent description uses a continuous parity factor, a map \(c:Y_i\to\mathbb F_2\) with \(c(Hx)=c(x)+1\). The determined case supplies such a map. In the free case the induced system on starts of \(Y_{i+1}\) is
\[
                      (x,j)\longmapsto(Hx,j+1),
                   \qquad (x,j)\in Y_i\times\mathbb F_2 .
\]
It is minimal, so there is no such map on \(Y_i\), since \(c(x)+j\) would be nonconstant and invariant.

Let \(b\) count the free steps. **If two consecutive steps are free, all steps are free.** To prove it take \(Y_i\) symmetric under complement with the step out of \(Y_i\) free. There is no continuous parity factor on \(Y_i\). Write \(u(x)=x_0\bmod 2\). Neither \(u\) nor \(u+1\) is a continuous coboundary modulo two on \(Y_i\). If one were, complementation would supply the other and addition would give the forbidden parity factor.

If \(Y_{i+1}\) had a parity factor, its restriction \(v(x,j)\) at run starts would satisfy
\[
                       v(Hx,j+1)+v(x,j)=u(x).
\]
The sum of its two sheet values is continuous and invariant on \(Y_i\), hence constant, say \(a\). Writing \(v(x,j)=w(x)+aj\) shows \(u+a=w\circ H+w\), impossible. Therefore the next step must be free. This propagates all the way around (1). The argument is a topological version of [the ergodic parity argument](law_atoms.md).

In the all-free case every finite sequence of orientations is allowed at a mark of digit 2. Every \(Y_i\) contains this digit, since no triples occur. These expansions contain every smooth word. For example, by the positive cylinder probabilities of the [canonical law](complexity.md), every smooth word occurs inside a single complete tile at some height. Indeed the chance that a fixed window crosses a cut tends to zero with the height. A tile starting from digit 1 is a prefix of the tile using digit 2 and the same orientations. This proves \(Y_i=X\) for all \(i\). If \(X_W=X\) is minimal, an unbounded sequence of gaps in \(W\) avoiding one word would give a bilateral limit in \(X_W\) avoiding it, which is impossible. Otherwise free steps are isolated, so \(b\le\lfloor s/2\rfloor\).

## 2. A distinguished cycle of probabilities

At each step use the determined orientation or choose the two orientations with equal probability. For a horizontal invariant measure \(\mu\) on \(Y_i\), expand the marked row in that orientation, then place a unit contribution at every site of the run of its original digit \(x_0\). The resulting unnormalized measure \(T_i\mu\) is horizontal invariant on \(Y_{i+1}\). Moving the mark forward one run preserves the marked-start law, so the boundary terms of a one-site shift cancel. This positive linear operator is weakly continuous, by the finite orientation rule. It has mass \(\int x_0\,d\mu\).

Compose one full turn and normalize by total mass. This is a continuous self-map of the nonempty compact convex space of horizontal probabilities on \(Y_0\). The Schauder fixed point theorem gives a fixed probability. By proceeding one step at a time we obtain
\[
       T_i\mu_i=r_i\mu_{i+1},\qquad r_i=\int x_0\,d\mu_i,\qquad
       R=\prod_{i=0}^{s-1} r_i,\qquad r=R^{1/s}.                    \tag{3}
\]
Every \(\mu_i\) has full support by minimality, and \(1<r_i<2\). These are probabilities chosen using the rule above. Uniqueness among **all** horizontal probabilities is not needed.

## 3. An integer matrix and its dominant eigenvalue

At level \(i\) use the alphabet of length-\(L\) words in \(Y_i\). Given one such word starting with digit \(a\), integrate it with an allowed first color and list the \(a\) length-\(L\) windows beginning in its first run. There are enough letters because the whole image has length at least \(a+L-1\). Let \(M_i\) count these windows in columns, **summing** over the two color choices at a free step. This is an integer matrix. If \(v_i\) is the probability vector of the windows under \(\mu_i\), then
\[
                 M_i v_i=2^{b_i} r_i v_{i+1},
            \qquad b_i={\bf1}_{\text{step }i\text{ is free}}.
\]
The matrices may be rectangular. The product \(M=M_{s-1}\cdots M_0\) is square and has the strictly positive eigenvector \(v_0\) of eigenvalue \(\gamma=2^bR\). Thus \(\gamma\) is its spectral radius, by conjugating to constant row sum.

For clarity, a column of \(M^h\) counts the windows in the descendants of one marked digit over all allowed orientation lists of length \(sh\). Even at a free step the color is chosen **once** at the mark of the whole row. Moving to another site changes it by a prescribed parity. As the two global possibilities are summed, the two local possibilities are therefore counted once each at that site. Linearity of counting now proves the column interpretation by induction. The windows always arise from actual lifts of the containing row.

For a state starting with 2, the marked tile grows uniformly to infinity with \(h\). After the first step there are two equal letters, then both digits occur and growth follows from absence of triples. By minimality every sufficiently long word contains every length-\(L\) state. Thus from **any** state starting with 2 every state is reached at all sufficiently large powers. The strongly connected component containing the 2-states is primitive. Every other component has no path to a 2-state. All trajectories from it retain initial digit 1 and hence have only one marked descendant at every step, with multiplicity at most \(2^b\) per period. Its spectral radius is at most \(2^b<\gamma\). Perron–Frobenius gives simplicity and strict dominance for \(\gamma\).

This proves the arithmetic assertion. In the nonfree case \(r=q\) would give \(\gamma=3^s/2^{s-b}\), a nonintegral rational algebraic integer. It is therefore excluded. The cycle of probabilities using the stated orientation rule is in fact unique. Apply the same argument with arbitrarily large \(L\). Simplicity fixes the normalized vector at each length, and its probabilities determine the law. Its cylinder probabilities and the \(r_i\) belong to \(\mathbb Q(\gamma)\), by solving the eigenvector equations with rational coefficients over that field.

## 4. A bound for every interval length

Take \(m\) letters at a typical mark under \(\mu_i\), integrating for \(t\) steps using the rule of §2. The expected number of sites descending from the first letter is
\[
                        r_i r_{i+1}\cdots r_{i+t-1}.
\]
This is the mass of the composed operator in (3), with the same global choice argument as for the matrix product. Every other letter in the interval has the same expected number of descendants, by moving the mark and transporting the colors. Thus the expected output length is \(m\) times the product.

Each such finite expansion can be copied to a genuine interval of \(W\) with all its intermediate cuts. Indeed at fixed depth one reads the complete runs and the successive start conditions from a finite collar in the last row. This collar occurs inside \(W\), and differentiating it there recovers the prescribed interval. Consequently each of the \(s\) products, divided by \(q^t\), differs from 1 by at most \(B_t(m)/m\). Their geometric mean is \((r/q)^t\), proving (2).

## 5. When is there a cycle?

The set of minimal subsystems of \(X_W\) is nonempty. If it is finite, differentiation maps it to itself, giving a cycle. More generally it suffices that some minimal subsystem have a **countable compact** forward orbit closure in the space of subshifts consisting entirely of minimal subsystems. In that space convergence means agreement of the finite word lists through each fixed length eventually. Differentiation is continuous because reading a fixed number of complete runs uses a bounded window. A compact forward orbit closure carries an invariant probability by averaging, and on a countable set a positive-mass atom must return to itself. Countability alone does not give compactness of the minimal subsystems.

If there are only finitely many horizontal ergodic probabilities in \(X_W\), there are only finitely many minimal subshifts, since each supports a probability and distinct minimal subshifts are disjoint. If in addition \(B_t(m)=o(m)\) at one fixed height, the full smooth space is minimal by the theorem and the canonical law is the only horizontal probability by [the finite-law argument](law_cycles.md). Thus in this case every word has its canonical frequency uniformly on long intervals.

A [two-step power bound](two_iterations.md) has consequences even without a minimal cycle. The obstruction here applies at every fixed number of steps and requires no power rate.
