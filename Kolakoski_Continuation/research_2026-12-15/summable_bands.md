# A summable bound for low local repetition

15 December 2026

Write \(q=3/2,\ D_k=2\cdot3^k\). An address \(z_k\) consists of the digit and the first \(k\) trits, with a trit specifying singleton, first in a double or second in a double. Equivalently it specifies the complete oriented \(k\)-tile \(T_k\) and the offset in that tile. In an integer interval \(J\) containing the mark \(x\) put

\[
 d_k(J,x)={D_k\over |J|}\#\{y\in J:z_k(y)=z_k(x)\}.
\]

Let \(\rho\) be the canonical horizontal law and \(r\) the mean entropy of a backward choice of horizontal ergodic component, in nats. In the notation of [the half-depth theorem](../entropy/Half_Depth.md), \(r=p\log2-J_{\rm tilt}\). The earlier [parity](../background/650.md) and [sibling](../background/15.md) bounds give, in the nonergodic case,

\[
 r\ge r_0={13\over22}\left(-{5\over9}\log{5\over9}
                         -{4\over9}\log{4\over9}\right)>\log q.
 \tag{1}
\]

The strict comparison uses only the absence of triples in each row besides the structural results just cited. The proof below works for the true entropy \(r\).

## Theorem

Fix \(C<\infty\) and \(0<\theta<r\). Under \(\rho\), with the mark at zero,

\[
 \boxed{\quad
 \sum_{i\ge0}\rho\{\exists k\in[2^i,2^{i+1}),\
      \exists J\ni0,\ |J|\le e^{Ck},\ d_k(J,0)\le e^{\theta k}\}<\infty .
 \quad} \tag{2}
\]

In particular the number of dyadic bands with any such witness has **finite expectation**. The [earlier interval lemma](../entropy/Half_Depth.md) gives an almost sure exponent even for unrestricted intervals. Almost sure eventual exclusion alone need not bound the expected number of exceptional bands. Here we require an exponential ceiling on the window lengths. Every fixed exponential rate is allowed.

### A count consequence without a fixed global cap

Use any prefix \(I_N=[0,D_N)\) of \(W=221121\ldots\), or an interval of that size in any smooth hierarchy. At \(k=\lfloor N/2\rfloor\), partition it into \(D_k\)-blocks and use the block of \(x\) for the local count \(n_k(x)\). Use all of \(I_N\) for the full count \(n_N(x)\). Define

\[
 F_N={1\over D_N}\sum_{x\in I_N}
       {\mathbf1_{\{n_k(x)\le(9/8)^k\}}\over n_N(x)} .
\]

In the nonergodic alternative,

\[
 \boxed{\quad \sum_{i\ge0}\ 
  \sup_{\substack{2^i\le \lfloor N/2\rfloor<2^{i+1}\\ I_N}}
            F_N<\infty .\quad} \tag{3}
\]

The supremum allows a different hierarchy at every observation. Divergence for any sequence of these band scores proves canonical ergodicity. For instance, a fraction \(b_i\) passing with \(n_N\le M_i\) at one observation in band \(i\) suffices if \(\sum b_i/M_i=\infty\). The fraction can vanish and the cap can grow. An example is a fixed positive fraction with \(M_i=i\log(i+1)\) on every large band. A lower bound at finitely many bands supplies no such divergence.

To prove (3), take \(\log q<\theta<r_0\) and \(0<\eta<\theta-\log q\). In a marked \(N\)-tile the event of distance below \(\lceil q^N e^{-\eta k}\rceil\) from either end has canonical probability at most \(2e^{-\eta k}+2q^{-N}\), by counting the offsets of the \(2^{N+1}\) types. Else intersect the observed \(D_k\)-block with the tile. This gives an interval \(J\) containing the mark and, on a pass,

\[
 d_k(J,x)\le (9/8)^k\max(1,D_k e^{\eta k}/q^N)
          \le 2(qe^\eta)^k\le e^{\theta k}
\]

eventually. The existence of such an interval **inside the tile** is readable from the full address, although the original physical grid is not. Its canonical probability is bounded by the band event in (2) with \(C=\log6\). On any full address \(z\) the total weight \(1/n_N\) over the occurrences is at most one. Hence \(F_N\) is bounded by these same two canonical probabilities. Taking the supremum and summing proves (3).

The conclusion also holds for the following directly readable alternative to the local test. Count copies of \(z_k(x)\) inside its **whole** \(N\)-tile, using its continuation even at an endpoint. Call this count \(Z_{N,k}\). If \(Z_{N,k}\le(9/8)^k\), use the entire tile as \(J\) and the same margin estimate. The upper size bound now follows from \(2^N\le 8^k\) for \(k\ge1\). In this variant the score is exactly the canonical mass of the passing full addresses present in \(I_N\). The [joint counts](README.md) compute that score. Canonical ergodicity controls \(\rho\)-typical rows. A transfer argument is required for the prescribed row, for example the global tightness condition in the half-depth theorem.

## Proof of (2)

### Component predictions from a finite tile

Choose a ternary label \(\beta(e)\) distinguishing the children of each parent component. Use 0 for the unique child and \(\pm1\) for a complementary pair, ordered by their first differing cylinder probabilities in a fixed enumeration. Let \(B\) be the unit vector at this label for the mark's component. All norms below are Euclidean. Put

\[
 P_d=E_\rho(B\mid z_d),\qquad V_d=E_\rho\|B-P_d\|^2.
\]

Each \(P_d\) is a function of the unmarked type \(T_d\) alone. In a stationary component, translations between offsets of a fixed oriented tile preserve mass, so the offset is uniform even conditional on that component. Also \(V_d\downarrow0\), since increasing addresses recover the whole row almost surely. For \(d\le l\), \(E_\rho\|P_l-P_d\|^2=V_d-V_l\).

Write \(\Phi\) for marked run differentiation. For \(j\ge1\) the law of \(\Phi^j x\) is the digit-tilted canonical law \(\widehat\rho=(x_0/q)\rho\). The digit of \(\Phi^j x\) is read from trit \(j\) and the remaining trits are independent uniform. Thus \(P_d(\Phi^j x)\) depends on trits \(j,\ldots,j+d\). For \(j<s\), \(P_{s-j}(\Phi^j x)\) is a function of \(T_s\) alone, since undoing \(j\) integrations gives the oriented precursor tile irrespective of the marked offset.

For completeness, under \(\widehat\rho\) the component distribution is \(\tau\), stationary for the parent map. The split child weights are its mean digit divided by \(2q\), and a nonsplit has one choice. A block of \(L\) successive labels has entropy at least \(Lr\), by conditioning on its terminal parent. In reverse order the later labels and this terminal parent determine the immediate parent at each step. Its mean choice entropy is \(r\) by stationarity. These are the component and induction inputs in [the dimension calculation](../background/985.md).

### A finite predictor and a small list of short addresses

Choose a real \(u>0\) small enough that \(\theta+5u<r\). Fix \(0<\kappa<1/2\) so that
\(b(\kappa)+\kappa\log 2<u\), with \(b\) the binary entropy in nats.
Choose a fixed dyadic \(m\) sufficiently large and let \(Y\) be the unit vector for a largest coordinate of \(P_m\), breaking ties deterministically. Take \(Y_j=Y(\Phi^j x)\). The chance of disagreement with \(B\) under \(\widehat\rho\) tends to zero with \(V_m\), since the tilt is bounded by \(4/3\). Make \(m\) large enough that every block of length \(L\) of the \(Y_j,\ j\ge1\), has entropy at least \(L(r-u)\). Indeed the error flag and choice of one of two alternatives lose at most \(b(v)+v\log2\) per label when the error rate is \(v\). A further lower bound on \(m\) will be specified below.

Set \(l=k-m\). In the reference law on \(k\)-addresses, outside an event of probability \(O(e^{-c k})\), the word \((Y_1,\ldots,Y_l)\) has probability at most \(\exp(-(r-3u)k)\). To check this, retain blocks of \(L\) labels with gaps of \(m\) labels. Their trit sets are disjoint. Choose \(L\) fixed and large enough that the retained blocks have total entropy at least \((r-2u)k\) for all large \(k\). Their independent negative log probabilities are bounded on their fixed finite support. Hoeffding's inequality gives the assertion for the retained blocks, and the full word has probability at most that of its restriction. Call addresses satisfying this probability bound typical.

For **any** proposed target word \(w\) on these \(l\) labels, let \(S_{w,k}\) consist of the typical addresses within Hamming distance \(\kappa l\) of it. Counting possibilities gives

\[
 |S_{w,k}|/D_k\le \exp(-(r-4u)k). \tag{4}
\]

### Summable prediction errors across bands

This is the quantitative step. Let \(b_i=2^i\), take a fixed power of two \(K>2\) with \(K\log q>2C\), and set \(s=K b_i\). Write

\[
 R_d=\max_{m\le a\le d}\|Y-P_a\|,\qquad
 M_i={1\over2b_i}\sum_{j=1}^{2b_i}R_s(\Phi^j x).
\]

The mean of \(M_i\) is uniformly \(O(\sqrt{V_m})\). Indeed
\(\|Y-P_m\|\le\|B-P_m\|\) since \(Y\) is a nearest unit coordinate vector, and Doob's \(L^2\) inequality controls \(\max_{a\ge m}\|P_a-P_m\|\) in squared mean by \(4V_m\). The bounded digit tilt applies to both terms. Choose \(m\) large enough to have \(E M_i<\kappa/(16\sqrt 2)\) for all bands with \(s\ge m\).

We claim that \(\sum_{i:s\ge m}\operatorname{Var}_\rho M_i<\infty\). Decompose \(R_s\) into \(R_m\) and the increments \(R_{2d}-R_d\) at dyadic \(m\le d<s\). Each increment is bounded by
\(\max_{d\le a\le2d}\|P_a-P_d\|\), with squared mean at most \(4(V_d-V_{2d})\) under \(\rho\) and at most \(16(V_d-V_{2d})/3\) under the tilted law. In the average over \(j\), two copies of this increment at separation greater than \(2d\) are independent since their trit windows are disjoint. Cauchy–Schwarz on the remaining covariances gives

\[
 \sqrt{\operatorname{Var} M_i}\ \le\
 C_1\sqrt{m/b_i}
  +C_1\sum_{\substack{d=2^a\\m\le d<s}}
       \sqrt{d/b_i}\sqrt{V_d-V_{2d}}. \tag{5}
\]

The first term uses boundedness of \(R_m\). This estimate uses a triangle inequality for centered averages, so increments at different depths may be dependent. For the sum, the weights \(2^{(a-i)/2}\) over \(a<i+\log_2 K\) have bounded sum for fixed \(K\). Weighted Cauchy–Schwarz, followed by summing over \(i\) first for each \(a\), bounds the sum of squares by a constant times \(\sum_d(V_d-V_{2d})\le1\). This proves the claim.

Off events with summable band probabilities we now have \(M_i\le\kappa/(8\sqrt2)\), by Chebyshev. For \(b_i\le k<2b_i\) use the target word formed by the largest coordinates of \(P_{s-j}(\Phi^j x)\), \(1\le j\le l\). This word depends only on \(T_s\) and \(k\). A mismatch requires distance at least \(1/\sqrt2\) from the unit vector \(Y_j\). Thus the number of mismatches is at most \(2\sqrt2\,b_i M_i\le\kappa b_i/4\le\kappa l\) for every large band. The atypical-address exceptions also sum over all \(k\). Outside these two exceptions, simultaneously in the band,

\[
 z_k(x)\in S_{w(T_s,k),k}. \tag{6}
\]

### Turning small lists into a local count obstruction

The probability of a mark within \(\lceil e^{2Cb_i}\rceil\) of either end of \(T_s\) is at most \(2\lceil e^{2Cb_i}\rceil q^{-s}\), summable by the choice of \(K\). We may suppose \(C\ge0\). Outside this exception every admissible interval is in \(T_s\).

Fix \(T_s\) and \(k\). For a specified short address \(z\), choose one witnessing interval inside the tile for every occurrence satisfying the count test. A subfamily minimal for covering their union overlaps at most twice, since of three intervals through a site, the two reaching the extreme ends cover the third, or one covers both others. The total length is at most \(2|T_s|\). Hence the fraction of offsets with this address and a witness is at most \(2 e^{\theta k}/D_k\). Sum over the fixed list in (6) and use (4). Under the uniform conditional offset law the probability of a witness together with (6) is at most \(2e^{-(r-4u-\theta)k}\). Summing over \(k\) and adding the summable exceptions proves (2).

No convergence rate for \(V_d\) was used. The argument only controls the sum of the band probabilities. It supplies neither a computable small bound for their tail nor a proof that the empirical scores diverge.
