# What several top rows reveal about the same list of colors

16 December 2026 · Proposed proof for review

Prescribe a two-sided top row \(y\) from the canonical law. Integrate \(h\) times, choosing the new run color at the image of the original cut before site zero. Group the \(2^h\) lists of colors according to the horizontal ergodic component of the resulting row. Now do this on several different top rows, using **the same color lists** each time. How much more does the joint classification distinguish?

At a typical list for the length-weighted experiment, the additional information is sublinear in \(h\), for any fixed finite number of rows. There is a corresponding dimension result when the whole infinite sequence of components is revealed. The proofs use the vertical Bernoulli description. No rate of horizontal mixing is required.

## 1. The experiments and results

Use the [component notation](../background/985.md). The canonical law is \(\rho\), its distribution of horizontal ergodic components is \(\sigma\), and \(\tau(de)=\lambda(e)\sigma(de)/q\) with \(\lambda(e)\) the mean digit and \(q=3/2\). Under \(\tau\) the run parent map \(D\) is exact. Write
\[
 p=\tau\{e:\text{the parent }e\text{ has two ergodic children}\},
 \quad J=\int\log(\lambda/q)\,d\tau,\quad r=p\log2-J .
\]
The entropy of \(D\) is \(r\) in nats. At each split label the two complementary children 0 and 1 by a fixed measurable rule, for instance by the first cylinder probability on which they differ. Label a unique child by \(*\). Write \(B(e)\) for this label of a child.

For a list \(\omega\), let \(e_i(y,\omega)\) be the component after \(i\) integrations. Set \(e_0=e(y)\). Put
\[
       b_i(y,\omega)=B(e_i(y,\omega)),\quad i\ge1 .
\]
For a fixed \(y\), equality of the first \(h\) labels is equivalent to equality of the component at height \(h\). Indeed the parent and label determine the child, and the terminal component determines its whole ancestry.

These definitions hold for \(y\) in one common set of full \(\rho\)-measure, for **every finite list**. To see this, a generic row integrated with either color at the cut has a generic child almost surely. At run starts this is the two-point extension in which the color toggles at each step. In the split case the two starting colors are in different ergodic graphs and in the nonsplit case they give the same component. Each choice has positive weight. The integration from the cut has law absolutely continuous with respect to the canonical row law when averaged over a canonical driver, by run induction. Discard the exceptional sets for all finite lists and all shifts.

Let \(O^h_y(\omega)\) denote this class of \(h\)-bit prefixes. We use the binary boundary metric with a cylinder of length \(h\) having diameter \(2^{-h}\). For \(a=1,2\), the [length-weighted color law](tilted_path.md) from seed \(a\) is
\[
 Q_a[\omega_1\ldots\omega_h]=\frac{L_{h+1}(a,\omega)}{a\,3^h}.
\]
Here \(L_{h+1}\) is the length after the next integration, independent of the unrecorded last color. The expansion of 1 is a prefix of that of 2, so \(Q_1\le 2Q_2\).

**Theorem 1.** There is a full-measure set \(Y\) of top rows such that for **any** finite collection \(y^1,\ldots,y^k\in Y\), the following hold for \(Q_1\)-almost every \(\omega\). Let \(C_h=\bigcap_{i=1}^k O^h_{y^i}(\omega)\), also regarded as a union of cylinders.
\[
 \boxed{\quad
   \lim_h\frac{\log_2|C_h|}{h}=1-p,\qquad
   \lim_h\frac{-\log Q_1(C_h)}{h}=r .\quad}                         \tag{1}
\]
Each individual class has the same exponents. If all the rows start at a 2, one may use \(Q_2\) throughout. Repeated rows or different shifts of one typical row are permitted. No independence among the rows is assumed.

**Theorem 2.** For a fixed \(y\in Y\), condition \(Q_{y_0}\) on the entire sequence \(b_i(y,\omega)\). The conditional measures are almost surely exact dimensional of dimension \(1-p\). The same is true under \(Q_1\) for either initial digit.

For a nonempty **countable** collection in \(Y\), use \(Q_1\), or \(Q_2\) if all initial digits are 2. For almost every \(\omega\), the set of \(\psi\) satisfying, for each \(y\) in the collection,
\[
 \lim_{h\to\infty}\frac1h
          \#\{1\le j\le h:b_j(y,\omega)\ne b_j(y,\psi)\}=0          \tag{2}
\]
has Hausdorff dimension exactly \(1-p\). This last conclusion allows a zero-density set of disagreements. Equation (1) concerns exact equality at finite horizons. We make no interchange of those two conditions.

Under nonergodicity the [sibling bound](../background/15.md) gives \(1-p<0.40001\). Thus the classes would be small compared with the full cube, yet every finite intersection in (1) would keep the entire exponential size of one class. These are restrictions on the possible ergodic decompositions of \(\rho\).

## 2. A common label sequence to within density zero

Use the [two-sided trit construction](tilted_path.md#a-representation-by-trits). Let \(t_i,\ i\in\mathbb Z\), be independent uniform trits, and let \(A\) take the values \(1,2,2\) on them. At vertical time \(j\) the marked row \(x_j\) has digit \(A(t_j)\) and ancestral trits \(t_{j-1},t_{j-2},\ldots\). Its marginal has density relative to \(\rho\) equal to the digit at the mark divided by \(q\). The component \(E_j=e(x_j)\) has law \(\tau\).

Given the top marked row \(y=x_0\) at time zero, the incoming trits \(t_0,t_1,\ldots\) have the ordinary product law conditional on \(A(t_0)=y_0\). They determine \(\omega\) with law \(Q_{y_0}\). Moving the mark inside the successive expansions only shifts the rows. Thus \(E_i=e_i(y,\omega)\) for every \(i\ge0\). By the [single-path theorem](tilted_path.md) or directly by the ergodic theorem for these trits, the fraction of stars tends to \(1-p\) and
\[
              -h^{-1}\log Q_{y_0}[\omega_1\ldots\omega_h]
                         \longrightarrow \log2-J.                \tag{3}
\]
In (3) the growth rate of the length is \(\chi=\log q+J\).

Here are two ways of comparing rows. With matching initial digits we can use the very same forward trits. Once \(j\) sites of vertical time have elapsed the two marked rows agree on the digit and \(j\) nearest trits. For any fixed finite-valued measurable label of a marked row, approximation by a function of those first few coordinates and the ergodic theorem show that the two label sequences agree except at density zero. For use with rows chosen separately from a single set \(Y\), and across **different** initial digits, we give the following more precise argument.

Let \(f\) be a bounded continuous function on the compact space of stationary row laws, and let \(V_j^a\) be the periodic empirical law of the \(j\)-fold expansion of seed \(a\) at the indicated colors. The [moving-tile proof](tilted_path.md#proof-of-theorem-1) gives
\[
 \frac1h\sum_{j\le h}|f(V_j^{y_0})-f(e_j(y,\omega))|
                       \longrightarrow0\quad Q_{y_0}\text{-a.s.}  \tag{4}
\]
This is a statement for almost every fixed \(y\), by Fubini. We need the common reference \(V_j^1\) also for rows starting at 2 under \(Q_1\).

To justify the replacement, weight the two-sided trit experiment at the top digit 2 by restricting the forward construction to the first child of its first double. This selects the prefix corresponding to integrating seed 1 at exactly the same colors. More explicitly, condition on the trit \(t_0\) selecting that first child. The next entering color is \(A(t_1)\), and the remaining integrations at the original left cut are unchanged. This gives exactly \(Q_1\) on the lists, since it is the forward construction for seed 1. At time \(j\) the mark lies in the \(j\)-fold expansion of that single 1. Its output is a subinterval of the expansion of the 2 and contains the mark.

For clarity, the smaller interval in this coupling is a whole \((j-1)\)-tile at \(x_j\), since its first output was one letter. The moving-tile proof applies with depth \(j-1\) as well as \(j\). In detail the error for every depth \(m\ge M\) at a fixed mark is bounded by the supremum of the errors over such \(m\), which tends to zero almost surely as \(M\to\infty\) by the horizontal ergodic theorem on the two sides. The vertical ergodic theorem applies to this bounded supremum and the resulting almost sure statement survives conditioning on \(t_0\). This proves (4) with the common reference \(V_j^1\).

Approximate the three indicators of the label \(B\) in \(L^1(\tau)\) by sequences of continuous functions. By the vertical ergodic theorem the mean approximation errors along the \(e_j\) converge to their integrals. Intersect the full-measure sets for this countable family and for (4). Comparing through the common references and letting the approximation errors tend to zero gives, for any two of the chosen rows,
\[
  \#\{j\le h:b_j(y,\omega)\ne b_j(z,\omega)\}=o(h).                 \tag{5}
\]
It is essential here that the comparison works for any fixed finite-valued measurable function of the **component**. Continuity of the map from a mark to its component is not assumed. The time average in (5) is used in a [bound on products of groups](orbit_products.md).

## 3. Conditioning on every component

We supply the entropy details because conditioning just on the terminal component at each successive horizon could leave a different limit.

Under the two-sided trits let \(\mathcal E\) be the sigma field of all \(E_j,\ j\in\mathbb Z\). This stationary process has entropy \(r\). It is the natural extension of the component endomorphism, since \(D E_j=E_{j-1}\). The conditional entropy in nats satisfies
\[
           H(t_0\mid t_{<0},\mathcal E)=\log3-r .                   \tag{6}
\]
One direct verification takes a finite partition of the component space with names \(R_j\). The rate of \(H(t_{[0,n)}\mid R_{[0,n)})\) is \(\log3-h(R)\). Indeed the \(R\) process is a factor of the trits, so that \(H(R_{[0,n)}\mid t_{[0,n)})=o(n)\), by approximating one name from a fixed finite trit window and then omitting the two ends. Chain expansion gives the lower bound \(n H(t_0\mid t_{<0},R_{\mathbb Z})\) on that block conditional entropy. In the other direction, outside two end intervals of length \(m\), each chain term is at most \(H(t_0\mid t_{[-m,0)},R_{[-m,m]})\). Let \(n\), then \(m\), tend to infinity. Increasing the finite partitions to a generator of the component sigma field gives (6).

Condition on \(\mathcal E\) and the trit past \(t_{<0}\). By the chain rule the negative log conditional probability of the sampled \(t_0,\ldots,t_h\) is the sum of \(h+1\) translates of the one-step conditional information. Its mean per step tends to (6) by the ergodic theorem. Adding \(A(t_0)\) to the conditioning changes this by only a finite random constant. The conditioning now amounts to the actual top row \(y\) and its sequence of child labels. The earlier components are already determined by the top row. Thus the limit holds almost everywhere also in this disintegration.

For a specified \(h\)-bit color prefix at a fixed top digit there are exactly \(L_{h+1}\) compatible trit words of length \(h+1\). This is the [offset bijection](ray_offsets.md). Under any additional conditioning, except on an event of probability at most \(e^{-\epsilon h}\), the sampled trit word has conditional probability given this color prefix at least \(e^{-\epsilon h}/L_{h+1}\). Sum over the possible words for each prefix to see the bound. Consequently the negative log probability of the sampled color prefix, conditional on \(y\) and **all** the labels, has lower rate at least
\[
                   \log3-r-\chi=(1-p)\log2.                       \tag{7}
\]
Use Borel–Cantelli and let \(\epsilon\) decrease to zero.

Conversely the number of colors compatible with the first \(h\) labels is exactly \(2^{s_h}\), where \(s_h\) is the number of stars. At each star we have either color, and at each other step exactly one. The required continuation rule holds at every finite list. Thus the upper rate is at most \((1-p)\log2\), by the same counting bound for a sampled point. This proves the exact dimension in Theorem 2. If \(y_0=2\), replacing \(Q_2\) by \(Q_1\) preserves almost sure statements and the conditional dimension. Indeed the conditional laws are absolutely continuous on almost every fiber for the new distribution. The ratios on the increasing cylinder partitions converge almost surely under the new law to a finite positive density. The same argument transfers (3).

## 4. Intersections and information

We may take \(Y\) common to all preceding assertions by dropping null sets for a countable collection of tests. We may also intersect its shifts. For any specified collection of rows, take the list law \(Q\) authorized in the statement. For the first row disintegrate \(Q\) over its full label sequence and let \(\mu\) be a typical conditional law. By (5), for \(\mu\)-almost every list the label strings on the remaining rows agree in density with the fixed first string. The set in (2) therefore has full \(\mu\)-measure for a typical choice of \(\omega\), giving the dimension lower bound. The upper bound follows by considering just the first row. Within Hamming distance \(\epsilon h\) of its length-\(h\) string there are at most
\[
                       \sum_{j\le\epsilon h}{h\choose j}2^j
\]
strings. Its log divided by \(h\) tends to zero as \(\epsilon\downarrow0\) in the upper-limit sense. Each string allows at most \(2^{s_h+\epsilon h}\) prefixes. Taking the countable union over the starting height of the distance bound and sending \(\epsilon\) to zero proves the upper bound in Theorem 2.

For (1) we work with a fixed finite number of rows. Write \(d=(1-p)\log2\). Under \(\mu\), for any \(\delta>0\) and sufficiently small \(\epsilon\), eventually the joint labels fall in a family of at most \(e^{\delta h}\) possibilities, by the preceding Hamming estimate. A sampled prefix eventually has \(\mu\)-mass at most \(e^{-(d-\delta)h}\) by (7). The mass of such prefixes in cells of size less than \(e^{(d-3\delta)h}\) within this family is at most \(e^{-\delta h}\). Borel–Cantelli proves the cardinality lower bound. The upper bound uses the first row alone.

To check the mass assertion, the label process has entropy at most \(r\), being a factor of the stationary component process. By the Shannon–McMillan–Breiman theorem its first \(h\) labels lie eventually in a deterministic family of size at most \(e^{(r+\delta)h}\) almost surely. This property passes to almost every top row and then to \(Q\). By (5) the joint labels in the finite collection therefore lie eventually in a family of size at most \(e^{(r+2\delta)h}\). This gives the upper rate for negative log mass by summable counting.

For the lower rate, an individual sampled prefix has \(Q\)-mass at most \(e^{-(\log2-J-\delta)h}\) eventually by (3). Its joint cell has size at most \(e^{(d+\delta)h}\) eventually. Among all cells, at most \(e^{(r-3\delta)h}\) have mass greater than \(e^{-(r-3\delta)h}\). The probability of landing in such a cell while satisfying the two previous bounds is at most \(e^{-\delta h}\) because \(\log2-J-d=r\). This proves (1).

The argument controls shared information on different driver rows. It does not supply the asymptotic value of \(p\) and does not treat the prescribed list with every color equal to 2.
