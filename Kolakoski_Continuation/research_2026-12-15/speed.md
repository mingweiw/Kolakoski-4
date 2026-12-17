# Growth of actual prefix lengths and the equality case

15 December 2026

This approach to ordinary half-density uses the sizes of complete expansions in the prescribed word. It gives a test with **no short-block repetition count**. A key issue is what happens when actual growth attains the largest speed permitted by the canonical law. At equality, an entropy identity forces the same prefix law at almost every intermediate scale. This is a conditional result. The required asymptotic counts remain open.

## A test on the two-start word

Write \(W=221121\ldots\), \(S(n)=\sum_{i<n}W_i\), \(q=3/2\), \(D_N=2\cdot3^N\). The superscript on \(S\) denotes iteration. Take the first \(D_N\) sites and define
\[
 t_N=\max\{i:S^N(i)\le D_N\},\qquad M_N=S^N(t_N).
\]
The complete \(N\)-tiles have lengths \(L_i=S^N(i+1)-S^N(i)\), \(0\le i<t_N\). Thus \(\sum L_i=M_N\). The final partial tile discarded here has fewer than \(2^N\) sites.

Keep the archive's [global hypothesis (G)](../entropy/Half_Depth.md). At a uniformly sampled site among the first \(D_N\), the number of copies of its full \(N\)-address in that prefix is tight. A full address is the raw digit and the first \(N\) trits giving the successive positions within runs. A bounded mean multiplicity suffices.

For the two additional observations use
\[
 \begin{split}
 O_N&=\sum_{i<t_N}\min\left(\frac{L_i}{M_N},\frac1{t_N}\right),\\
 m_j&=S^j(t_N),\qquad 0\le j\le N,\\
 H_N&=\frac1N\#\{0\le j<N:2m_{j+1}\le3m_j\}.
 \end{split}
\]
Here \(O_N\) is the overlap of sampling by physical length and sampling uniformly by tile. Equivalently it is one minus their total variation distance. The test in \(H_N\) says the prefix of length \(m_j\) has at most as many twos as ones. It only uses signs.

**Theorem 1.** Under (G), a sufficient further condition for ordinary half-density in \(W\) and \(1W\) is
\[
 \boxed{\quad \limsup_{N\to\infty}\min(O_N,H_N)>0 .\quad} \tag{1}
\]
For \(H_N\) one can instead count ratios \(m_{j+1}/m_j\le q+o(1)\). One may replace the overlap requirement by
\[
 \log\left(\frac{t_N\sum_{i<t_N}L_i^2}{M_N^2}\right)=o(N)
 \tag{2}
\]
on the **same** sequence of \(N\) on which \(H_N\) is bounded below. In (2) the quantity inside the log is one plus the squared coefficient of variation of the complete tile lengths.

Even the signs can be dispensed with given a lower-tail test on the counts of **pairs** of addresses, stated below. The conclusion here is about the ordinary digit mean. It does not assert ergodicity or all word frequencies.

## Canonical inputs

Use the notation of [the component entropy proof](../background/985.md). Let \(\rho\) be the canonical stationary law of the bilateral smooth shift, \(\sigma\) its distribution of horizontal ergodic laws \(e\), and \(\partial e\) the parent law at run starts. Set
\[
 \lambda(e)=1+e[2],\quad g(e)=\lambda(e)/q,\quad
 d\tau=g\,d\sigma,\quad J=\int\log g\,d\tau,\quad \chi=\log q+J .
\]
The parent map preserves \(\tau\) and is exact, meaning its inverse-image tail sigma field is trivial. We will use these facts from the cited proof.

* \(\partial_*\sigma=\tau\). Under \(\sigma\), given the parent, either its only child occurs or its two complementary children are equally likely. Denote this conditional expectation of child functions by \(P\). Under \(\tau\) each child probability is multiplied by \(g\) of the child. In particular \(Pg=1\).
* The intensity of run starts in child law \(e\) is \(1/\lambda(\partial e)\). The law at a start, read in run lengths, is \(\partial e\).
* At a canonical physical mark the log length of its \(N\)-tile divided by \(N\) tends to \(\chi\) almost surely.
* \(J=\int g\log g\,d\sigma\) is nonnegative. It vanishes precisely when \(e[2]=1/2\) almost surely. This follows from strict convexity and \(\int g\,d\sigma=1\).

Only the lack of triples is needed to bound \(8/9\le g\le10/9\). All logarithms here are natural.

## What global tightness supplies

Denote by \(\nu_n\) the empirical row law at a uniform site of \(W[0:n]\). One may pad negative indices arbitrarily, since they have no effect on a limiting cylinder probability. Every weak limit as \(n\to\infty\) is stationary and supported on bilateral smooth rows, by taking limits of the run hierarchies away from their initial ends.

Under (G) **every** such limit is absolutely continuous with respect to \(\rho\). Indeed for \(D_N/3\le n\le D_N\), any fixed shorter address event \(E\), and all sufficiently large \(N\),
\[
 \nu_n(E)\le3\left(\Pr_{D_N}\{n_N>B\}+B\rho(E)\right)+o(1).
 \tag{3}
\]
Here \(n_N\) is full-address multiplicity, and \(\Pr_{D_N}\) uses the full prefix. Each of the \(D_N\) addresses has canonical probability \(1/D_N\), and those counted with multiplicity at most \(B\) supply at most \(B\) sites each. An address of fixed depth is read in a finite collar. A bounded initial exception is immaterial. In the limit (3) holds on the algebra of finite addresses. Those addresses recover the entire row almost surely for every stationary law here. For example the frequency of a fixed cut still being a tile boundary at height \(k\) tends to zero by the uniform \(4/3\) expansion estimate with bounded endpoint error. Pass from the algebra to Borel events by the monotone class theorem for fixed \(B\), then let \(B\to\infty\).

A stationary absolutely continuous limit has invariant density, hence density \(f(e)\) depending only on the component. Write its law as \(\int e\, f(e)\,d\sigma(e)\). Here \(f\ge0\) and \(\int f\,d\sigma=1\). In particular, if \(J=0\), every prefix limit has two-frequency \(1/2\). This is all the transfer needed in this proof.

## Speed and rigidity along a chain of prefixes

Consider **any** sequence of long chains \(m_0,\ldots,m_b\), \(m_0\ge1,\ m_{i+1}=S(m_i),\ b\to\infty\). Under (G) one has
\[
 \limsup\frac1b\log\frac{m_b}{m_0}\le\chi . \tag{4}
\]
Moreover if the speed tends to \(\chi\), then for every \(\eta>0\)
\[
 \frac1b\#\{i<b: |m_{i+1}/m_i-e^\chi|>\eta\}\to0 .
 \tag{5}
\]
In fact the empirical distribution over \(i\) of the prefix laws \(\nu_{m_i}\) concentrates at a single stationary law. Its density \(f\) is positive almost everywhere and obeys
\[
 \boxed{\qquad f(y)=e^{-J}g(y) f(\partial y).\qquad} \tag{6}
\]
Here \(y\) denotes a horizontal ergodic component. This statement concerns a long **sequence of expansions**. It does not give convergence along all prefix lengths without the other assumptions.

### Taking a stationary limit of the chains

Choose a uniform index \(i<b\) and look at the doubly indexed list of empirical measures \((\nu_{m_{i+j}})_{j\in\mathbb Z}\), extending by arbitrary entries beyond the chain. Take a weak subsequential limit of its law, possible by compactness on the countable product of spaces of probability measures on binary rows. The resulting law \(\mathcal P\) is invariant under list shift \(\theta\), since only the endpoints change. The fraction near either endpoint vanishes. As \(S(n)\ge4n/3\) for \(W\), every coordinate is supported on prefix limits. To see the growth estimate, remove \(n\bmod3\) initial twos and use the sum of at least four in every remaining triple.

Write \(\omega=(\nu_i)_{i\in\mathbb Z}\) for a sample list, \(f_i=f_i(\omega,\cdot)\) for its component densities, and \(s_i=1+\nu_i[2]\), \(v_i=s_i/q\). Densities can be chosen jointly measurably. For example use the successive ratios of \(\nu_i\) and \(\rho\) on finite cylinder partitions, take the almost sure martingale limit and condition on the component. The mean of \(\log s_0\) under \(\mathcal P\) is the subsequential speed by telescoping. One may take subsequences on which the speeds converge.

Run induction gives
\[
                 P f_{i+1} = f_i/v_i . \tag{7}
\]
Indeed the longer prefix ends exactly at the end of the last run of the expansion of the shorter one. Counting starts with any fixed parent pattern in those runs passes to the limit, since recognition uses a finite collar and there are only bounded endpoint errors. The resulting start measure in the child, pushed to the parent, has density \(f_i/s_i\) relative to \(\sigma\). By component induction the same measure equals \(P f_{i+1}\,d\tau/\lambda=(P f_{i+1}/q)\,d\sigma\). This proves (7).

All \(f_i\) are positive almost surely under \(\mathcal P\times\tau\). Let \(Z_i=\{y:f_i(y)=0\}\). By (7), \(\partial^{-1}Z_i\subset Z_{i+1}\) up to null sets. Thus \(\tau(Z_i)\) is nondecreasing along each list, and stationarity makes it constant almost surely. The inclusions are therefore equalities modulo null sets, simultaneously for every integer \(i\). In particular \(Z_0=\partial^{-k}Z_{-k}\) for every \(k>0\). Exactness and \(\int f_0\,d\sigma=1\) give the claim.

### An entropy identity

On \(\mathcal P\times\tau\) define
\[
 R(\omega,y)=\frac{v_0 f_1(y)}{g(y) f_0(\partial y)} .
\]
By (7) this random variable has conditional mean one given \(\omega,\partial y\). The conditional probabilities under \(\tau\) contain exactly the factor \(g\) that is divided out here. Its log satisfies
\[
 \log R=\log v_0-\log g(y)+Z-Z\circ U,
 \qquad U=(\theta^{-1},\partial),\quad Z(\omega,y)=\log f_1(\omega,y).
\]
The map \(U\) preserves the product law. The positive part of \(\log R\) is integrable since \(\log^+ R\le R\). As the two leading terms are bounded, the positive part of \(Z-Z\circ U\) is integrable too. Clipping \(Z\) at \(\pm K\), the two parts of its clipped difference have equal integrals and increase to the original two parts. Thus the difference is integrable of mean zero, even if \(Z\) is not integrable.

Consequently
\[
 \boxed{\quad \chi-E_{\mathcal P}\log s_0
   = E_{\mathcal P\times\tau}(R-1-\log R)\ge0 .\quad} \tag{8}
\]
This proves (4). At equality \(R=1\) almost surely. Apply the identity at every shift of the list.

For two independently sampled lists the ratio of their \(f_0\)'s at \(y\) equals a constant depending on the lists and \(k\), times the ratio of their \(f_{-k}\)'s at \(\partial^k y\). In this quotient the \(k\) factors \(g\) cancel. For almost every pair the ratio is tail measurable and hence constant by exactness. Normalization makes it one. Thus the distribution of the time-zero law is a point mass and by stationarity all list entries coincide. Its \(s_0\) is \(e^\chi\), proving (5) by applying this to every subsequential limit. Equation (6) follows from \(R=1\). There can be only one normalized positive solution of (6), since the quotient of any two is invariant under \(\partial\). This proves the asserted uniqueness across subsequences.

## Why the tile test works

At a uniform site of the complete prefix \([0,M_N)\), let \(L\) be the enclosing \(N\)-tile length. Under (G),
\[
                    N^{-1}\log L\ \longrightarrow\ \chi
                    \quad\text{in probability}. \tag{9}
\]
Indeed \(L\) is read from the full address. The counting bound for the full prefix is \(\Pr(n_N>B)+B\rho(E_N)\) for any event \(E_N\) of that address. Apply the almost sure canonical length theorem, then let \(B\) increase. Passing to the complete prefix costs a vanishing fraction.

Put \(v_N=N^{-1}\log(M_N/t_N)\). We have
\[
 O_N=E\min(1,e^{Nv_N}/L),\qquad
 \frac{t_N\sum L_i^2}{M_N^2}=E[L/e^{Nv_N}],
\]
with the expectation at a uniform physical site. By (9), if \(v_N\le\chi-\delta\) on a subsequence for fixed \(\delta>0\), the overlap tends to zero there, and the second quantity is at least \((1-o(1))e^{N\delta/2}\). The opposite strict inequality \(v_N\ge\chi+\delta\) is impossible even by Markov, since \(E[1/L]=e^{-Nv_N}\). Thus either positive overlap bounded away from zero or (2) forces \(v_N\to\chi\) along the successful subsequence.

Apply (5) to the \(N\) expansions of \(t_N\). If \(J>0\), then \(e^\chi>q\) and \(H_N\to0\) on the same subsequence. This contradicts (1) or the version with (2). Hence \(J=0\), which proves the theorem by (3).

## An alternative using orientation pairs

Here is another way to rule out equality at \(J>0\). For \(1\le k\le N\), take the [counts \(c_k(u)\)](averaging.md) of complete \(k\)-tiles in \([0,M_N)\), combining each type with the type obtained by complementing the last color. On a canonical random \(k\)-address, retain just the pair \(u\). It has probability \(L_u/3^k\). Put
\[
 V_{N,k}(u)=\frac{c_k(u)}{2\cdot3^{N-k}} .
\]
This is the density of the empirical **paired** address masses in the complete prefix, normalized by \(D_N\), relative to the canonical ones. Every offset in a pair has the same ratio. Normalizing by \(D_N\) makes these subprobabilities.

**Theorem 2.** Keep (G) and either \(\limsup O_N>0\) or (2) on an unbounded sequence. Instead of a sign observation, assume for some \(k(N)\to\infty,\ k(N)\le N\) and \(C<\infty\), for every sufficiently small fixed \(u>0\),
\[
 \limsup_{N\to\infty}\Pr_\rho\{V_{N,k(N)}<u\}\le C u . \tag{10}
\]
The limsup in (10) is over all large \(N\). Then \(W\) and \(1W\) have ordinary half-density. For example it would suffice to bound the minimum of these ratios away from zero at some growing heights.

**Proof.** At equality take the unique limiting density \(f\) from (6). Write \(\bar f=(f+f\circ C_{\rm raw})/2\), using raw digit complementation. We first show that \(\rho\{\bar f<u\}=O(u)\).

For fixed \(j\le k(N)\), projecting to the \(j\)-address with the raw digit forgotten gives \(V_{N,j}=E_\rho[V_{N,k(N)}\mid\text{first }j\text{ trits}]\). Indeed the shorter trits inside every complete tile are its true trits and complementation preserves them. Whenever this conditional mean is less than \(u\), more than half the conditional mass lies below \(2u\). Thus its lower tail in the limit is at most \(4Cu\). Every prefix of length between \(D_N\) and \(3D_N\) contains \([0,M_N)\), so its paired density on any fixed trit cylinder is at least one third of this one, up to a vanishing endpoint error. Passing to a prefix limit and using strict inequalities gives a bound \(12Cu\) for the lower tail of its density on \(j\) trits. This holds in particular for the common limiting law from the chains. As \(j\to\infty\) these projected densities converge to \(\bar f\), since a raw digit and all trits recover the row and the two digits are conditionally fair under \(\rho\). This proves the assertion.

Now (6), \(g(y)+g(C_{\rm raw}y)=2\) and \(\partial C_{\rm raw}y=\partial y\) give \(\bar f(y)=f(y)/g(y)\). As \(g\) is bounded above and below, the preceding assertion implies
\[
                          \tau\{f<u\}=O(u). \tag{11}
\]
If \(J>0\), set \(Z=1/f\). Equation (6) gives
\[
 E_\tau[Z\mid\partial y]=e^J Z(\partial y),\qquad
 Z(y)\le b\,Z(\partial y),\qquad b=(9/8)e^J.
\]
This uses \(E_\tau[1/g\mid\partial y]=1\) and holds for positive variables even if their integrals diverge. Write \(a(K)=E_\tau\min(Z,K)\). Multiplying \(Z(y)\) by \(\min(1,K/Z(\partial y))\) produces a lower bound for \(\min(Z(y),bK)\). Average to get
\[
 a(bK)\ge e^J a(K),\qquad
 (b-1)K\,\tau\{Z>K\}\ge a(bK)-a(K)\ge(e^J-1)a(K).
\]
By iteration and monotonicity \(a(K)\ge cK^{J/\log b}\) for \(K\ge1\), with \(c>0\). Consequently
\[
             \tau\{f<u\}\ \ge\ c' u^{\,1-J/\log b}
             \qquad (0<u\le1)
\]
for some \(c'>0\). This contradicts (11). Therefore \(J=0\).

The lower-tail argument is needed only for Theorem 2. Theorem 1 uses just the component and speed calculations, followed by a test on the \(N\) prefix ratios.

## Counting conventions

The [length table](data/lengths.csv) uses only complete \(N\)-tiles, as does the [paired table](data/paired.csv). The optional calculation in [lengths.hpp](lengths.hpp) scans the two orientation halves of the complete-copy counts together. For \(O_N\) each copy adds \(\min(t_N L_i,M_N)\) to a numerator over \(t_N M_N\). The sum of squares uses one \(L_i^2\) per copy. The two extreme columns are physical masses strictly below half or above twice the mean tile length. The highest level can use a table one level shorter by concatenating its one or two children.

The paired table gives \(m_j\) as its number of tiles at height \(N-j\) for \(0\le j<N\), since the complete prefix has the same endpoint at every lower cut. Append \(M_N\) as \(m_N\). [verify_speed.py](verify_speed.py) derives all the [finite observations](data/speed.csv), with a separate enumeration of the actual prefix and the tile lengths at small heights. Neither an observed finite fraction nor an extremum over a finite list proves any of the asymptotic hypotheses.

## Shorter depths and no orientation data

The same test works at **arbitrarily slowly increasing heights** \(1\le h=h(N)\le N\), with \(h(N)\to\infty\). Keep the complete prefix of length \(M_N\) above. It consists of \(t=m_{N-h}\) complete \(h\)-tiles, of lengths \(l_i=S^h(i+1)-S^h(i)\). Replace (G) by
\[
 \lim_{B\to\infty}\limsup_{N\to\infty}
    \frac1{D_N}\sum_{u:V_{N,h}(u)>B}L_u c_h(u)=0 . \tag{12}
\]
For example, a sufficient bound is
\[
       \sup_N \sum_u \frac{L_u}{3^h} V_{N,h}(u)^2 <\infty .
\]
All these counts combine complementary orientations. Test overlap or (2) using \(l_i,t,M_N,h\) in place of \(L_i,t_N,M_N,N\), and use the last \(h\) ratios of the original chain in the sign test. Alternatively use (10) in place of the sign test, with its own allowed heights.

To prove this extension, any event of \(h\)-addresses can be enlarged to a union of complementary pairs at a cost of at most a factor two in canonical probability. Its empirical probability is then at most the tail in (12) plus \(2B\) times its original canonical probability, up to the discarded \(o(1)\) mass. This gives both (3) and (9) at the necessary depths. The proof applies to the shorter chain since (4) and (5) allow arbitrary initial sizes. At \(h=N\) upper-tail control of the paired counts and (G) are equivalent. Averaging the two counts preserves uniform integrability and each individual count is at most twice the pair average, apart from the discarded partial tile of vanishing mass.

The length tests can be written using these same counts. For example the overlap is \(\sum_u c_h(u)\min(L_u/M_N,1/t)\). Thus one needs only the unordered pairs, their lengths and the sizes of the intervening prefixes. Inspection of individual site addresses at depth \(N\) is avoidable in this version.

## Results on the prescribed word

At \(N=31\) the complete prefix contains 4,294,967,992 whole tiles. In [the exact count table](data/lengths.csv) their lengths sum to 1,235,346,792,498,210. The [derived values](data/speed.csv) give \(O_{31}\ge0.776500897099\), \(H_{31}=20/31\), and a second moment at most \(1.283392891553\). The \(H_{31}\) test used 20 strictly negative and 11 strictly positive discrepancies. In contrast \(H_{20}=19/20\). No claim of a fixed sign pattern across heights is supported by these counts. At \(N=31,h=26\), every pair occurs between 368 and 612 times, compared to the reference count \(2\cdot3^5=486\).

See [the moment version](length_moments.md) for a way to remove the sign requirement, [the length tail result](length_pressure.md) for a collision condition allowing subexponential growth and [the direct tile selection argument](tile_selection.md) for a route that avoids the component system.
