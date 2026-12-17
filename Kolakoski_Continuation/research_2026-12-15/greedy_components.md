# A countable library of periodic laws at noncentral means

17 December 2026 · Proposed proof for review

Assume the hypotheses of [the key theorem](greedy_keys.md), including \(r\ne3/2\) and \(\sum_j A_j<\infty\). Write \(\nu\) for the decomposition of \(\mu\) into horizontally ergodic laws. Let \(D\) be run differentiation at a typical start.

**Theorem.** There is a countable set of ergodic laws, independent of \(\mu\), on which \(\nu\) is concentrated. Each such component of \(\mu\) is periodic under \(D\), and each member of its cycle has mean \(r\). The decomposition is a countable mixture of uniform probabilities on finite cycles.

One can specify the library using the two rules in the [key theorem](greedy_keys.md). For each starting word, each rule and each positive integer \(s\), take the successive expansions at times divisible by \(s\). Keep the limit of their empirical row laws if it exists, has lengths tending to infinity, is ergodic horizontally and is periodic under \(D\). This involves no uncountable selection of subsequences. Empirical laws here are the uniform shifts of a word extended periodically, so seam effects disappear at every fixed window size.

The result is conditional on a summability estimate for this particular \(\mu\). It does not posit a finite number of ergodic laws on its support or on the full smooth space.

## 1. Components move without changing weight

For a stationary horizontal law the induced law at starts weights its ergodic component \(e\) by the intensity of its starts, \(1/\lambda(De)\), before normalization. Here \(\lambda\) is mean digit. The induced law \(De\) is ergodic, by inducing on starts and taking a factor. Since \(D\mu=\mu\),
\[
            \nu=D_*\left(\frac{r}{\lambda(De)}\,\nu(de)\right).
                                                                    \tag{1}
\]
In particular the preimage of a null set is null.

First, almost every component has mean \(r\). Indeed the chance of the marked \(j\)-tile being shorter than a fixed \(B\) is at most \(B r^{-j}\), by cut intensity. For almost every marked row, digit averages on all intervals containing the mark tend to the component mean as their lengths increase, by the two-sided ergodic theorem. Thus the tile averages converge in probability to the component mean. Since \(A_j\to0\) they also converge in probability to \(r\). This proves the assertion. By (1) also \(\lambda(De)=r\) almost surely, and \(\nu=D_*\nu\).

Use the joint hierarchy of [§2 of the key proof](greedy_keys.md#2-one-joint-law-on-infinite-keys) with its random key \(k\). Let \(e_j\) be the ergodic component of row \(j\). At a typical \(j\)-cut, the distribution of \(e_j\) is \(\nu\). Indeed every component in a common full set has all its differentiated means equal to \(r\), so all its \(j\)-cut intensities are \(r^{-j}\). Conditioning on cuts preserves typicality for horizontal cylinder averages. Moreover \(D^j e_j=e_0\) almost surely, by the induced law on starts. Conditional on \(e_0\) the expected length \(L_j\) is \(r^j\). To see this, conditional on \(e_j\) the same formula follows from the intensity and the partition into tiles. Then use \(e_0=D^j e_j\). By \(L^1\) convergence we obtain
\[
                             E[H(k)\mid e_0]=1 .                  \tag{2}
\]

## 2. A positive key singles out a component

Fix a key \(k_*\) of positive \(\widehat\pi=H\pi\) mass, writing \(\alpha=\pi\{k_*\}>0\). Let \(P_j\) be the empirical row law of its deterministic expansion \(v_j(k_*)\). Denote by \(d\) any bounded metric for weak convergence of probabilities on the bilateral binary space. We claim
\[
                     E[\mathbf1_{\{k=k_*\}}d(P_j,e_j)]\to0 .       \tag{3}
\]
For a typical physical site of \(\mu\), the empirical law on the tile containing it converges in probability to the horizontal component. This is the argument of §1 applied to each cylinder. On a fixed cylinder of radius \(a\), periodic closure changes the average by at most \(2a/L_j\), and the large-length condition holds in probability. Thus the expected distance tends to zero by boundedness and finite approximation.

At a typical cut we get the same physical expectation by weighting with \(M_j\). In detail, if \(P_j(k)\) is the empirical law of \(v_j(k)\), then the expected physical distance is \(E[M_j(k)d(P_j(k),e_j)]\). Both arguments of the distance are properties of the whole tile and its component. This calculation uses no extra future colors, so we may restrict the resulting nonnegative integrand to \(k=k_*\) in the joint law. Since \(M_j(k_*)\to H(k_*)>0\), (3) follows.

Take a convergent subsequence of the deterministic \(P_j\), with limit \(e^*\). The conditional distributions of \(e_j\) given \(k=k_*\) converge along the subsequence to unit mass at \(e^*\) by (3). They are all bounded above as measures by \(\nu/\alpha\). Hence
\[
                                \nu\{e^*\}\ge\alpha .
\]
For example apply domination to continuous nonnegative tests and shrink neighborhoods of the point. Thus \(e^*\) is an actual ergodic component of positive mass. As \(\nu\) is \(D\)-invariant it lies on a finite cycle, by recurrence of an atom. Along the same subsequence the conditional probabilities of **equality** \(e_j=e^*\) tend to one. Indeed the mass of a small punctured neighborhood is at most its \(\nu\)-mass divided by \(\alpha\), which can be made arbitrarily small.

Refine the subsequence to one residue class modulo the period. Then \(D^j e^*\) is constant there. As \(D^j e_j=e_0\), we conclude that \(e_0\) is a single deterministic atom of that cycle on \(\{k=k_*\}\). No continuity of the component map at an arbitrary limit has been assumed.

## 3. The prescribed subsequence and the library

Every positive \(\widehat\pi\)-atom therefore determines a periodic atom \(e_0\). By (2), the weighted distribution of \(e_0\) with weight \(H(k)\) is exactly \(\nu\). Since the weighted key distribution is countably atomic, this gives all the assertions about the decomposition.

For a fixed such key with component \(e_0=e\) of period \(s\), the component \(e_j\) is almost surely the unique member of the same cycle with \(D^j e_j=e\). Indeed almost surely it is periodic, and a periodic preimage of a periodic point must be on that cycle. By (3) the full sequence of empirical laws \(P_{ms}\) converges to \(e\). Start at an expansion time that is a sufficiently large multiple of \(s\) so every subsequent choice follows the same strict rule in [the key theorem](greedy_keys.md). This gives an entry of the stated countable library with exactly this limit. The common mean follows from §1.

If the starting probability was supported on a particular closed horizontal hull, the resulting atoms are supported there too. Each finite expansion used above occurs there since the corresponding cut and key prefix have positive probability. This last fact does not require that every possible initial word in the library belong to that hull.
