# A return criterion for all ordinary frequencies of the classical word

17 December 2026 · Proposed proof for review

For the classical word \(W=221121\ldots\), put \(S(n)=\sum_{t<n}W_t\), \(B_n=S^n(1)\). At position \(p\), use the [actual infinite key](finite_keys.md)
\[
     x(p)=W_p\, c(p)c(S(p))c(S^2(p))\cdots,\qquad
     c(p)=2-(p\bmod 2),\qquad k=x(0)=2^\infty .
\]
The ordered list of keys in the initial \(B_n\) positions is exactly \(\theta^n(k)\) under the [child substitution](key_cycles.md#the-test). Define
\[
        C_{n,h}=\#\{0\le p<B_n: W_p=2,\quad
                       S^j(p)\equiv0\pmod2\quad(0\le j<h)\}.
\]
Each count tests only \(h+1\) key bits, including the seed.

**Theorem.** For fixed \(R>1\), the following conditions are equivalent.

1. At \(k=2^\infty\) the two series tests (2) of [the cycle criterion](key_cycles.md#the-test) hold with value \(R\).
2. The finite counts and lengths satisfy
\[
        \sup_n B_n/R^n<\infty,\qquad
        \boxed{\quad\inf_{h\ge1}\ \limsup_{m\to\infty}
           \frac1m\sum_{n=0}^{m-1}\frac{C_{n,h}}{R^n}>0 .\quad}     \tag{1}
\]
3. The ratios \(B_n/R^n\) tend to a positive finite limit, and the set of positions with \(x(p)=2^\infty\) has positive ordinary asymptotic density.

**Each condition implies that every finite word has an ordinary frequency in \(W\) and \(K=1W\).** The resulting row law is horizontally ergodic and fixed by run differentiation. The digit mean is \(R\), so if the tests hold at \(R=3/2\) they give ordinary half-density. This is one possible regime for the word. There is no claim that ordinary frequency limits require a positive mass at the initial key. For instance, the canonical uniform key counts at each fixed depth would force the second half of (1) to fail when the length ratios in its first half are bounded.

No condition in the theorem has been established here. Even finding a single further occurrence of the infinite key \(k\) is an [open subproblem](split_maps.md). Small values of \(C_{n,h}/B_n\) at growing \(h\) do not decide the infimum over fixed heights after the limsup.

## 1. Finite observations supply an eigenprobability

Condition 3 immediately implies (1), since every exact return is counted at every fixed depth. To go from (1) to condition 1, put the following finite measures on the compact space of infinite keys,
\[
     \xi_m=\frac1m\sum_{n=0}^{m-1} R^{-n}
                                  \sum_{p=0}^{B_n-1}\delta_{x(p)} .
\]
Their masses are uniformly bounded. For some \(\epsilon>0\) we can choose increasing \(m_h\) with \(\xi_{m_h}([2^{h+1}])\ge\epsilon\). In this cylinder notation the exponent means repetition of the digit. Pass to a weakly convergent subsequence. Every fixed shorter such cylinder is clopen and contains these cylinders eventually. The limiting finite measure therefore has an atom of mass at least \(\epsilon\) at \(k\).

For the child count kernel \(A\), \(\xi_m A-R\xi_m\) has total variation at most \(R(B_m/R^m+1)/m\), by cancellation of successive substituted prefixes. The kernel preserves continuity of tests, so normalization of the limit gives a probability \(\pi A=R\pi\) with \(\pi\{k\}>0\). By (1), \(\limsup B_n/R^n>0\). Sections 1 and 2 of [the one-atom test](key_atoms.md) require only this eigenprobability and positive limsup. They give condition 1. This step works directly with measures on keys. No assumption on the ordinary frequencies was needed.

## 2. From whole expansions to every prefix

The first-child loop gives \(d=1\). Under condition 1 let \(\nu=\nu_0\), \(\beta=\beta_0\), and let \(c(l)\) now denote the [renewal weight](key_renewal.md) of a descendant key \(l\), distinct from the parity function on positions above. By the renewal and realization theorems,
\[
                B_n/R^n\to c(k)\beta>0,\qquad
                L_n(l)/R^n\to c(l)\beta .
\]
Whenever \(c(l)>0\), the empirical frequencies on \(\theta^n(l)\) tend to the common law \(\zeta_0\) on rows of keys, with digit projection \(e_0\). This is true for the event of the **exact** key \(k\), of limiting mass \(1/\beta\), as well as for any finite digit word. A block from \(c(l)=0\) has length \(o(R^n)\).

To treat a prefix that stops inside an image, we need
\[
       \lim_{t\to\infty}\ \max_{l\text{ at position }p\text{ in }\theta^t(k)}
                            \frac{c(l)}{R^t c(k)}=0.               \tag{2}
\]
Choose a path with the [individual child probabilities](key_renewal.md#4-weights-on-individual-paths). The displayed quantity for one position is exactly the probability of the corresponding path of length \(t\), by cancellation of the weights. Paths return to \(k\) almost surely by the return test and hence return infinitely often. Each specific first-return route has probability at most \(1/R<1\). Thus every single infinite path has mass zero. If (2) failed, the finitely branching tree would have a ray all of whose initial segments have mass at least a fixed positive constant, a contradiction.

Fix \(t\) and split \(\theta^n(k)\) into the \(B_t\) blocks \(\theta^{n-t}(l)\), in order over the positions of \(\theta^t(k)\). For any fixed test word the sum of the absolute count errors on the whole blocks, divided by \(B_n\), tends to zero by the preceding limits and finiteness for fixed \(t\). Windows straddling the boundaries cost at most \((|w|-1) B_t\). Any prefix has at most one unfinished block. Its length divided by \(B_n\) is bounded in the limit by the maximum in (2). Let \(t\to\infty\). This proves, for the number \(N(w,u)\) of copies entirely inside the first \(u\) letters, that
\[
             \max_{0\le u\le B_n}|N(w,u)-u e_0[w]|=o(B_n) .        \tag{3}
\]
Use the analogous law for tests on the marked keys. The same argument works for any fixed set of descendant labels, since [the single-letter convergence](key_renewal.md#3-starting-anywhere-in-the-alphabet) is in total variation. In particular the empirical distribution of the full keys converges in total variation, by counting first a finite set carrying arbitrarily high probability.

Since \(B_n\) increases without bound and \(B_{n+1}\le 2B_n\), choose the first \(n\) with \(B_n\ge u\). Now \(B_n\le 2u\), so (3) yields ordinary limits and the positive exact return density in condition 3. Adding the initial digit to form \(K\) has no effect on the ordinary digit-word limits. The single-phase formula for \(r_0\) in [the cycle theorem](key_cycles.md) gives \(r_0=R\).

## 3. An arithmetic restriction on a proposed example

The first-return probabilities at \(k\) must satisfy
\[
                    \sum_{j\ge2} f_j R^{-j}=1-1/R.
\]
Here \(f_1=1\). Indeed the second child of \(k\) has a different first color. Any positive \(f_j\) with \(j>1\) supplies a [distinct primitive periodic path](periodic_paths.md) decoding to the same infinite key as the constant first-child path. Its endpoint is a position \(B_{j-1}\le p<B_j\) with key \(k\), because the path must start with the second child. This only requires one matching digit at \(p\). At \(S^t(p)\) there is an initial word of length at least \(B_t\) for every \(t\), by integrating both copies of the initial 2. The [ordered return lists](initial_chains.md) imply \(f_j=0\) for \(2\le j\le59\).

In (1) the use of finite-depth tests is important. In the direction from finite observations to exact returns we obtained an atom in a weak limit, then used the length hypothesis to obtain actual returns. Passing to a weak limit alone need not turn finite agreement at moving sites into any exact agreement in the word.
