# What bounded errors at a fixed depth imply for stationary laws

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots,\ S(n)=\sum_{i<n}W_i\). On its bilateral hull \(X_W\) use the ordinary horizontal shift. The normalized run derivative of a horizontal probability is \(D\), and \(A\) denotes the [linear version](eigenlaws.md) retaining the intensity of starts. Write \(\lambda(e)\) for the mean digit. Suppose that for some fixed \(t\ge1,\ \Lambda>1\) and \(M<\infty\),
\[
                   |S^t(n)-\Lambda n|\le M\qquad(n\ge0).           \tag{1}
\]
Summing both conventions gives \(S_K^t(n+1)=1+S^t(n)\), so the same hypothesis with a different constant suffices for \(K=1W\).

**Theorem 1.** Let \(\pi\) be any probability on the set of horizontally ergodic laws of \(X_W\), invariant under \(D^t\). Such probabilities exist. Then almost every \(e\) for \(\pi\) is supported on rows satisfying
\[
            \boxed{\quad
              \left|\sum_{j\in I}y_j-\lambda(e)|I|\right|
                         \le\frac{6M}{\Lambda-1}
                         \quad\text{on every interval }I .
                       \quad}                                      \tag{2}
\]
This holds also when \(\Lambda\) is irrational. The stationarity in the derivative direction is important. An arbitrary ergodic law on \(X_W\) is not asserted to satisfy (2).

**Theorem 2.** Suppose \(\Lambda=a/b\) is rational in lowest terms. Put \(b=2^k\) as required by the [denominator theorem](iterated_cuts.md). For every such \(\pi\), almost surely the following hold.

* All the means \(\lambda(D^j e)\) are rational and repeat with period \(t\). Each \(D^j e\) has measurable cyclic factors of every order \(a^l,\ l\ge1\).
* Exactly \(k\) of the laws \(e,De,\ldots,D^{t-1}e\) are invariant under digit complement. When \(k>0\) their locations are specified by [the valuation calculation](periodic_spectrum.md) in integration order.
* The ordinary \(n\)-word information under \(e\), divided by \(\log n\), tends to \(\log a/\log\Lambda\) almost surely and in mean. All length-\(n\) cylinder probabilities are \(O(n^{-\log a/\log\Lambda})\).

Consequently the factor count \(P_W(n)\) is at least a constant times \(n^{\log a/\log\Lambda}\). If the ergodic laws on \(X_W\) are at most countable, this is the exact exponent. No countability assumption is needed for the other conclusions.

## 1. Lengths of groups of runs

For every \(t\)-level expansion of an interval inside the hull, its length differs from \(\Lambda\) times the input length by at most \(2M\). This is subtraction in (1), since each finite group of complete runs with its intermediate cut conditions is seen in \(W\). To see the last point, copy a sufficiently large collar of the bottom row into \(W\). At fixed depth the cuts and all internal run lengths are recognized from a finite window by successively comparing adjacent digits and retaining the full runs. Conversely every bilateral row in the hull can be integrated at least once inside the hull. Copy growing windows into \(W\), integrate there and pass to a subsequence with a fixed color at the mark.

Every horizontal probability \(\eta\) on \(X_W\) therefore satisfies \(\|A^t\eta\|=1/\Lambda\), by the uniform intensity of the \(t\)-cuts. Thus \(D^t=\Lambda A^t\) is linear on probabilities and takes ergodic decompositions to ergodic decompositions, since it takes ergodic laws to ergodic laws. Also
\[
        \prod_{j=1}^t\lambda(D^j\eta)=\Lambda,\qquad
                     \lambda(D^t\eta)=\lambda(\eta).               \tag{3}
\]
The product follows from the intensities of successive run starts. Dividing the product at \(\eta\) and \(D\eta\) gives the second equality first on the image of \(D\), which is all horizontal probabilities. Indeed a long generic segment for an ergodic law can be integrated inside \(W\) as above. A limit of the expanded empirical laws has the desired derivative. The full image is compact and convex by normalized linearity. See also [the uniform one-depth argument](law_cycles.md).

Average the \(D^t\)-orbit of any horizontal probability and pass to a subsequential limit. The limit is \(D^t\)-fixed by continuity, so its ergodic decomposition gives an invariant \(\pi\).

## 2. Persistence of a single interval error

Let \(H=th\). Sample a bottom component \(e_H\) from \(\pi\) and a row in that component conditional on an \(H\)-cut. Write \(e_i=D^{H-i}e_H\) for the preceding components. The top row has law \(e_0\), and \(e_0\) has distribution \(\pi\). The bottom cut intensity is \(\Lambda^{-h}\), by (3). In particular conditioning on a cut does not reweight the distribution of components. The top and bottom means are the same number \(r\).

Take \(l\) letters at the top mark. Write \(l_i\) for their successive lengths, with \(l_0=l\), so \(l_1\) is the top digit sum. Also let \(l_{H+1}\) be the digit sum of the bottom image, using one further integration if necessary. Put \(B=2M/(\Lambda-1)\). Iterating the interval inequality of §1 in groups of \(t\), once starting at the top and once one level later, gives
\[
       |\Lambda^{-h}l_H-l|\le B,\qquad
       |\Lambda^{-h}l_{H+1}-l_1|\le B .
\]
Hence if \(|l_1-rl|>3B+\epsilon\), the bottom interval has absolute digit error greater than \(\epsilon\Lambda^h\) from the same mean \(r\). Its relative error is greater than \(\epsilon/(l+B)\).

Suppose the top event has positive probability \(p\) for some fixed \(l,\epsilon>0\). Necessarily \(l>B\), since all digits and their means are in \([1,2]\). At ordinary bottom sites the chance of belonging to an interval with that relative error and length at least \(\Lambda^h(l-B)\) is at least \(p(l-B)/l\). Indeed the intervals from the successful cuts have that minimum length, the cuts have intensity \(p\Lambda^{-h}\) after averaging over components, and each site is covered at most \(l\) times. This follows also by counting, in expectation, the mass sent from each successful start to each site of its interval.

The bottom component is again distributed as \(\pi\). In almost every row of each ergodic law, the means over **all** intervals containing the mark tend to the component mean as their lengths increase. Split at the mark and use the two-sided ergodic theorem, allowing a bounded short end. Dominated convergence over \(\pi\) contradicts the positive lower bound. This proves the absence of the top event. Use all lengths, positive rational \(\epsilon\) and all translates. The inequalities are closed conditions, giving (2) on the supports.

## 3. Periodic families and the exponents

Apply Theorem 1 also to \(D^j_*\pi\) for each \(0\le j<t\). Condition \(\pi\) on the vector
\[
                      (\lambda(e),\ldots,\lambda(D^{t-1}e)).
\]
It is invariant under \(D^t\) by (3), so almost every conditional law is still \(D^t\)-invariant. The barycenter \(\mu\) of that conditional law satisfies \(D^t\mu=\mu\), by linearity. At each individual differentiation the start intensity is constant among its components, because all the means in the vector are specified. Consequently \(D^j\mu\) has ergodic decomposition given by applying \(D^j\) to that conditional law. All rows in its support have the common discrepancy bound (2) at their common mean.

Read these \(t\) probabilities in integration order, so the predecessor of \(\mu\) is \(D\mu\). This is exactly the hypothesis of the [periodic balance theorem](periodic_balance.md) in its row-law form. In that proof the rows are used only to obtain the periodic probabilities, which here are supplied directly. The [cyclic factor calculation](periodic_spectrum.md) and [cylinder theorem](periodic_cylinders.md) give all three assertions in Theorem 2, and the mass bound gives the lower bound for \(P_W(n)\).

For the countable case use the [law formula at one uniform depth](law_cycles.md). The exponent is \(1+H/\log r_*\) where \(r_*=\Lambda^{1/t}\) and \(H\) is the maximum of the complementary-choice entropy over \(D\)-invariant distributions on ergodic laws. On a countable set such a distribution is supported on periodic points, by recurrence of the positive-mass singletons. The derivative is injective on that set of periodic points, so a law and its distinct complement cannot both contribute there. The entropy is precisely \(\log2\) times the mass of symmetric laws. By Theorem 2 and \(D\)-invariance this is \(k\log2/t\). Substitution gives the claimed exponent.

## 4. A rational convex set of possible start counts

One consequence applies to an entire family of horizontal laws without any derivative stationarity imposed on the input. Consider the compact convex set
\[
      K_t=\{(\|A^j\eta\|)_{1\le j<t}:\eta
                   \text{ a horizontal probability on }X_W\}.
\]
Under (1) with rational \(\Lambda\), **every extreme point of \(K_t\) has rational coordinates**. In particular there are at most countably many such points. Here the term rational refers to the extreme points. The convex set need not have been shown to be a polytope.

Indeed \(\|A^j D^t\eta\|=\Lambda\|A^t A^j\eta\|=\|A^j\eta\|\), so averaging \(D^t\) preserves this vector. Take a fixed probability realizing a chosen extreme point by Cesàro averaging. Its ergodic decomposition is \(D^t\)-invariant. Almost every constituent must realize the same vector, by extremality. Theorem 2 makes its successive means rational and thus each coordinate rational by multiplying the start intensities. In particular the extrema of the ordinary mean over **all** horizontal laws are rational, since \(\lambda(\eta)=\Lambda\|A^{t-1}\eta\|\) by (3) and the product of intensities. For \(t=1\) take \(\|A^0\eta\|=1\).
