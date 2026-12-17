# Uniform address frequencies after dropping a growing number of levels

16 December 2026 · Proposed proof for review

Use the [independent driver experiment](random_census.md). Integrate one infinite sequence of independent fair digits \(h\) times with arbitrary initial colors. In the resulting row take the first \(D_h=2\cdot3^h\) sites. For \(0\le k\le h\) let \(\widehat\mu_{h,k}\) be the histogram of marked \(k\)-addresses at these sites, divided by \(D_h\), with \(u_k\) the uniform law on the \(D_k\) addresses. At \(k=0\) we are counting single letters. No smoothness of the original driver is assumed.

Write \(q=3/2,\ \alpha=\log_2(7/5)<1/2\) and
\[
                       \beta=\frac{1-\alpha}2 .
\]

**Theorem.** Almost surely in the driver, for all sufficiently large \(h\), simultaneously for all \(k\le h\) and **every** initial list of colors,
\[
       \boxed{\quad
       \|\widehat\mu_{h,k}-u_k\|_{\rm TV}
              \le C(2/3)^{\beta(h-k)}+C\,0.97^h .\quad}              \tag{1}
\]
Thus the distance tends to zero if \(h-k\to\infty\), however slowly. At \(k=h\) the missing cells alone give limiting lower bound \(e^{-1}\) by [the full census](random_census.md).

For raw windows let \(\widehat\rho_{h,n}\) count all \(D_h\) starts, reading through the end. Let \(\rho_n\) denote the length-\(n\) marginal of the canonical smooth row law. Almost surely with the same uniformity,
\[
       \|\widehat\rho_{h,n}-\rho_n\|_{\rm TV}
            \le C\left(\frac n{q^h}\right)^{\beta/(1+\beta)}
                  +C\,0.97^h,\qquad 1\le n\le q^h .                 \tag{2}
\]
In particular this gives the canonical distribution in total variation through **all** lengths \(n=o(q^h)\). The conclusion compares successively integrated rows to the canonical law. It does not imply that a single infinite smooth row is generic.

## 1. Variance for a class of types

Consider the chain of \(N=2^{h+1}\) possible seed-and-phase states of the top driver, at times \(0\le j<N\). We can start at any deterministic state. For \(f\ge0\) with uniform mean \(p>0\), let \(H=\max f\le Np\). We claim
\[
       E\left|\frac1N\sum_{j<N} f(X_j)-p\right|^2
             \le C p^2\left(\frac{H}{Np}\right)^{1-\alpha}.         \tag{3}
\]
Let \(p_j\) be the uniform mean on the parity class at time \(j\). By [the centered pointwise estimate](phase_walks.md), for any initial state of the required parity and every \(t\ge0\),
\[
   \left|E(f(X_{j+t})-p_{j+t}\mid X_j)\right|
           \le C\min\{H,Np(1+t)^{-1/\alpha}\}.
\]
Indeed at small times subtract the uniform parity density directly, and after \(N^\alpha\) steps use exponential convergence. Summing the minimum over \(t\ge0\) costs at most \(C H^{1-\alpha}(Np)^\alpha\), by splitting at \((Np/H)^\alpha\). This is \(O(Np)\).

In particular \(\sum_{j<N} E|f(X_j)-p_j|\le C Np\) by nonnegativity and the estimate from the initial state. In the square of the centered sum, condition the later observation on the earlier state and apply the sum of minima once more. The resulting bound is \(C Np\cdot H^{1-\alpha}(Np)^\alpha\). The horizon is even so the \(p_j\)'s sum to \(Np\). Dividing by \(N^2\) proves (3).

## 2. A bound using the number of descendant tiles

Initially take exactly \(N\) whole \(h\)-tiles. For a fixed \(k\)-type \(a\), let \(f_a(x)\) be the total physical length of the \(k\)-tiles of type \(a\) in the \(h\)-tile of type \(x\), divided by \(q^h\). Its uniform mean and maximum satisfy
\[
        p_a=L_k(a)/D_k,\qquad
        H_a\le 2^{h-k}L_k(a)/q^h,\qquad
        \frac{H_a}{Np_a}\le (2/3)^{h-k}.                           \tag{4}
\]
For the mean, in the dictionary of all \(h\)-types each \(k\)-type occurs \(3^{h-k}\) times as a descendant. At one step, a specified child has three possibilities for seed and offset in its parent. The parent color at the first step is prescribed, and remaining colors at the parent are recovered by undoing the phase permutation through the preceding siblings. Iterate. The maximum bound just uses at most two children at each step. In particular the individual lower-tile length cancels out of the ratio.

Every offset occurs equally often inside complete copies of a type. Thus the sum of absolute deviations of the \(k\)-address masses, normalized by \(D_h\), equals
\[
                    F_{h,k}=\sum_a\left|\frac1N
                              \sum_{j<N} f_a(X_j)-p_a\right|.
\]
By (3)–(4) and \(\sum_a p_a=1\), we have \(E F_{h,k}\le C(2/3)^{\beta(h-k)}\). In particular we have avoided multiplying the estimate by the size of the address space.

The change of \(F_{h,k}\) on replacing a single state is at most \(2\max L_h/D_h\), uniformly in \(k\). The block concentration estimate (8) in [the random census](random_census.md) therefore applies simultaneously for the \(h+1\) levels and all initial lists, with summable error probabilities at deviation \(0.97^h\). For a random first seed one can condition on its two possible values, since (3) holds for either. Changing to exactly \(D_h\) physical sites costs another \(O(0.97^h)\) by §4 of that proof. This proves (1).

## 3. Reading windows

The marked \(k\)-address gives the whole containing \(k\)-tile and the marked offset. Use it to read the window if it fits and report a failure symbol otherwise. In the canonical law the failure probability is at most \((n-1)/q^k\), by summing at most \(n-1\) failed offsets over \(2^{k+1}\) types. A coupling matching the two addresses with maximum possible probability shows
\[
                \|\widehat\rho_{h,n}-\rho_n\|_{\rm TV}
                \le\|\widehat\mu_{h,k}-u_k\|_{\rm TV}+(n-1)/q^k .
\]
Choose \(h-k=\lfloor\log_q(q^h/n)/(1+\beta)\rfloor\). This proves (2).

The [finite verification](verify_random.py) checks the descendant counts in (4) by direct phase updates. Those identities hold independently of the distribution of the driving word.
