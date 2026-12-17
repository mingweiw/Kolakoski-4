# When a stationary distribution of ancestors exists

17 December 2026 · Proposed proof for review

A horizontal ergodic component \(e\) is an ergodic shift-invariant probability on bilateral smooth rows. Let \(De\) be the law of its run lengths, read at a typical run start. Inducing preserves ergodicity. Let \(\tau\) be **any** \(D\)-invariant probability on components. Use
\[
        \mu=\int e\,d\tau(e),\qquad \lambda(e)=\int x_0\,de(x).
\]
We allow the component means to differ. The unnormalized run derivative of \(\mu\) need not be a multiple of \(\mu\).

Let \(P\) send a row marked at site zero to its run lengths, marking the run containing zero. No entering colors for future integrations are recorded. Let \(T\) shift the mark to the next digit. Write \(e(x)\) for the horizontal component read from the row by its limiting frequencies, defined almost surely. Then
\[
        e(Px)=D e(x),\qquad
        M_n=\frac{d(P^n_*\mu)}{d\mu},\qquad M_0=1.
\]
The first identity follows by counting the run starts in a typical row. Existence of the densities follows below.

**Theorem.** There is a nonnegative function \(h\) with \(M_n\to h\) in probability and \(h\mu\) invariant under \(P\). For a \(D\)-invariant set \(A\) of components, up to null sets,
\[
 \begin{aligned}
  E_\mu[h\mid e]&=\mathbf1_A(e),\\
  \int_{e(x)\in A}|M_n-h|\,d\mu&\longrightarrow 0 .
 \end{aligned}                                                      \tag{1}
\]
On the rest, \(M_n\to0\) in probability. A \(P\)-invariant probability absolutely continuous with respect to \(\mu\) and inducing \(\tau\) on the components exists exactly when \(\tau(A)=1\). In that case it is uniquely \(m=h\mu\). This is equivalent to uniform integrability of the \(M_n\) on **some** infinite subsequence.

In particular for ergodic \(\tau\) the test for existence is
\[
                  \boxed{\ \limsup_n \int\min(1,M_n)\,d\mu>0\ } .     \tag{2}
\]
The integral is the overlap between the distribution of a typical site and that of its ancestor \(n\) levels higher. The [entropy formula](ancestor_entropy.md) and [prefix information theorem](ancestor_words.md) only need existence. No bounded density, finite entropy of the density, or bound on interval discrepancies is required.

## 1. The operator and the horizontal average

If \(x\) has law \(e\), then \(Px\) has density \(y_0/\lambda(De)\) with respect to \(De\). Indeed each new mark at \(y_0\) accounts for \(y_0\) original positions, and the intensity of starts in \(e\) is \(1/\lambda(De)\). Integrate this identity over \(\tau\) to obtain
\[
 M_1(y)=\frac{y_0}{\lambda(e(y))}.
\]
This function is bounded above and away from zero. Thus \(P\) is nonsingular and sends \(\mu\) to an equivalent measure. Its transfer operator \(Q\), defined by \(Qf\,d\mu=P_*(f\,d\mu)\), is a positive contraction of \(L^1\) preserving integrals. In particular \(M_n=Q^n1\).

Write \(\bar f(e)=\int f\,de\). The component of \(Px\) is determined by that of \(x\), so
\[
         \overline{Q f}=\mathcal L\bar f,\qquad
         \mathcal L b(e')=E_\tau[b(e)\mid D e=e'] .                 \tag{3}
\]
In particular \(\bar M_n=1\). We claim
\[
              \bar f=0\quad\Longrightarrow\quad
                    \|Q^n f\|_1\longrightarrow0.                   \tag{4}
\]
For \(f=g-g\circ T\) with \(g\) bounded, integrate against a test \(b\) of absolute value at most one. Move the shift onto \(b\circ P^n\). The two tested ancestors agree unless the origin is an \(n\)-cut, the beginning of a complete \(n\)-tile. In component \(e\) the intensity of these cuts is exactly
\[
                    \left(\prod_{i=1}^n\lambda(D^i e)\right)^{-1}
                       \le (3/4)^n .                               \tag{5}
\]
This follows by successive conditioning and the no-triples bound. Thus the integral costs at most \(2\|g\|_\infty(3/4)^n\). Finite sums of such differences are dense in the space with zero horizontal conditional mean, by subtracting finite shift averages and applying the ergodic theorem, first to bounded functions and then by truncation. This proves (4). In particular
\[
              \|M_{n+1}-M_n\|_1
                        =\|Q^n(M_1-1)\|_1\longrightarrow0 .        \tag{6}
\]

## 2. The part carrying an invariant density

Here is the truncation argument, adapted from the [marked length calculation](key_mass.md#3-every-persistent-portion-gives-a-fixed-weight). If the overlap in (2) stays positive along some subsequence, pass further so that \(M_n\wedge b\) converges weakly in \(L^2\) to \(h_b\) for \(b=1,2,4,\ldots\) simultaneously. These increasing functions have integrals at most one, and \(\int h_1>0\). Since
\[
                   Q(M_n\wedge b)\le M_{n+1}\wedge(2b),
\]
(6) gives \(Qh_b\le h_{2b}\). Indeed the difference of the consecutive truncated functions tends to zero in \(L^2\) for each fixed cutoff, and \(Q\) is bounded on \(L^2\) by \(|Qf|^2\le M_1 Q(|f|^2)\). Passing up to the limit \(g\) gives \(0<\int g\le1\), \(Qg\le g\), hence equality by preservation of the integral.

For every nonnegative integrable fixed function \(g\), (3) gives \(\mathcal L\bar g=\bar g\). This makes \(\bar g\) invariant under \(D\). In fact \(E[\bar g(e)\mid De]=\bar g(De)\) and the two sides being averaged and obtained have the same distribution. Equality for the strictly convex bounded function \(t\mapsto e^{-t}\) on \([0,\infty)\) in conditional Jensen forces \(\bar g(e)=\bar g(De)\). Thus \(B=\{\bar g>0\}\) is invariant. Divide \(g\) by \(\bar g\) on \(B\), using zero elsewhere. The result \(g'\) is fixed since the multiplier is invariant, first for bounded truncations and then by monotone convergence. By (4),
\[
           \|\mathbf1_B M_n-g'\|_1
                 =\|Q^n(\mathbf1_B-g')\|_1\to0 .                    \tag{7}
\]
Here a set of components also denotes its pullback to rows.

A countable union of such sets is obtained by summing the corresponding normalized densities with positive summable coefficients. Include the empty set and take a union \(A\) of maximal measure by approaching the supremum. Equation (7) gives (1). On the complement the overlap must tend to zero, since otherwise the same proof on that invariant set gives a further positive fixed function. This proves convergence in probability and all the assertions of the theorem. In particular any two fixed densities with the same horizontal conditional mean coincide by (4).

## 3. Invariant events and the domain of the formulas

Assume henceforth that \(\tau(A)=1\). On sets invariant under \(P\) modulo \(\mu\), the measures \(m\) and \(\mu\) agree by (1). Each such set is horizontally invariant modulo \(\mu\). Indeed two neighboring marks eventually have the same ancestor almost surely by (5), so their membership agrees. Consequently the invariant field is precisely the pullback of the \(D\)-invariant field. Invariance modulo \(m\) gives the same description on \(m\) by replacing an event with the limsup of its successive preimages, an everywhere invariant representative.

In particular \(P\) under \(m\) is ergodic whenever \(D\) under \(\tau\) is ergodic. Every \(\mu\)-typical point eventually enters \(\{h>0\}\) apart from a null set. The measure of the points outside it at time \(n\) tends to zero by (1). This gives a convenient way to transfer almost sure assertions from \(m\) to \(\mu\), even if \(h\) vanishes on part of the space.

For a common component mean \(r\), \(D_*\tau=\tau\) is equivalent to \(A_{\rm run}\mu=\mu/r\) for the [unnormalized derivative](eigenlaws.md#1-a-linear-run-derivative). In this case \(M_n\) is the conditional expectation, given the whole unmarked top row, of the [normalized marked length](key_mass.md) \(L_n/r^n\). This follows by counting each descendant once at an \(n\)-cut. Thus uniform integrability of the marked lengths suffices here. In §3 of the [word theorem](ancestor_words.md) we discuss the case in which the digit average itself determines all the entering colors.
