# Maximizers at order one and a quantitative ergodicity test

16 December 2026 · Proposed proof for review

Consider the full space \(X\) of smooth bilateral rows with canonical probability \(\rho\). Let \(\mathcal M\) be the compact space of horizontally invariant probabilities. The normalized run derivative \(D\) acts on \(\mathcal M\), and \(J\) exchanges the two digits. For a \(D\)-invariant probability \(\pi\) on \(\mathcal M\), use
\[
 q=3/2,\quad \lambda(\eta)=\int x_0\,d\eta,\quad
 m_\pi=\tfrac12(\pi+J_*\pi),\quad
 K(\pi)=\operatorname{KL}\left(\pi\ \middle\Vert\
                                      \frac{\lambda}{q}\,m_\pi\right).
\]
By [the pressure formula](law_pressure.md), at order one the value of the objective is \(\log3-K(\pi)\). The maximum is \(\log3\), attained at the point mass on \(\rho\). The issue is what **other** maximizers are possible.

## 1. The extreme distributions among maximizers

Write \(\sigma\) for the distribution of horizontal ergodic components of \(\rho\), so \(\rho=\int\eta\,d\sigma(\eta)\). Put \(d\tau=(\lambda/q)d\sigma\).

**Theorem 1.** Both \(\delta_\rho\) and \(\tau\) maximize at order one. Every maximizing probability has
\[
                      d\pi=\frac{\lambda}{q}\,dm_\pi,\qquad
                      \int\eta\,dm_\pi(\eta)=\rho .                 \tag{1}
\]
For every real continuous convex function \(G\) on \(\mathcal M\),
\[
        G(\rho)\ \le\ \int\frac{qG(\eta)}{\lambda(\eta)}\,d\pi(\eta)
                      \ \le\ \int G\,d\sigma .                    \tag{2}
\]
Both bounds are sharp simultaneously for all such functions. In particular
\[
    \boxed{\quad\rho\text{ is horizontally ergodic}
           \quad\Longleftrightarrow\quad
           \text{the maximizer at order one is unique}.\quad}
\]
Using just \(G(\eta)=(2\lambda(\eta)-3)^2\), the upper endpoint in (2) is the limiting canonical mean square digit bias. Its vanishing is equivalent to canonical almost sure half-density. This is weaker than requiring uniqueness.

**Proof.** The first equality in (1) is exactly \(K=0\). Use the [linear lift](eigenlaws.md#1-a-linear-run-derivative) \(B\), which integrates with a fair first color and sums over the sites of the zeroth run. It satisfies
\[
                 \frac{\eta+J\eta}{2}=\frac{B(D\eta)}{\lambda(D\eta)}.
\]
Taking expectations under \(\pi\), using \(D_*\pi=\pi\), gives
\[
          \xi=\int\eta\,dm_\pi(\eta)
              =\int B\eta/\lambda(\eta)\,d\pi(\eta)=B\xi/q .
\]
There is just one such probability. The lift gives both digits equal mass, and an \(h\)-cut with specified seed and \(h\) colors has mass \(1/(2\cdot3^h)\) by iteration. Every offset has the same mass. These partitions determine the law by [the flow theorem](phase_flows.md). This proves (1).

For completeness \(\sigma\) is \(J\)-invariant since \(\rho\) is, and the derivative of an ergodic law is ergodic by induction on run starts and projection onto run lengths. Since \(A\rho=\rho/q\), uniqueness of ergodic decomposition gives
\[
       \int \frac{q}{\lambda(D\eta)}\,\delta_{D\eta}\,d\sigma(\eta)
                       =\sigma .
\]
Thus \(D_*\sigma=\tau\). Since \(D J=D\) and \(m_\tau=\sigma\), also \(D_*\tau=\tau\), and \(K(\tau)=0\).

Apply Jensen once to the barycenter in (1). Then decompose each member of the mixture into its horizontal ergodic laws, and apply Jensen inside it. The integrated decomposition is \(\sigma\), again by uniqueness. This proves (2), with equality at the two stated choices. If \(\rho\) is ergodic every decomposition in (1) is trivial, and otherwise the two choices differ.

## 2. A comparison after any finite number of steps

Take **any** \(D\)-invariant \(\pi\), with no optimality assumption. Let \(\mathcal P_h\) denote the finite partition into the seed, the \(h\) entering colors and the offset at an \(h\)-tile. In particular \(\mathcal P_0\) records just the digit. Define the probability
\[
                 \omega_\pi=\int \frac{x_0}{\lambda(\eta)}\,d\eta(x)
                                           \,d\pi(\eta)
\]
on rows, meaning that the integral is restricted to the requested row event. This chooses a site in each law with weight proportional to its digit. Then for every \(h\ge0\)
\[
 \boxed{\quad
   \operatorname{KL}\left(\omega_\pi|_{\mathcal P_h}\ \middle\Vert\
                   (x_0\rho/q)|_{\mathcal P_h}\right)
                       \ \le\ (h+1)K(\pi).\quad}                   \tag{3}
\]

To see this, start from a law drawn from \(\pi\). At a current law \(\nu\) choose the next law \(\eta\) from the conditional distribution given \(D\eta=\nu\) under \(\pi\). This defines the original process, stationary by construction. A comparison process takes exactly the same conditional distribution of the unordered pair \(\{\eta,J\eta\}\), then chooses each member with probability \(\lambda(\eta)/3\) for that member. A coincident pair gives the one available law. Complete the conditional distributions arbitrarily on exceptional inputs, for example by using the normalized fair lift there, always retaining \(D\eta=\nu\). The comparison process need not be stationary. It runs on the full space even if \(\pi\) was supported on the classical hull.

In one step averaged over the original inputs the relative entropy cost is \(K(\pi)\). Indeed the candidate \((\lambda/q)m_\pi\) has the same unordered pair distribution as \(\pi\), and the pair determines the input. Its conditional probabilities within a pair are exactly those of the comparison. By the chain rule the path cost for \(n\) steps is \(nK(\pi)\), so the original terminal distribution \(\pi\) also has cost at most this relative to the comparison terminal distribution \(\pi_n'\).

Under the comparison put \(\xi_j=\int q\eta/\lambda(\eta)\,d\pi_j'(\eta)\). Conditional on the input \(\nu\), the expectation of \(q\eta/\lambda(\eta)\) after one step is \(B\nu/\lambda(\nu)\), independently of the chosen pair. Consequently
\[
              \xi_{j+1}=B\xi_j/q .
\]
Already \(\xi_1\) is a symmetric probability even if \(\xi_0\) has a different mass. Hence \(\xi_{h+1}\) agrees with \(\rho\) on \(\mathcal P_h\). This last assertion needs only \(h\) further lifts of a probability with fair digit. Now apply the same probability kernel \(\eta\mapsto(x_0/\lambda(\eta))\eta\) to each terminal distribution, and restrict to \(\mathcal P_h\). Relative entropy cannot increase. This proves (3).

For example, if all the laws sampled from \(\pi\) are supported on a sublanguage whose admissible cells have total reference probability \(r\) in (3), then \(K(\pi)\ge-\log r/(h+1)\). Within a cell the marked digit \(x_0\) is known. The reference cell weight is \(x_0/(2q\,3^h)\).

## 3. A quantitative bound using a finite graph

Let
\[
  G(\eta)=(2\lambda(\eta)-3)^2,\quad
  V(\pi)=\int qG/\lambda\,d\pi,\quad
  L\ge\sup_{\eta\in\mathcal M}qG(\eta)/\lambda(\eta).
\]
For instance \(L=1/8\) is valid by absence of triples. A [uniform interval bound](fixed_cost.md) with limiting sign magnitude at most \(1/Q\) allows \(L=3/(Q(3Q-1))\). Use \(C_h\) from [the boundary-corrected variance](phase_coboundaries.md). For every \(h\ge0\),
\[
 \boxed{\quad
 V(\pi)\le C_h+L\sqrt{(h+1)K(\pi)/2} .\quad}                       \tag{4}
\]
In fact if \(V(\pi)>C_h\), the binary relative entropy of \(V(\pi)/L\) with respect to \(C_h/L\) is at most \((h+1)K(\pi)\).

Indeed repeat the calculation with terminal distribution \(\pi'_{h+1}\). For each stationary \(\eta\) write \(z_e\) for its start probability on an edge \(e\) of height \(h\), \(L_e\) for the output length and \(\Delta_e\) for the output discrepancy. For any potential \(f\) on the vertices, the sum of \(z_e\nabla f(e)\) is zero. By Cauchy–Schwarz with \(\sum L_e z_e=1\),
\[
        G(\eta)\le\sum_e z_e\,\frac{(\Delta_e-\nabla f(e))^2}{L_e}.
\]
Average with weights \(q/\lambda\) under \(\pi'_{h+1}\). The resulting edge weights equal \(1/(2\cdot3^h)\), by the partition identity for \(\xi_{h+1}\). Minimize in \(f\) to obtain \(V(\pi'_{h+1})\le C_h\). At the two terminal distributions, output a bit with conditional success probability \(qG/(L\lambda)\). Data processing gives the asserted binary bound by monotonicity in the smaller probability. Pinsker's inequality gives (4).

## 4. Detecting a cusp by a continuous perturbation

For any continuous convex \(G\) as in §1 put
\[
       R_G(s)=\max_{D_*\pi=\pi}
              \left\{s\int qG/\lambda\,d\pi-K(\pi)\right\}.
\]
This is a continuous convex function with \(R_G(0)=0\). Then
\[
              R'_{G,-}(0)=G(\rho),\qquad
              R'_{G,+}(0)=\int G\,d\sigma .                       \tag{5}
\]
Indeed a maximizer exists by compactness and upper semicontinuity. Any cluster point of maximizing probabilities as \(s\to0\) has zero cost, since \(K\ge0\) is lower semicontinuous and the integral is bounded. Apply (2) and use the two endpoint maximizers as competitors. For the digit square, (4) also gives for \(s\ge0\)
\[
                 R_G(s)\le sC_h+(h+1)L^2s^2/8 .
\]

Choosing \(G(\eta)=(\eta[w]-\rho[w])^2\) for each finite word \(w\), horizontal ergodicity is equivalent to differentiability at zero in every one of these tests. A single perturbation suffices by summing them with positive summable coefficients. The [continuous dual formula](law_pressure.md#6-an-equivalent-bound-by-continuous-test-functions) applies with the pair weights \(\lambda(\eta)e^{s qG(\eta)/\lambda(\eta)}/3\) in place of \(\lambda(\eta)^t\), giving \(e^{R_G(s)}\). Thus the conditions can be stated without knowing the ergodic decomposition.

These formulas characterize the required zero limits. They do not prove that the cusp is absent. Even the digit conclusion concerns the canonical probability. A transfer hypothesis such as [tight address counts](../entropy/Half_Depth.md) is still needed for this route to the prescribed word.
