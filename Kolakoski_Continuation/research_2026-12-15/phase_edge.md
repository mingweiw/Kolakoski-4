# A spectral obstruction from the exact decoder relations

16 December 2026 · Computer-assisted proof for review

Write \(C_h\) for the [symmetric phase walk](phase_gap.md) on \(N=2^h\) vertices, and \(A_h=4C_h\) for its adjacency with multiplicities. In this note these are matrices. The odd space consists of functions changing sign on flipping the last bit. Let \(\delta_{h,j}\) be one minus its \(j\)-th largest eigenvalue of \(C_h\).

**Theorem.** A positive proportion of the eigenvalues in the odd space exceed \(0.90489\) for all sufficiently large \(h\). In particular
\[
              \limsup_{h\to\infty}\delta_{h,j_h}\le0.09511
                \quad\text{if}\quad j_h/2^h\longrightarrow0 .       \tag{1}
\]
This includes rank one and rank \(\lfloor(3/2)^h\rfloor\). The same assertion holds on the full graph. A stronger local conclusion is that on **every** infinite orbit the top of the spectrum of the symmetric walk exceeds \(0.90489\).

The bound is an **upper** bound on possible gaps. For comparison the [finite Rayleigh estimates](data/phase_numeric.csv) at heights 18 to 20 give gaps close to 0.095. In the other direction the [recursive inequality](phase_transfer.md) is a lower bound on gaps and is compatible with gaps tending to zero. Nothing here identifies a limiting value of the smallest gap.

The usual lower edge estimate from a four-regular tree would give only \(\sqrt3/2=0.8660\ldots\) in place of the displayed number. We use several true decoder levels first, and a tree only for the remaining sections. This retains the short relations responsible for many returns.

## 1. A graph covering all remaining depths

Use text order of actions and abbreviate the two input operations by \(X=g_1,\ Z=g_2\). The root flip \(F\) has
\[
                         Z=X F X,\qquad F^2=1 .
\]
See [the finite-word calculation](finite_inputs.md#1-sections-available-with-finite-words). Let \(H=\langle x,f\mid f^2=1\rangle\), the free product of an infinite cyclic group and a group of order two. Its Cayley graph for \(x,x^{-1},f\) is a tree. There is a homomorphism to the decoder group given by \(x\mapsto X,\ f\mapsto F\).

Keep \(k\) actual bits. On the \(2^k\) lists \(\phi\), for each of the two input digits make the ordinary integrations. Write \(\psi\) for the exit list. Replace each output 1 by \(x\) and each output 2 by \(xfx\) to obtain a reduced word \(w\). These directed templates \((\phi,\psi,w)\) give edges
\[
                    (\phi,g)\longrightarrow(\psi,gw),\qquad g\in H.
\]
Include the reverse edges in adjacency \(A\). Each of the two directed moves is a permutation. For any chosen tail \(\omega\), finite or infinite, send \((\phi,g)\) to \((\phi,\omega g)\) using the homomorphism. This respects every labeled edge, since \(w\) acts on the tail by exactly the remaining sequence of inputs. All marked closed walks therefore project to marked closed walks. Distinct arrow choices remain distinct in the count including multiplicities.

## 2. A finite lower bound on the spectral radius of the cover

Let the three directions be \(0=x,\ 1=x^{-1},\ 2=f\), with inverses denoted by a bar. Choose real Euclidean spaces \(E_s\), write \(E=\bigoplus_s E_s\), and use three contractions
\[
               J_s:E_s\longrightarrow\bigoplus_{j\ne\bar s}E_j .
\]
Regard each \(J_s\) as an operator on \(E\) by zero extension. Use \(J_w=J_{s_1}\cdots J_{s_l}\) for \(w=s_1\cdots s_l\), and \(J_\varnothing=I\). Choose a vector \(b_\phi\in E\) for each of the \(2^k\) lists, not all zero. For each template define
\[
    L(\phi,\psi,w)=
       \sum_{w=uv}\langle J_{u^{-1}} b_\phi,J_v b_\psi\rangle.
\]
Both empty pieces are allowed. We claim
\[
          \boxed{\displaystyle
              \sup\sigma(A)\ge
               \frac{2\sum_{(\phi,\psi,w)} L(\phi,\psi,w)}
                    {\sum_\phi\|b_\phi\|^2}.}                       \tag{2}
\]

Here is a direct proof using finitely supported real test functions. Root the tree at the identity. A nonroot vertex has type given by its last direction. At the three vertices of level one put independent centered random vectors \(z_g\in E_s\) of covariance \(I_s\) in their respective spaces. Make vectors at the next levels with
\[
                z_{gs}=J_{j,s}^{*}z_g+\xi_{gs}
                       \qquad (j=\text{type of }g,\ s\ne\bar j),
\]
where \(J_{j,s}\) is the block from \(E_s\) to \(E_j\). For a child of a level-\(n\) vertex take independent centered innovations of covariance
\[
                      2^{-n}(I_s-J_s^*J_s).
\]
This is possible by the contraction inequalities. The innovations are also independent of all earlier levels. At each level the sum of the covariances over vertices of any single type \(s\) is exactly \(I_s\). To see this, there are \(2^n\) children of that type at level \(n+1\), and by induction the inherited parts contribute \(\sum_{j\ne\bar s}J_{j,s}^*J_{j,s}=J_s^*J_s\).

For levels 1 through \(n\) put
\[
                     v(\phi,g)=\langle z_g,(b_\phi)_j\rangle
\]
at type \(j\), and zero outside. The expected squared norm is \(n\sum_\phi\|b_\phi\|^2\). For a directed template sum \(E[v(\phi,g)v(\psi,gw)]\) over all \(g\). Split the geodesic at its vertex closest to the root. For \(w=uv\) the two descending paths from this vertex have words \(u^{-1}\) and \(v\). If both are nonempty, their first directions differ since \(w\) is reduced. The two descendants are conditionally independent given the vector at the split, and for an empty path use that vector itself. Conditional expectations give exactly the corresponding two \(J\)-products in (2). Inadmissible downward starts from a given type have zero block. Summing over the split vertices on one positive level therefore gives the inner product in \(L\), by the covariance sums. Splits at the root give zero, by independence or by the truncated support. The number of contributing positive levels is
\[
                          (n-\max(|u|,|v|))_+ .
\]
Thus the ratio of expected quadratic form to expected squared norm tends to the right side of (2), including the factor two for the reverse arrows. Each such ratio is bounded by \(\sup\sigma(A)\). No random input model is being assumed for the actual graph.

## 3. Consequences on the original graphs

For each fixed \(l\), the normalized trace of \(C_h^{2l}\) is a mean of fractions of vertices fixed by specific words. Each fraction is nonincreasing in \(h\), by projection, so the trace divided by \(N\) has a limit \(m_{2l}\). The same limit holds for the normalized trace on the odd subspace. Indeed the even part has exactly the preceding action, giving the normalized odd moment as twice the full normalized moment minus the preceding full normalized moment. Odd moments vanish by bipartiteness for \(h\ge2\), using the first bit. Compact support in \([-1,1]\) implies a common weak limit for the two empirical spectral measures, since polynomials approximate continuous functions.

For every \(h\ge k\) the covering observation gives
\[
 \frac1N\operatorname{tr} C_h^{2l}\ \ge\
 c_{2l}:=2^{-k}\sum_\phi
       ((A/4)^{2l})_{(\phi,1),(\phi,1)} .
\]
Left translations on \(H\) preserve the graph. If a unit vector on a finite set of \(s\) vertices of the cover has Rayleigh quotient \(u>0\) for \(A/4\), the spectral theorem gives
\[
              u^{2l}\le\langle v,(A/4)^{2l}v\rangle
                                \le s\,2^k c_{2l}.
\]
The second bound uses positivity of the even power and the trace of its compression to those \(s\) vertices. Therefore \(\liminf_l m_{2l}^{1/(2l)}\ge \sup\sigma(A/4)\), by approximation with finite support.

For any \(b<\sup\sigma(A/4)\) with \(b>0\) there is a fixed even moment with \(m_{2l}>b^{2l}\). This gives a positive limiting lower bound on the proportion with absolute value greater than \(b\) in both spectra. Bipartiteness gives half the mass on the positive side. This proves the mechanism of (1). On any infinite phase orbit there is a vertex above each of the \(2^k\) lists by transitivity at height \(k\). At those vertices the same return count bounds \(c_{2l}\) by the \(2l\)-th power of the orbit operator norm. Bipartiteness gives equality of that norm with the top of the spectrum.

## 4. Integer check

[phase_edge.py](phase_edge.py) uses the [compressed witness](data/phase_edge.json.gz). A vector or matrix entry is stored as an integer with common denominator \(2^{50}\). For each matrix \(J_s\) the reverse block is zero by construction. With the denominator cleared the verifier checks strict diagonal dominance with positive diagonal of \(I_s-J_s^*J_s\). Directed templates are built from literal run expansions. For every split of an edge word of length \(m\), the corresponding two products have total length \(m\). Thus all terms of \(L\) have the **same** denominator for that word, after accounting for the two vectors. All remaining operations use integers and rational numbers.

To run the proof computation use

    python3 -B phase_edge.py

The search uses floating point only to propose matrices. The [reproduction notes](REPRODUCE.md) give its parameters. The asymptotic conclusion uses a fixed moment that may be very large. The argument gives no estimate here of the first height at which (1) becomes numerically informative.
