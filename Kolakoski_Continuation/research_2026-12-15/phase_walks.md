# Random inputs to the run decoders

16 December 2026 · Proposed consequences of the [energy certificate](phase_transfer.md)

Use \(N=2^h,\ R=7/5,\ \alpha=\log_2 R,\ d=1/\alpha=2.0600427\ldots\). A phase is a list of \(h\) entering colors, or an infinite list. Reading a digit \(i\) applies the corresponding permutation \(g_i\). Consider either of the following walks.

* The **lazy symmetric walk** stays still with probability \(1/2\) and makes each of \(g_1,g_2,g_1^{-1},g_2^{-1}\) with probability \(1/8\).
* The **positive walk** reads independent letters. It uses just \(g_1,g_2\), with the two probabilities each at least \(\varepsilon>0\). The probabilities may vary with time. Its first bit toggles deterministically.

Bounds below are uniform in all initial and target phases. For the positive walk the constants may depend on \(\varepsilon\). Smooth drivers have dependencies not assumed here. In particular the walk bounds alone do not give a frequency result for \(W\).

## 1. Statement

Let \(p_n(x,y)\) be the probability that, starting from \(x\), the phase after \(n\) steps is \(y\). At finite height let \(\pi_n(x,y)=1/N\) for the lazy symmetric walk. For the positive walk let it equal \(2/N\) on the allowed first bit, zero elsewhere. We take \(h\ge1\).
\[
 \begin{aligned}
      p_n(x,y)&\le C\big((1+n)^{-d}+1/N\big),\\
      |p_n(x,y)-\pi_n(x,y)|&\le C N^{-1}\exp(-cn/N^\alpha)
                                       &&(n\ge N^\alpha).           \tag{1}
 \end{aligned}
\]
On infinite lists, for either walk,
\[
                      \boxed{\quad p_n(x,y)\le C(1+n)^{-d}.\quad}     \tag{2}
\]
Three consequences emphasize that the exponent exceeds 2.

1. For any \(x,y\), the expected sum of the **times** of visits to \(y\) is uniformly finite. In particular every orbit is transient for the lazy symmetric walk. The positive walk visits each fixed vertex only finitely often almost surely, even with time-dependent probabilities.
2. Two independent walks have a uniformly bounded expected number of pairs of times at which their infinite lists agree. Their starts may coincide. More generally, fix **any deterministic sequence** \((y_j)\) of infinite lists. If \(0\le a<d-1\), almost surely the list at time \(n\) differs from all \(y_j\), \(0\le j\le n^a\), for every sufficiently large \(n\). Even the first \(\lceil b\log_2(n+1)\rceil\) bits suffice whenever \(b>a+1\). The reference sequence can for instance be the list of phases at the successive cuts of the classical word.
3. Every radius-\(r\) ball in any infinite orbit of the undirected two-generator graph has at least \(c r^{2d}\) vertices for all \(r\ge1\). The exponent is greater than \(4.12\).

At finite height the mixing time to any fixed accuracy, with the forced first bit allowed for, is \(O(N^\alpha)\), strictly smaller in order than \(\sqrt N\). The worst expected time to visit a target phase is \(O(N)\), and every starting phase has expected cover time \(O(N\log N)\). The same orders hold for visits to **seed and phase together** with independent fair input letters. See [the occupancy theorem](random_census.md) for the return and multiplicity limits on this space.

## 2. A norm argument with counting measure

Use counting measure in this proof. Consider a sequence of doubly stochastic transitions \(K\) on the \(M=2^l\) vertices of one phase graph such that for both \(T=K,K^*\)
\[
                      \|f\|_2^2-\|Tf\|_2^2\ge c_0 E_l(f),          \tag{3}
\]
where \(E_l\) also uses counting measure. The lazy transition \((I+C_l)/2\) satisfies this with \(c_0=1/2\), by its spectrum in \([0,1]\).

For a probability vector \(f\) let \(y=\|f\|_2^2\le1\). If \(y\ge 2/M\), take the smallest \(k\ge1\) with \(2^{-k}\le y/2\). Then \(k\le l\), \(R^k\le(4/y)^\alpha\). By (1) in the [energy comparison](phase_transfer.md),
\[
                    E_l(f)\ge c_1 y^{1+\alpha}.
\]
Hence after a step the squared norm is at most \(y-c_2 y^{1+\alpha}\). While above the threshold its negative power \(y^{-\alpha}\) increases by at least \(\alpha c_2\) per step. Squared norms are nonincreasing throughout. Thus after \(m\) steps in any order the squared norm is \(O((1+m)^{-d}+1/M)\). Split a product in the middle and use Cauchy–Schwarz on a row of the first part and a column of the second, proving the first bound of (1) for these products with \(M\) in place of \(N\).

For the centered estimate split into thirds. The starting and ending thirds give centered vectors with norms \(O(M^{-1/2})\) once the total length is at least any fixed positive multiple of \(M^\alpha\). On mean-zero vectors the middle third contracts the norm by \(O(e^{-cm/M^\alpha})\) using (3) and the full gap in the energy comparison. Taking the inner product proves the second bound. Small lengths are covered by increasing the constant. For \(M=1\) the centered estimate holds identically.

## 3. Why independent positive letters suffice

Start with first color \(i\). Over two positive letters this color is restored and the operator on the suffix is a convex combination of four unitaries
\[
                U_{ab}=X^a Z^b,\quad 1\le a,b\le2 ,
\]
where \(X,Z\) are the two digit operators on the suffix in the order \(i,3-i\). Each weight is at least \(\varepsilon^2\). For a convex combination \(K=\sum w_j U_j\) the loss of squared norm equals \(\sum_{i<j}w_i w_j\|U_i f-U_j f\|^2\). Retain the edges from \(11\) to \(12,21\). Their two norms are
\[
           a_0=\|(I-Z)f\|,\qquad b_0=\|(I-X)Zf\| .
\]
As \(\|(I-X)f\|\le b_0+2a_0\), we have \(4E_{h-1}(f)\le9(a_0^2+b_0^2)\). This proves (3) with \(c_0=4\varepsilon^4/9\). The adjoints give the same calculation with the two inverse operators in reverse order. Their undirected energy is unchanged. Apply §2 with \(M=N/2\), pairing letters and absorbing an unpaired letter by stochasticity. This proves (1). The same proof allows independent pairs with arbitrary joint probabilities uniformly bounded below.

The events of hitting the first \(h\) bits of a prescribed infinite list decrease to equality of the lists under the same random input. Sending \(h\) to infinity proves (2). For the second consequence of §1, split pairs of times by their larger time and condition on the other walk. The sum is bounded by \(C\sum_n(2n+1)(1+n)^{-d}\). For the deterministic sequence use the union bound and (1). The two series to sum have powers \(a-d\) and \(a-b\), both less than \(-1\).

## 4. Volume and finite hitting estimates

For any function of finite support \(S\) in an infinite orbit, (1) of the energy comparison in counting measure passes to that orbit. For each fixed \(k\), choose a finite height at least \(k\) that distinguishes every vertex of \(S\) and its neighbors. Assign the function values at those projected vertices and zero elsewhere. Every norm and the energy agree, since all possible incident edges are included. Choose the least \(k\) with \(2^k\ge2|S|\). Cauchy–Schwarz gives
\[
                    \|f\|_2^2\le C |S|^\alpha E(f).
\]
Write \(V(r)\) for the size of a ball about any vertex. Use the cutoff \((r-\operatorname{dist})_+\) at even integer radius \(r\ge2\). Its energy is at most \(C V(r)\) and its squared norm is at least \(r^2 V(r/2)/4\). Thus \(V(r)^{1+\alpha}\ge c r^2 V(r/2)\). Dividing by \(r^{2d(1+\alpha)}\) and iterating on dyadic radii gives \(V(r)\ge c' r^{2d}\), then monotonicity gives the assertion for all radii.

For finite hitting times take \(2N\) successive steps and count visits to one target. By the second bound of (1) the expected count is bounded below uniformly for large \(N\), even counting only the second half and the allowed parity. The first bound shows that after any visit the expected number of further visits within the block is uniformly bounded, using independence of subsequent inputs. Thus the probability of at least one visit is bounded below. One can take a larger fixed multiple of \(N\) to include the finitely many small levels. Repeating blocks gives an exponential tail in the number of blocks, and a union bound over targets gives the cover estimate.

For seed-and-phase states \((a,\phi)\) the transition is to \((b,g_a\phi)\) with \(b\) a fresh fair digit. From the second step on the entries follow the phase probabilities from \(g_a\phi\) at time \(n-1\), multiplied by \(1/2\) for the terminal digit. All the estimates apply with the state count \(2N\), including the same first-bit convention. This representation also proves transience and (2) for the infinite seed-and-phase chain.
