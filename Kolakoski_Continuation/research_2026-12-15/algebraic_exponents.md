# Arithmetic restrictions on the two word-count exponents

16 December 2026 · Proposed proof and finite comparisons

Write \(P_W(n)\) for the number of different length-\(n\) factors anywhere in \(W=221121\ldots\), and \(C_W(n)\) for the total probability of these words under the canonical smooth law. Use the [exponents](classical_complexity.md)
\[
        P_W(n)=n^{1+d_W+o(1)},\qquad C_W(n)=n^{1-\tau_W+o(1)} .
\]
Suppose the bilateral hull \(X_W\) has a **finite** set of horizontal ergodic probabilities. No bound on its cardinality is assumed unless stated.

**Theorem 1.** The excess exponent \(d_W\) is either rational or transcendental. If it is rational and positive, there are at least **306 pairwise disjoint minimal subshifts** in \(X_W\). Some more specific lower bounds are as follows.

| Proposed \(d_W\) | Necessary number of disjoint minimal subshifts |
|---|---:|
| Any positive rational | 306 |
| \(1/3,\ 1/2,\ 2/3,\ 4/5,\ 5/6\) | 359 |
| \(3/4\) | 718 |

In particular an algebraic irrational exponent of word growth, such as \(\sqrt 2\) for \(1+d_W\), would imply **infinitely many** ergodic probabilities. If the number of such probabilities is at most 305 and \(W\) is nonmorphic, its word-growth exponent must be transcendental. At zero excess the [finite-law criterion](law_cycles.md#2-exact-formulas-when-the-ergodic-laws-are-finite) gives morphicity.

**Theorem 2.** If a smooth word is missing and all cycles of ergodic probabilities have period at most 12,294, then \(\tau_W\) is rational or transcendental. A rational value requires a cycle of length at least **401**. If the period bound is 400, the canonical mass exponent \(1-\tau_W\) must therefore be transcendental. The numerical comparisons in both theorems use the [height-33 bounds](growth.md). They give necessary conditions only.

## 1. Which cycles control the ordinary count?

For a horizontal ergodic probability \(e\), write \(s_e\) for its period under normalized run differentiation, \(b_e\) for the number of complement-invariant probabilities on that cycle, \(z_e=b_e/s_e\), \(r_e\) for the geometric mean of the mean digits and \(R_e=r_e^{s_e}\). The [finite-cycle formulas](law_cycles.md#2-exact-formulas-when-the-ergodic-laws-are-finite) read
\[
      d_W=\max_e\frac{z_e}{\log_2 r_e},\qquad
      \tau_W=\min_e\frac{\log_2 3-z_e}{\log_2 r_e}.                 \tag{1}
\]
If the language is full, finiteness forces the canonical probability to be the only one. Then \(\tau_W=1\) and \(d_W=\log 2/\log(3/2)\) is irrational by prime factorization and transcendental by Gelfond–Schneider. Henceforth take a proper language, so \(b_e\le\lfloor s_e/2\rfloor\).

Assume \(d_W>0\) and choose **any** maximizing \(e\) in (1). Every ergodic probability \(f\) supported in \(X_e=\operatorname{supp}e\) satisfies
\[
                  z_f\ge z_e,\qquad r_f\le r_e
\]
by [the order on supports](speed_order.md). Either strict inequality would improve the maximum. Thus both are equalities for every such \(f\). The second theorem there gives \(f=e\). This also shows \(X_e\) is minimal, since a proper nonempty invariant closed subset would support an ergodic probability. Every phase of this cycle likewise has minimal support and is the only invariant probability there. Different phases have disjoint supports. In particular these are \(s_e\) disjoint minimal subshifts. Moreover
\[
                     \gamma=2^{b_e}R_e
\]
is a Perron number by the same theorem. This argument also gives minimal uniquely ergodic supports for every cycle maximizing the [pressure](law_cycles.md) at any strictly negative order, since the two inequalities again act in the same direction.

## 2. Using algebraicity

Write \(s=s_e,\ b=b_e,\ R=R_e\). Then \(R>1\) is algebraic and \(R^{d_W}=2^b\). By the Gelfond–Schneider theorem a real algebraic irrational \(d_W\) is impossible. If \(d_W\) is rational, some positive integer power of \(R\) is an integer power of 2, and the same holds for \(\gamma\). Thus all its conjugates have the same modulus. The strict dominance of a Perron number forces \(\gamma\) rational, hence an integer. Prime factorization gives
\[
                        R=2^p,\qquad p\in\mathbb Z_{>0},\qquad
                        d_W=b/p .                                 \tag{2}
\]
The restriction on \(b\) is important when \(d_W\) is specified.

All cycle speeds satisfy
\[
              A=1.499984389662743\le r_e\le
                     1.500015600271525=B .                         \tag{3}
\]
For example use the lower and upper [growth bounds for a single digit 2](growth.md) over every list of colors. At height \(hs\), the mean tile size at starts is \(R^h\), the seed 2 has probability at least \(1/3\), and a seed 1 is dominated by a seed 2 with the same colors. Take roots. The [exact check](verify_minimal.py) finds the first possible \((s,p)\) with \(A^s\le2^p\le B^s\) at \((306,179)\). Requiring \(pd_W\) integral and at most \(s/2\) gives \((359,210)\) or \((718,420)\) in the indicated rows. This proves Theorem 1.

## 3. A separation between nested symmetry patterns

The two comparisons from §1 go in opposite directions for the minimum defining \(\tau_W\). We need a stronger version of the first one. Whenever \(X_f\subseteq X_e\),
\[
       z_f>z_e\quad\Longrightarrow\quad
                   z_f-z_e\ge\frac1{\max(s_f,s_e)} .               \tag{4}
\]
To prove this, align the two cycles at the given phases. Their periodic binary records of complement symmetry then satisfy pointwise inclusion by [the support argument](speed_order.md#1-what-an-inclusion-of-supports-preserves). In a residue class modulo \(\gcd(s_e,s_f)\), every position of one record meets every position of the other by the Chinese remainder theorem. Hence if the first record has any 1 there, the second must be all ones there. In a class with strict gain one either adds at least one position of the second record to an empty first class, or fills at least one missing position of the first. The total gain is at least \(1/s_f\) or \(1/s_e\) respectively.

Let \(a=\log_2 A,\ c=\log_2 B,\ l=\log_2 3\). Suppose all periods are at most \(M\). If \(e\) attains the minimum for \(\tau_W\), then every \(f\) satisfies
\[
           z_f-z_e\le\tau_W(\log_2 r_e-\log_2 r_f)
                                   \le (l/a)(c-a).
\]
The checker proves \(12294(l/a)(c-a)<1\). Thus when \(M\le12294\) there can be no strict gain on any sub-support of \(X_e\). It follows from [the matrix argument](speed_order.md#4-when-the-orientation-choices-cannot-increase) that \(\gamma=2^bR\) is again a Perron number. Minimality of \(X_e\) was not needed here.

The same observation applies to pressure at positive order \(t\ge1\). When \(Mt(c-a)<1\), every maximizing cycle has the Perron property. In particular at order one this works through \(M=33\,313\), since \(33313(c-a)<1\). The exponential of that pressure is then algebraic, being a positive \(s\)-th root of \(\gamma\).

## 4. The canonical mass exponent

At the minimizing cycle,
\[
                           R^{\tau_W}=3^s/2^b .
\]
Apply Gelfond–Schneider as before. For rational \(\tau_W\), a positive power of \(\gamma\) is rational, so strict dominance makes \(\gamma\) an integer. This time prime factorization gives
\[
        R=3^u/2^v,\qquad u\ge1,\quad v\ge0,\qquad
                    \tau_W=s/u,\qquad sv=bu .
\]
Equivalently, with \(g=\gcd(s,b)\), the exponents \((u,v)\) are positive integer multiples of \((s/g,b/g)\), also when \(b=0\). Testing \(A^s\le 3^u/2^v\le B^s\) gives the first candidate \((s,b,u,v)=(401,0,148,0)\) for \(b=0\) and \((506,210,253,105)\) for \(b>0\). This proves Theorem 2.

[The verifier](verify_minimal.py) rounds series enclosures of logarithms outwards to form the candidate lists and checks each retained candidate by integer powers. Its extended mode also tests the indicator-set comparison and compares direct expansions over whole-row color choices with powers of the window matrix. None of these tests establishes finiteness of the ergodic laws.
