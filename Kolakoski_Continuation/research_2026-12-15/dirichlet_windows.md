# A bound for whole window distributions

17 December 2026 · Proposed proof for review

Use the [strong-word experiment](dirichlet.md). Sample the whole word with probability proportional to \((|w|+4)^{-s}\), \(s>d\), and a starting site uniformly on its circle. Write \(\nu_{s,k}\) for the resulting \(k\)-digit law and \(\rho_k\) for the canonical law.

**Theorem.** For every integer \(k\ge1\) and every \(h\ge1\),
\[
 \boxed{\quad\|\nu_{s,k}-\rho_k\|_{\rm TV}
       \le \sqrt{1-q^{-h(s-d_0)}}+
           \frac{4Z(s+1)}{Z(s)}+\frac{k-1}{q^h} .\quad}             \tag{1}
\]
Here \(q=3/2\), \(d_0=\log_q2\). The first term controls the cost of changing the word law. The others pay for sites introduced at the ends and for windows crossing a tile boundary.

In particular if \(d=d_0\), choose \(h=\lceil\log_q(k/(s-d_0))\rceil\) for \(s\) close to \(d_0\). The second term is \(O(s-d_0)\) by the root estimate and boundedness of \(Z(s+1)\). Since \(1-e^{-t}\le t\), the first term is at most \(\sqrt{h(s-d_0)\log q}\). This proves the growing-window assertion of the preceding theorem. For instance \(k=\lfloor\exp((s-d_0)^{-0.9})\rfloor\) is permitted.

## 1. An exact overlap identity

Start from an independent \(p_s\) word \(v\) and choose a uniform path of \(h\) padded integrations, arriving at \(w\). Each resulting word has a unique ancestor and path. Give this pair its fair-path probability \(R=p_s(v)2^{-h}\), and put
\[
                         X=\frac{a_w}{q^h a_v}.
\]
Then \(E_R X=1\). Indeed the average next multiplier is \(q\) on any equally weighted pair of complementary words. Repeated averaging over the last color removes each new multiplier in turn, ending with the exchange-symmetric input law. Equivalently, for fixed \(v\) the expected \(a_w\) is \(q^{h-1}\lambda_v a_v\).

Define the physical probability \(Q\) on the whole tree by \(Q(w)=R(w)X\) at depths at least \(h\) and zero elsewhere. At those same depths
\[
                  p_s(w)=q^{-h(s-d_0)} R(w) X^{-s}.
\]
For \(\alpha=1/(s+1)<1/2\) the powers of \(X\) cancel exactly, giving
\[
               \sum_w p_s(w)^\alpha Q(w)^{1-\alpha}
                          =q^{-h(s-d_0)\alpha}.                    \tag{2}
\]
In particular \(p_s\{\text{depth}\ge h\}\ge q^{-h(s-d_0)}\), by Hölder. The overlap identity includes all probabilities of short words, through the zero extension of \(Q\).

Write \(A=\sum_w\sqrt{p_s(w)Q(w)}\). Interpolate between the summands of \(A\) and \(Q\) by Hölder. The left side of (2) is at most \(A^{2\alpha}\). Cauchy–Schwarz on the product of the sum and difference of the two square roots now gives
\[
          \|p_s-Q\|_{\rm TV}\le\sqrt{1-A^2}
                             \le\sqrt{1-q^{-h(s-d_0)}} .            \tag{3}
\]
The estimate incurs a square root of the number of levels at small \(h(s-d_0)\). A sum of one-level total variation bounds would give a linear factor in \(h\).

## 2. Where the canonical law enters

For \(w\) from \(Q\) sample a uniform position among \(a_w\) positions, adjoining four formal positions to the physical sites. At a formal position choose any uniform physical site instead. This leaves the selected physical position uniform in \(w\), which has positive length. Each position before the replacement has probability
\[
                       \frac{p_s(v)}{2^h q^h a_v}
\]
for its specified path. Keep only sites belonging to the literal expansion of an original digit of \(v\), excluding the new pads, their descendants and the formal positions.

For a fixed original site and fixed \(v\), the entering color list on that digit is a permutation of the \(2^h\) path choices. Indeed at each step the parity correction is the length parity of the already known word to its left. It is known before choosing that step's color. Every literal position inside the image of a specified digit with a specified color list occurs once per such choice.

By exchange symmetry,
\[
             E_{p_s}\frac{\#_1(v)}{a_v}
       =     E_{p_s}\frac{\#_2(v)}{a_v}
       =     \frac{1-r_s}{2},\qquad r_s=4Z(s+1)/Z(s).
\]
Thus each digit, color list and legal offset has kept probability
\((1-r_s)/(2\cdot3^h)\). This is exactly \(1-r_s\) times its canonical probability, by the [tile partitions](phase_flows.md). The sum over legal offsets is \(1-r_s\) since the mean literal length for a fair seed and list is \(q^h\). This argument pays for **all** discarded positions by one term \(r_s\), uniformly in \(h\).

The starting address fixes the \(k\) digits unless the window crosses the end of the literal tile. Under the canonical law there are at most \(k-1\) bad offsets for each of \(2^{h+1}\) digit-list choices, giving a bad fraction at most \((k-1)q^{-h}\). Use a coupling matching all kept addresses. Then add (3), since choosing a site and reading a window cannot increase total variation. This proves (1).

## 3. Numerical bounds without assuming equality of exponents

Keep \(k,h\) fixed and let \(s\downarrow d\). From the first parent identity of the [change test](dirichlet.md) and the [fixed-cost estimate](fixed_cost.md),
\[
 (d-d_0)\log q\le H_d(r)-1\le
 B=\frac{1.71\cdot2.71}{2}r^2+
                 \frac{r^4(5-3r^2)}{(1-r^2)^2},\qquad r=1/84000.
\]
The last estimate uses the even powers as before. Hence the limiting upper bound from (1) is at most \(\sqrt{hB}+(k-1)q^{-h}\).

| Number of digits \(k\) | \(h\) | Upper bound on limiting total variation |
|---:|---:|---:|
| 10 | 36 | 0.000113 |
| 1,000 | 48 | 0.000130 |
| 1,000,000 | 66 | 0.000150 |
| \(10^{12}\) | 100 | 0.000184 |
| \(10^{100}\) | 602 | 0.000446 |

The [check](verify_dirichlet.py) squares positive rational inequalities to verify this table. Total variation here bounds the error for any event in the entire window. No union bound over its possible strings is needed.

**Scope.** This proof is about a distribution on the full tree. Even convergence of the sampled window law is an assertion about an average over sampled words. It does not establish concentration of every empirical word law, almost sure half-density under the canonical law, or ordinary half-density for the prescribed Kolakoski word.
