# Recovering the canonical digit variance from the counting tree

15 December 2026

Two length experiments occur in this project. The first integrates one digit, with new fair colors. The second adds two boundary sites at each step and generates the strong bispecial words used to count the smooth language. The shifted length of the second experiment is an exact mixture of countably many copies of the first. The copies can be strongly dependent. The mixing weights have finite entropy.

The main consequence is a **summable** comparison of the digit statistics in the two experiments. A second consequence computes the canonical excess speed \(J\) as the limit of successive entropy increments using just the *length histograms* of the strong words. No pairing of children with parents is required for this calculation.

## Statement

Use \(q=3/2,\ r=1/q\). In the literal experiment let \(L_j\) be the length of the output after \(j\) alternating run integrations, starting from a fair seed digit and choosing all entering colors independently and fairly. Let \(U_j\) be the mean digit sign in the row, with sign \(2x-3\) for digit \(x\). In the padded experiment start from \(12\) or \(21\), chosen fairly. Integrate with a fair color, then adjoin a site at each end of color opposite the adjacent run. Repeat with independent choices. These are the uniform generations of [the counting tree](complexity.md).

Use the following quantities, with expectation in the corresponding fair experiment. In the padded column \(B_j\) is the physical word length and \(\Delta_j\) the number of twos minus the number of ones.

| Quantity | Literal | Padded |
|---|---|---|
| Mean-one length | \(M_j=L_j/q^j\) | \(N_j=(B_j+4)/(6q^j)\) |
| Sign average | \(U_j\) | \(V_j=\Delta_j/(B_j+4)\) |
| Second moment at a site | \(A_j=E M_j U_j^2\) | \(D_j=E N_j V_j^2\) |
| Relative entropy | \(I_j=E M_j\log M_j\) | \(K_j=E N_j\log N_j\) |
| Increment | \(a_j=I_{j+1}-I_j\) | \(b_j=K_{j+1}-K_j\) |

The four added units in the denominator of \(V_j\) have sign zero. For a sequence \(x=(x_j)_{j\ge0}\), set
\[
        (Wx)_j=\sum_{i=0}^j \tfrac13 r^i x_{j-i},\qquad
        G_j=(WI)_j-K_j,\qquad H_*=\log 6+2\log q .
\]
Then
\[
 \begin{split}
 &0=G_0\le G_j\le G_{j+1}\le H_*,\\
 &16(G_{j+1}-G_j)\ \le\ (WA)_j-D_j\ \le\ 18(G_{j+1}-G_j),\\
 &\sum_{j\ge0}|A_j-D_j|\le4+18H_*,\qquad
   \sum_{j\ge0}|a_j-b_j|\le4a_0+H_* .                             \tag{1}
 \end{split}
\]
In particular
\[
 \boxed{\quad \lim D_j=A_\infty,\qquad
     \lim (K_{j+1}-K_j)=J,\qquad
     \lim(I_j-K_j)=2J+\lim G_j .\quad}                            \tag{2}
\]
Here \(A_\infty\) is the canonical mean square of the limiting digit sign average, and \(J\) is the excess log length growth at a canonical site. Both vanish precisely for canonical almost sure half-density. The two limits \(A_\infty,J\) concern a stationary sampling law. Whether the distinguished classical sequence has ordinary half-density remains a separate problem.

More generally, the probability laws of \(V_j\) under the size weights \(N_j\) converge weakly to the canonical distribution of the limiting digit sign average. Giving weight proportional to \(B_j\) and dividing the discrepancy by \(B_j\) produces the same weak limit.

## Coupling by birth of a site

Label two letters at each stage \(i\ge0\) by \(\alpha=(i,s)\) with \(s\) left or right. At \(i=0\) these are the two initial letters. At \(i>0\) they are the two new boundary letters. Follow just the literal descendants of each such letter thereafter. They remain consecutive and disjoint, and together partition each padded word.

For \(j\ge i\) let \(M_{\alpha,j}\) be the length of these descendants divided by \(q^{j-i}\), and \(U_{\alpha,j}\) their mean digit sign. For \(j<i\) put \(M_{\alpha,j}=1,\ U_{\alpha,j}=0\). For each fixed \(\alpha\), the process from \(i\) on has the literal law. In fact the birth letter is fair, since flipping the new integration color complements the whole padded output. Given the past at each later step, the first color entering a particular descendant group is also fair. It differs from the new independent color by a flip determined by the group's starting index.

Put \(w_{i,s}=r^i/6\), so that \(\sum_\alpha w_\alpha=1\). We have the **pathwise** identities
\[
       N_j=\sum_\alpha w_\alpha M_{\alpha,j},\qquad
       N_j V_j=\sum_\alpha w_\alpha M_{\alpha,j} U_{\alpha,j}.
                                                                    \tag{3}
\]
Indeed for \(i\le j\) each term counts physical length or discrepancy in units \(1/(6q^j)\). The total weight for \(i>j\) is \(4/(6q^j)\), giving exactly the shift in \(B_j+4\). A future birth has zero sign up to that time. In particular the shift has an interpretation using the entire future list of additions.

The entropy of the discrete weights is \(-\sum w_\alpha\log w_\alpha=H_*\), since the mean birth index is two. By convexity of \(x\log x\), \(G_j\ge0\). Using (3),
\[
   G_j=E\sum_\alpha w_\alpha M_{\alpha,j}
                     \log\frac{M_{\alpha,j}}{N_j}\le H_* .
\]
Indeed each ratio is at most \(1/w_\alpha\) and \(E M_{\alpha,j}=1\). One may group all future births into one atom at each fixed height.

## The loss at one step

At the two possible final orientations the mean sign changes sign and the length is the same. This holds for both experiments, including the choice at index zero. In the padded case
\[
                 B_{j+1}+4=q(B_j+4)+\Delta_j/2 .
\]
The two new likelihoods are therefore the old one times \(1\pm U_j/3\) or \(1\pm V_j/3\) up to the choice of sign. Averaging gives
\[
 a_j=E M_j F(U_j),\quad b_j=E N_j F(V_j),\qquad
 F(t)=\tfrac12\{(1+t/3)\log(1+t/3)+(1-t/3)\log(1-t/3)\}.
\]
Since \(I_0=0\), \(G_{j+1}-G_j=(Wa)_j-b_j\). By (3) the latter difference is the mean of a Jensen gap for \(F\), with weights \(w_\alpha M_{\alpha,j}/N_j\), multiplied by \(N_j\). The corresponding gap for the square function is \((WA)_j-D_j\). On \([-1,1]\),
\[
                   1/9\le F''(t)=1/(9-t^2)\le1/8 .
\]
Subtract \(t^2/18\) from \(F\), or subtract \(F\) from \(t^2/16\), and apply convexity. This gives the first two lines of (1).

For the remaining claims recall that under canonical site sampling \(U_j\) is the sign average of the enclosing \(j\)-tile. Under this law both \(A_j\) and \(a_j\) are nonincreasing by conditional Jensen, and converge by [reverse martingale convergence](../background/985.md). The limit of \(a_j\) is \(J\), either by the component formula for \(F\) using complement symmetry, or by the limit of \(I_j/j\) in [the pressure proof](length_pressure.md).

For any nonnegative nonincreasing sequence \(x_j\) starting at \(x_0\), extend it by zero at negative indices. The sum of absolute differences between this extended sequence and its delay by \(i\), over nonnegative indices, is at most \(2i x_0\) by telescoping. Thus
\[
                   \sum_{j\ge0}|x_j-(Wx)_j|\le 4x_0 .
\]
Apply this to \(A,a\), and use \(G_j\le H_*\) and the nonnegative gaps above. This proves (1), hence the first two limits of (2). For the last one, \(I_j-I_{j-i}\to iJ\) for fixed \(i\), with the difference between zero and \(i a_0\) even when \(j-i<0\) under zero extension. Average over the birth index and use dominated convergence.

For any twice continuously differentiable test function \(f\) with \(f(0)=0\), the absolute gap in (3) for \(f\) is at most \(\|f''\|_\infty/2\) times that for the square. Thus this gap tends to zero. The delayed average of the literal test integrals converges to the canonical limiting integral, by bounded convergence and the probability weights on delays. Subtract a constant and approximate continuous functions by polynomials to obtain the weak convergence. Finally the total shifted mass due to the four extra units tends to zero, and \(B_j\to\infty\) uniformly. This proves the unshifted version too.

## Tests and finite measurements

Here are three different conclusions using only the sequence \(K_j\) from the strong length histograms.

1. \(K_j=o(j)\) on one unbounded sequence is equivalent to canonical almost sure half-density. Equivalently, \(\liminf b_j=0\), by (2).
2. Bounded \(K_j\) on one unbounded sequence is equivalent to **all** the conditions in [the length regularity theorem](regularity.md). Indeed \(I_j\) and \(K_j\) are nondecreasing and
\[
                       0\le I_j-K_j\le H_*+2a_0 .
\]
3. For the prescribed classical word let \(\Gamma_N\) be the mean full-address multiplicity in the first \(2\cdot3^N\) sites. A sufficient test for ordinary half-density is that \(\Gamma_N(1+K_N)=o(N)\). In fact \(I_N\ge N A_N/18\) by the entropy bound and monotonicity. Now use (13) in [the overlap proof](overlap.md). Bounded \(K_N\) allows even \(\Gamma_N=O(N)\) by the stronger summability argument there and in the regularity proof.

These tests involve different levels of information. The total counts \(P_{\rm sm}(n)\) alone give the second differences counting strong words at each length, combined across generations. The present calculation uses the **generation** at each length as well.

For a histogram with length \(l\) and count \(c_l\) in generation \(j\), the exact formula is
\[
 K_j=\frac{\sum_l c_l(l+4)\log(l+4)}{12\cdot3^j}
                              -\log 6-j\log q .
\]
The [integer verifier](verify_mixture.py) also evaluates \(I_j\) with a running total from the [seed-2 histograms](data/seed_hist.csv.gz), using the one singleton and the contributions at all heights up to \(j\). For positive integer \(n\), write \(n=2^b(i/1024)(1+x)\) with \(1024\le i<2048\) and \(0\le x<1/i\) by rounding the mantissa down. Use the [rational log routine](verify_dilation.py) at the grid points, and the alternating series for \(\log(1+x)\) through degree six, with error at most \(1/(7\cdot1024^7)\). Rounding outward after each sum gives the [table](data/mixture.csv) in units of \(10^{-15}\).

At generation 30 the intervals are
\[
 \begin{aligned}
 0.149169983159346&\le I_{30}\le0.149169983159347,\\
 0.001163242235782&\le K_{30}\le0.001163242235783,\\
 0.148005101512290&\le G_{30}\le0.148005101512291 .
 \end{aligned}
\]
The last observed increment \(b_{29}\) lies between \(852571\) and \(852572\) times \(10^{-15}\). It is much smaller than \(a_{29}\). The summable comparison gives no guarantee that \(b_{29}\) is an upper bound for \(J\).
