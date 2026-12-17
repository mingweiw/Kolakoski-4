# A quantitative reduction to the two phase permutations

15–16 December 2026

The [recursive energy estimate](phase_transfer.md) now gives a lower bound at **all** depths and ranks. Its lower bound at fixed rank decreases exponentially, leaving the asymptotic criterion here open.

The two permutations in this test use the input digits 1 and 2 **separately**. The test involves no word counts, sampling of the classical sequence, or averaging over a smooth driver. A difficulty in such a reduction is that the phase graph has uniform vertex measure whereas the canonical physical row weights a tile by its length. We control the change of measure by a calculation for two neighboring seed-2 tiles.

## The graphs and the result

Write \(q=3/2,\ D_h=2\cdot3^h\). On \(\{1,2\}^h\) let \(g_a\) be the phase permutation obtained by reading one digit \(a\). It changes the first color \(i\) to \(3-i\) and applies \(g_i^a\) in depth \(h-1\) to the rest of the phases. Depth zero is trivial. These are the run-decoding permutations studied by [MacAulay](https://arxiv.org/abs/2605.14234v1). They commute with flipping the last color. Use uniform probability on the \(2^h\) vertices. Define
\[
 \delta_h=\min_{0\ne F\ {\rm odd}}
 \frac{\|F-F\circ g_1\|_2^2+\|F-F\circ g_2\|_2^2}
      {4\|F\|_2^2}, \tag{1}
\]
where odd means that flipping the last color negates \(F\). This is one minus the largest eigenvalue of the normalized undirected adjacency operator on that subspace. The restriction isolates the new part of each binary cover.

Let \(L_j(a,\phi)\) and \(D_j^*(a,\phi)\) denote the length and the number of twos minus ones of the \(j\)-tile with top digit \(a\) and entering colors \(\phi\). Put
\[
 A_j=\frac1{2\cdot3^j}\sum_{a,\phi}\frac{D_j^*(a,\phi)^2}{L_j(a,\phi)},\quad
 c_m=\min_\phi \frac{L_m(2,\phi)}{q^m},\quad
 M_m=\max_\phi \frac{L_m(2,\phi)}{q^m}.
\]
By tile averaging \(A_j\) decreases to a limit \(A_\infty\).

**Theorem.** If the canonical horizontal law \(\rho\) is nonergodic, then for every fixed \(m\ge1\),
\[
 \boxed{\displaystyle
 \limsup_{h\to\infty}\delta_h
 \ \le\ \frac{95\cdot33}{32\cdot17}
            \frac{M_m}{c_m}\,(A_m-A_\infty) .} \tag{2}
\]

For example \(m=26\) alone shows that
\[
 \limsup_{h\to\infty}\delta_h\ \ge\ 0.0000075
 \quad\Longrightarrow\quad \rho\text{ is horizontally ergodic}. \tag{3}
\]
The finite input to the implication is certified below. We do **not** prove its antecedent. Each individual gap is positive, which by itself gives no uniform lower bound. A proof of the antecedent would give almost sure ordinary half-density and canonical word frequencies under \(\rho\). A separate transfer is needed for the distinguished fixed word.

## Two edges in the seed-2 graph

For an observable on a marked hierarchy, denote by \(U_j\) its average within the whole containing \(j\)-tile. We use only observables for which the average is a function of the unmarked type. Write \(a_j=E_\rho U_j^2\). In a larger tile the smaller tiles have their actual length weights, so
\[
 E_\rho (U_j-U_{j+s})^2=a_j-a_{j+s} . \tag{4}
\]
The digit sign \(2x_0-3\) gives \(U_j=D_j^*/L_j\) and \(a_j=A_j\).

For seed 2 write \(W_j(\phi)=L_j(2,\phi)/q^j\). In this proof \(W_j\) denotes a normalized length. Consider the two ordered pairs of phases
\[
 (\phi,\psi)=(\phi,g_2\phi)\quad\text{or}\quad
 (\phi,\psi)=(\phi,g_1 g_2\phi),
\]
with maps applied from right to left. These are the endpoint phases of the two 2's in the strings \(22\) and \(212\), respectively. Write \(W,W'\) for the two normalized lengths and \(U,U'\) for the two seed-2 averages. With expectation over uniform \(\phi\),
\[
 E\frac{WW'}{W+W'}(U-U')^2
 \ \le\ K_s(a_j-a_{j+s}),\qquad
 \begin{array}{c|rr}
 \text{string}&s&K_s\\ \hline
 22&1&6\\
 212&5&486/50
 \end{array} . \tag{5}
\]

Indeed, enumerate the \(2^{s+1}\) upper types of height \(s\). At \(s=1\) their words include one occurrence of \(22\). At \(s=5\) they include 50 occurrences of \(212\), counted with multiplicity over types. This last count can be checked by starting with 1 and 2 and replacing each word by its two alternating integrals five times. Different such occurrences in one word use disjoint endpoints, since \(21212\) would have three consecutive singleton runs. At the first 2 of a selected pair the entering lower phases are uniform when the initial lower phases range over all choices, by bijectivity. At the two endpoints, the weighted squared differences from the enclosing average cost at least
\[
 \min_t\big(W(U-t)^2+W'(U'-t)^2\big)=\frac{WW'}{W+W'}(U-U')^2 .
\]
Sum these contributions over all the selected pairs in the full tiles. The normalization in (4) is \(2\cdot3^{j+s}\), whereas the sum for one upper occurrence carries \(2^j q^j\). Thus the constant in (5) is \(2\cdot3^s\) divided by the number of occurrences. This argument uses the upper list of actual alternating integrals, so the two designated endpoint subtiles really do coexist.

## Comparing length weights without a bound on their ratio

Fix \(m\) and continue the phase list downward by fair bits. For either edge use the phase prefixes \(\phi,\psi\) at every depth, and put
\[
 r_j=W_j(\phi)/W_m(\phi),\qquad t_j=W_j(\psi)/W_m(\psi)\qquad (j\ge m).
\]
The length after \(j\) integrations is determined before choosing the last color. That color, still fair, flips both final discrepancies simultaneously, since each phase permutation commutes with the last flip. The next two likelihoods are therefore conditionally
\[
 (r_{j+1},t_{j+1})=\big(r_j(1\pm b),t_j(1\pm b')\big),\qquad
 b=\tfrac13 D_j^*/L_j,\quad b'=\tfrac13 (D_j^*)'/L_j' .
\]
Take the values of \(b,b'\) for one of the two choices. The sign is common, and the values themselves may have opposite signs. In particular \(r_j,t_j\) are nonnegative martingales from value 1, using the filtration through color \(j-1\).

For \(H(r,t)=(r-t)^2/(r+t)\), direct expansion gives the conditional increment
\[
 E[H(r_{j+1},t_{j+1})\mid\phi_1,\ldots,\phi_{j-1}]-H(r,t)
 =
 \frac{4r^2t^2(b-b')^2}
      {(r+t)^3\big(1-((rb+tb')/(r+t))^2\big)}, \tag{6}
\]
where \(r=r_j,t=t_j\). Use \(|b|,|b'|\le1/3,\ 4rt\le(r+t)^2\) and
\(rt/(r+t)\le WW'/[c_m(W+W')]\). The right side is bounded above by
\[
 \frac1{8c_m}\frac{WW'}{W+W'}(U-U')^2
\]
for the digit-sign averages. This is the reason for using \(H\) in place of directly bounding an increment of the squared difference of square roots. Now \((\sqrt r-\sqrt t)^2\le H(r,t)\). Summing (5) and (6) starting at \(m\) gives
\[
 \limsup_{h\to\infty} E(\sqrt{r_h}-\sqrt{t_h})^2
 \ \le\ \frac{sK_s}{8c_m}(A_m-A_\infty). \tag{7}
\]
Here \(\sum_{j\ge m}(A_j-A_{j+s})=\sum_{j=m}^{m+s-1}(A_j-A_\infty)\). No uniform integrability of the infinite length martingale is assumed.

## Producing odd functions with small energy

Assume nonergodicity. Label a component by 0 if it is the sole child of its parent, and by \(+1,-1\) for complementary siblings, ordered by their first differing cylinder probability in a fixed enumeration. Let \(B\) be the resulting label of the horizontal component of a \(\rho\)-sample. Its second moment is the split probability \(p\) of the parent under \(\tau\), since the run parent sends the canonical component law \(\sigma\) to \(\tau\). By the [parity calculation](../background/650.md) and [sibling constraint](../background/15.md), \(p\ge13/22\) using only the absence of triples for the digit bound.

Let \(B_j=E_\rho[B\mid z_j]\) where \(z_j\) is the marked address. It is a function of the unmarked type by stationarity within each component, and is odd under the last color flip by complementation. The addresses generate the row up to null sets, so \(E_\rho B_j^2\to p\). For these increasing information fields the projection identity is
\[
 E_\rho(B_j-B_{j+s})^2=E_\rho B_{j+s}^2-E_\rho B_j^2\ \longrightarrow\ 0 . \tag{8}
\]
Thus the **pair argument** proving (5) applies to the \(B_j\)'s with the right side replaced by \(K_s\) times (8). It uses only the squared difference on the left side of (4). The prediction variance increases with the information available.

On the \(h\)-bit graph take the odd function
\[
 F_h(\phi)=\sqrt{W_h(\phi)/W_m(\phi)}\, B_h(2,\phi),\qquad h>m .
\]
The seed-1 types have total physical probability \(1/3\) for all \(h\ge1\). This follows from the uniform trit at the highest marked run. Since the seed-2 contribution to \(E_\rho B_h^2\) is \(\tfrac12 E_\phi W_h(\phi)B_h(2,\phi)^2\),
\[
 \liminf_h\|F_h\|_2^2\ge 2(p-1/3)/M_m\ge 17/(33M_m). \tag{9}
\]
For either edge,
\[
 |F_h(\phi)-F_h(\psi)|\le |\sqrt{r_h}-\sqrt{t_h}|
       +\sqrt{\min(r_h,t_h)}\,|B_h(2,\phi)-B_h(2,\psi)|.
\]
The second term tends to zero in \(L^2\) by (8) and the pair argument, because \(\min(r_h,t_h)\le 2WW'/[c_m(W+W')]\) at depth \(h\). By (7), the upper limits of the two edge norms are at most
\[
 \sqrt6\,u,\quad \sqrt{48.6}\,u,\qquad
 u^2=(A_m-A_\infty)/(8c_m).
\]
Use \(g_2\) as a change of variables. The \(g_1\) difference has norm at most the sum of the two edge norms. Since \(6+(\sqrt6+\sqrt{48.6})^2<95\), (1) and (9) prove (2).

## A finite input to (3)

For each length \(l\), add the squared discrepancies of all height-\(m\) types having that length and last color 1. Call the resulting integer \(S_l\). The other last color contributes an identical sum. With \(K=2^{30}\), compute
\[
 Y=\sum_l \left\lceil K S_l/l\right\rceil,\qquad
 A_m\le Y/(K3^m).
\]
The [integer table](data/phase_certificate.csv) from [phase_certificate.cpp](phase_certificate.cpp) at \(m=26\) gives \(Y=864645557443442\), minimum seed-2 length 18919 and maximum length 77618. The maximum is achieved for seed 2 since expanding 1 gives a prefix of the expansion of 2 with the same phase list. Consequently the right side of (2) is no larger than
\[
 \frac{95\cdot33\cdot77618\cdot864645557443442}
      {32\cdot17\cdot18919\cdot2^{30}\cdot3^{26}}
 < \frac{75}{10^7}.
\]
All comparisons in this certificate are integer comparisons. Numerical eigenvalues at individual heights have a different role. They suggest what lower bound one might try to prove and are not used in the implication.

## Certified finite lower bounds and numerical estimates

An odd function on the \(h\)-bit graph is specified by its values on the \(n=2^{h-1}\) representatives with last color 1. On these representatives let \(C\) be the symmetric signed adjacency matrix. Reading the seed \(a\) contributes a forward arrow \(\phi\to g_a\phi\) on the first \(h-1\) colors with sign \((-1)^{L_{h-1}(a,\phi)}\), since an odd length changes the last color. Include its reverse with the same sign. Add all arrows with multiplicity and divide by four. Thus \(\delta_h=1-\lambda_{\max}(C)\) and each absolute row or column sum is at most one.

[phase_powers.cpp](phase_powers.cpp) starts at each coordinate vector scaled by \(Q=2^{58}\). It applies \(C\) successively \(t=96\) times, truncating each coordinate toward zero to an integer after every step. Each truncation costs at most one in the maximum norm. Consequently the worst final absolute column sum \(Y\) in [the power table](data/phase_powers.csv) gives
\[
 \|C^t\|_1\le (Y+nt)/Q,\qquad
 \delta_h\ge 1-\big((Y+nt)/Q\big)^{1/t}.
\]
The first norm is the induced matrix 1-norm. No floating point arithmetic is needed. In particular
\[
 \boxed{\qquad \delta_h\ge 0.0860 \qquad (2\le h\le14). \qquad}
\]
For \(h=14\), the numerator before the error allowance is \(50\,991\,622\,921\,194\) and \(nt=786432\). The check is \((Y+nt)500^{96}\le Q\,457^{96}\) in integers. For \(h=1\) the two permutations both flip the bit and the odd gap is 2.

Separate [numerical estimates](data/phase_numeric.csv) use [phase_numerics.py](phase_numerics.py). The script solves a sparse symmetric eigenproblem and rounds the trial vector to integers before evaluating its Rayleigh quotient. Such a vector provides an **upper** bound on the gap. In particular using a computed eigenvalue as a certified lower bound would reverse the logic of the test.

| Height | Rigorous lower bound from the power table | Numerical gap estimate |
|---:|---:|---:|
| 8 | 0.1616 | 0.165714 |
| 10 | 0.1067 | 0.112104 |
| 12 | 0.0892 | 0.095903 |
| 14 | 0.0860 | 0.095475 |
| 16 | | 0.095596 |
| 18 | | 0.094692 |
| 20 | | 0.094866 |

The short finite range does not control later gaps. The [recursive inequality](phase_transfer.md) now propagates a lower estimate between levels and the [cover construction](phase_edge.md) gives an upper bound on gaps at all sublinear ranks. Transitivity alone gives only positivity at a fixed level. Indeed at a fixed first bit \(i\), the four two-step actions have sections \(g_{3-i}^b g_i^a\), \(a,b\in\{1,2\}\). Their quotients generate both generators one level lower. Induction proves transitivity, hence a function invariant under both permutations is constant and cannot be nonzero and odd.

### Extending the length calculation to 30

The same integer test at \(m=30\) sums over \(1,073,741,824\) complementary pairs. The ceiling sum is \(13,612,731,398,784,476\), with seed-2 lengths from 95,689 to 393,053. Thus \(A_{30}<6.158\cdot10^{-8}\), and under nonergodicity the right side of (2) is less than \(1.4576\cdot10^{-6}\). In particular, it would suffice to prove a limsup gap at least this large. The [remote phase argument](phase_tail.md) substantially reduces that threshold again. None of these asymptotic gap conditions follows from the numerical eigenvalues.
