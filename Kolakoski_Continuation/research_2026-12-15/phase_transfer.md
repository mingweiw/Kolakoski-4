# A recursive lower bound for the phase gaps

16 December 2026 · Computer-assisted proof for review

The [two phase permutations](phase_gap.md) act on \(2^h\) vertices at height \(h\). Earlier power calculations gave explicit lower bounds through height 14. Here one inequality between successive graphs works at **every** height. Its certificate has fixed size, independent of the height.

Write \(C_h\) for the average of the two permutations and their inverses, \(E_h(v)=\langle v,(I-C_h)v\rangle\), and \(N=2^h\). Use real functions with **uniform probability** in the inner product. Set
\[
      R=7/5,\qquad \alpha=\log_2 R,\qquad d=1/\alpha>2.0600 .
\]
The number \(d\) here is a decay exponent for a random walk. It differs from the exponent used in the complexity problem.

**Theorem.** There is an absolute \(K\) such that for all \(h\ge1\), all \(1\le k\le h\), and every \(v\) on the phase graph,
\[
       \boxed{\quad \|v\|_2^2\le 2^{h-k}\|v\|_1^2+K R^k E_h(v).\quad}       \tag{1}
\]
If the squared norm is summed rather than averaged, the coefficient of the squared sum of absolute values is \(2^{-k}\). The theorem has several consequences.

* The full spectral gap and the odd gap \(\delta_h\) are at least \(c(5/7)^h\).
* If \(\lambda_1=0,\lambda_2,\ldots,\lambda_N\) are the eigenvalues of \(I-C_h\) in increasing order, then
\[
                 \lambda_{j+1}\ge c(j/N)^\alpha,\qquad 1\le j<N.       \tag{2}
\]
  This lower bound applies also to the \(j\)-th odd gap for \(1\le j\le N/2\).
* For every vertex the lazy walk has return probability \(O(t^{-d}+1/N)\) after \(t\ge1\) steps. The [walk proof](phase_walks.md) also works on every infinite phase orbit and gives a related result for random **positive** digit lists, with the forced parity taken into account.
* An [application to digit frequencies](phase_rate.md) uses the fact that \(R\) is strictly smaller than \(3/2\).

This still allows gaps tending to zero. It leaves open the uniform expansion needed by several [other tests](phase_information.md).

In the other direction the [free product construction](phase_edge.md) bounds all sublinear-rank gaps from above in the limit. In particular a long apparent plateau in signed return counts at length \(2h\) [cannot continue](reduced_returns.md).

## 1. Removing the first phase bit

Let \(H_h\) be the space on \(h\) bits, starting with \(H_0=\mathbb R\). At positive height write \(H_h=H_{h-1}\oplus H_{h-1}\), with factor \(1/2\) in the squared norm. On this splitting \(F\) switches the blocks and \(P=(I+F)/2\). Use the orthogonal operator \(Y\) defined recursively by
\[
                  Y'=\operatorname{diag}(YF,Y^2F),\qquad Y_0=F_0=I.
\]
Here and below a prime on a named operator means one level higher, and \(^{*}\) denotes adjoint. The digit operators are \(X=YF,\ Z=Y^2F\). They act on functions by composing with the corresponding forward permutation. Indeed the input first bit \(i\) gives a section applying digit \(i\) either once or twice, followed by the change of first bit. Hence \(C_h=(X+X^*+Z+Z^*)/4\).

Let \(v\in H_h\), \(h\ge1\), and \(w=Pv=(v_0,v_0)\). Define a map \(T_h:H_h\to H_{h-1}\) by
\[
       (T_hv,T_hv)=w-\tfrac13 P(I-Y^*)(I-Y)w .
\]
Equivalently,
\[
                  T_h v=\tfrac13(I+2 C_{h-1})v_0 .                  \tag{3}
\]
This follows by compressing \(Y+Y^*\) to the diagonal. Thus \(T_h\) first averages the two choices of first color and then takes one lazy step on the smaller graph. It is positive, preserves constants and the uniform mean, and contracts the probability \(L^1\) norm.

Use the two gradients
\[
    a=(I-Y)w,\quad s=v-w,\qquad
    u=(I-Y')(v,v)=(p,q).
\]
Then \(Fs=-s\), \(\|u\|^2=2E_h(v)\), and the direct expansion gives
\[
    u=\mathcal L(a,s):=\big(a+(I+Y)s,\ (I+Y)a+(I+Y^2)s\big).          \tag{4}
\]
In particular \(2Ys=(I+Y)p-q\) and \(2a=q-Yp+Y^{-1}(q-p)\). Consequently
\[
       \|s\|^2\le\tfrac52\|u\|^2,\qquad \|a\|^2\le4\|u\|^2 .
\]
The loss on going from \(w\) to the smoothed diagonal in (3) is at most \(2\|a\|^2/3\) by expanding the squared norm. We have proved
\[
                   \|v\|^2-\|T_hv\|^2\le\tfrac{31}3 E_h(v).          \tag{5}
\]

A comparison using just the unsmoothed gradient could lose a factor four in a single step. For instance in (4), take \(Y=I,F=-I,a=-2s\) on the one-dimensional base of that algebraic comparison. Then \(\|a\|^2=4\|u\|^2\). This example concerns the free variables of the inequality. It does not assert that such a gradient comes from a scalar potential with \(Y=I\).

## 2. Changing the quadratic form

Use the empty word and all reduced words of length at most three in \(Y,Y^{-1},F\) whose **leftmost** letter is not \(F\). Reduced means we have canceled inverse neighbors, including \(FF\). There are \(r=15\) words. Apply them to a vector \(b\) on a positive level, and for each result list its two coordinates in order. This gives \(2r\) vectors \(B_i(b)\) on the preceding level. For a positive matrix \(H\) of order \(2r\) write
\[
        \mathcal B(b)=\tfrac12\sum_{i,j} H_{ij}\langle B_i(b),B_j(b)\rangle,
        \qquad \mathcal D_h(v)=\mathcal B((I-Y')(v,v)).
\]
If \(mI\le H\le MI\), then
\[
                 2rm E_h(v)\le\mathcal D_h(v)\le2rM E_h(v) .        \tag{6}
\]
Here \(\mathcal D_0=0\). These norms need no choice of signs on the phase graph.

The key certified inequality is
\[
              \boxed{\quad \mathcal D_{h-1}(T_hv)
                                      \le R\,\mathcal D_h(v).\quad} \tag{7}
\]
We give the exact verification in §4. All heights use the same matrix \(H\). Consequently the factor \(M/m\) is paid only once in a comparison over any number of levels.

## 3. Iteration

Let \(v_i=T_{h-i+1}\cdots T_h v\) for \(0\le i\le h\), with \(v_0\) here referring to the initial \(v\). Equations (6)–(7) give
\[
                E_{h-i}(v_i)\le (M/m) R^i E_h(v).
\]
Put \(A=31M/(3m(R-1))\). Summing (5) yields
\[
                \|v\|^2\le\|v_k\|^2+A(R^k-1)E_h(v).               \tag{8}
\]
Since \(\|v_k\|^2\le2^{h-k}\|v_k\|_1^2\), (1) follows with \(K=A\). At \(k=h\) the first term of (8) is exactly the square of the mean. More generally use the kernel of the map \(v\mapsto v_k\), of codimension at most \(2^{h-k}\). Take \(h-k=\lfloor\log_2 j\rfloor\) in the eigenvalue minimum-maximum principle. Then \(R^k<(2N/j)^\alpha\), proving (2) with \(c=1/(RA)\). The odd subspace is orthogonal to constants, giving its asserted bound.

For a sharper starting point recall the [integer power test](phase_gap.md#certified-finite-lower-bounds-and-numerical-estimates) on the odd spaces through height 14. The even functions at each height have the preceding action, so the full gap at height 14 is at least \(43/500\). Setting \(k=h-14\) in (8) gives for \(h\ge14\)
\[
  \lambda_2,\ \delta_h\ \ge
  \left[\frac M m\left\{\frac{500}{43}R^k+
                               \frac{31(R^k-1)}{3(R-1)}\right\}\right]^{-1}. \tag{9}
\]
Our certificate gives \(M/m=1001000/199999<5.006\) using the certified eigenvalue endpoints. Thus \(A<130\) and (2) holds with \(c=1/182\). Here are ranges starting at 1 on which the indicated odd gap exceeds a chosen threshold.

| Threshold | Through height at rank 1 | Through height at rank \(\lfloor(3/2)^h\rfloor\) |
|---:|---:|---:|
| \(10^{-8}\) | 53 | 96 |
| \(10^{-9}\) | 60 | 113 |
| \(10^{-12}\) | 80 | 161 |

The first column of heights uses (9) and the finite power test. The second uses (8) directly with \(k=h-\lfloor\log_2 j\rfloor\) and the codimension argument. [The arithmetic](phase_losses.py) uses rational powers only. These are guaranteed ranges, with no assertion of a crossing at the next height. In particular even the first row of this table concerns only a finite range of the [asymptotic test](phase_information.md).

## 4. What the integer certificate proves

The [certificate](data/phase_transfer.json) contains \(H\), an auxiliary list \(W\) of vector expressions and a symmetric matrix \(G\) on that list. Matrices are stored as integer lower triangles. The following is a proof of the reduction to fixed-size integer arithmetic.

At the base of the last **two** splittings take any orthogonal \(Y\) and orthogonal involution \(F\) and vectors \(x,y,z\), imposing only \(Fy=-y\). Form
\[
 \begin{aligned}
   a&=\mathcal L(x,y),& s&=(z,-z),\\
   u&=\mathcal L(a,s),&
   b&=a-\tfrac13(I-Y')P'(I-(Y')^*)a .
 \end{aligned}                                                      \tag{10}
\]
The second \(\mathcal L\) uses \(Y'\). In the application, the base is \(H_{h-1}\), \(y\) is the antisymmetric part of the common entry of \(w\), and \(x\) is \(I-Y\) applied to its symmetric part. Formula (4) then recovers \(a\), and (10) recovers \(u\) at height \(h+1\) and the smoothed gradient \(b\) at height \(h\). This also works at \(h=1\) with \(y=0\).

Let \(D_i=B_i(b)\) and split \(B_i(u)=(U_i,V_i)\). All are now on the base space. For a matrix \(L\) and a list \(J\) use \([J]_L=\sum L_{ij}\langle J_i,J_j\rangle\). Four times the right side of (7) minus four times its left side is
\[
                R([U]_H+[V]_H)-2[D]_H .                             \tag{11}
\]
We subtract \([W]_G\) from (11) and expand. Move the left words of each inner product to the right by adjoints, cancel neighbors, and use \(Fy=-y\) at both ends. Identify a term with its transpose. If the sum of absolute residual coefficients is \(e\), the absolute error is at most
\[
                  e(\|x\|^2+\|y\|^2+\|z\|^2)
\]
by orthogonality and Cauchy–Schwarz. The list \(W\) includes \(x,y,z\) separately. Thus checking \(G\ge gI\) with \(g>e\) proves nonnegativity of (11) on every such space.

[phase_transfer.py](phase_transfer.py) constructs (10) in the free algebra with those cancellations. [verify_transfer.py](verify_transfer.py) checks the residual and the eigenvalue bounds on both matrices. For a matrix required positive it forms a triangular integer \(L\) by rounded square roots applied after scaling by \(2^{128}\) and leaving a small diagonal reserve. It checks entry by entry that the **actual** residual after subtracting \(LL^{\mathsf T}\) has positive diagonal strictly dominating the sum of absolute off-diagonal entries in each row. This suffices regardless of the rounding used to choose \(L\). The verifier also tests the graph conventions with literal run expansions, independently of the formal two-level calculation.

Run the certificate and the optional longer direct comparisons with

    python3 -B verify_transfer.py --direct 12

Here \(H\) has order 30 and \(G\) has order 176. The certified endpoints for \(H\) are \(199999\cdot10^7\) and \(1001\cdot10^{10}\). The lower endpoint for \(G\) is 774,605,025, well above the residual \(1839899/45\). No numerical optimization library is needed for verification. The search leading to the matrices is described in [the reproduction notes](REPRODUCE.md).
