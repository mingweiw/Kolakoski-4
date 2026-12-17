# A square-integrable transfer is impossible for a stationary run hierarchy

17 December 2026 · Proposed proof for review

Consider a probability \(\mu\) on bilateral smooth rows over 1 and 2. Write \(T\) for horizontal shift. Require two invariances.

1. A shift by one site preserves \(\mu\).
2. Conditional on a run starting at the origin, the list of run lengths starting with that run has law \(\mu\) again.

The second condition is \(D\mu=\mu\) for the [normalized run derivative](eigenlaws.md). We do not assume horizontal ergodicity, uniqueness of the probability, or any restriction on measurable cyclic factors.

**Theorem.** For any such law there is no real \(r\) and no real \(f\in L^2(\mu)\) with
\[
                 x_0-r=f(Tx)-f(x)\quad\mu\text{-almost surely}.     \tag{1}
\]
In particular the variances about the mean of sums of \(n\) consecutive digits are unbounded in \(n\). In [the application to the classical word](moving_lines.md), this rules out a bounded logarithmic mean-square error even after fitting the slope anew.

The key observation is that at a noncentral mean a pair of identical words can be followed **for arbitrarily many integrations**. A square-function estimate then makes their successive integer separations a square-summable perturbation of a geometric progression. The central case uses a different integer argument.

## 1. Sampling the starts

Suppose (1) holds. Integration gives \(r=\int x_0\,d\mu\). The run-start intensity is \(1/r\) since a typical run has this mean length. Let \(C_i\) mean that zero is a cut through \(i\) integrations, with \(C_0\) certain. Successive conditioning gives \(\mu(C_i)=r^{-i}\) and the \(i\)-th derivative at this cut has law \(\mu\).

Fix any finite horizon \(H\). Sample the bottom row from \(\mu\) at an \(H\)-cut, conditioning on \(C_H\), and mark its successive ancestors there. Index the rows **from top to bottom** by \(x^{(0)},\ldots,x^{(H)}\). Write \(p_i(n)\) for the cut on row \(i\) below the top cut \(n\), with \(p_0(n)=n,\ p_i(0)=0\). At each fixed \(n\)
\[
                   T^{p_i(n)} x^{(i)}\ \sim\ \mu(\cdot\mid C_i).
                                                                    \tag{2}
\]
Indeed at \(n=0\) one first induces through \(H-i\) levels and then retains the \(i\) further start conditions. Moving to the next top letter uses the return map to \(C_i\), preserving its conditional probability. Gaps are finite at every fixed level. All identities used on individual rows hold on common full sets by (2) and horizontal shift invariance.

Set \(f_i(n)=f(T^{p_i(n)}x^{(i)})\), \(M=\|f\|_2\). For cuts \(n<m\) put \(d_i=p_i(m)-p_i(n)\). Then
\[
 \begin{split}
      d_{i+1}&=r d_i+ f_i(m)-f_i(n),\\
      E |f_i(n)|&\le r^{i/2}M,\\
      E U(n)&\le M/(1-r^{-1/2}),\qquad
      U(n)=\sum_{i=0}^H r^{-i}|f_i(n)|.
 \end{split}                                                       \tag{3}
\]
The inequality at the sparse cuts is Cauchy–Schwarz applied before conditioning. In particular
\[
                 |r^{-i}d_i-(m-n)|\le U(n)+U(m).                  \tag{4}
\]
All bounds are independent of the horizon. Also \(4/3\le r\le5/3\) by absence of triples.

## 2. A mean different from three halves

Assume \(r\ne q=3/2\). Fix \(0<\eta<\min(1/8,|r-q|/8)\). For a sufficiently large **fixed** \(L\ge8\), say that \(n\) is good if \(U(n)+U(n+L)\le\eta L\). Its probability is at least \(3/4\) by (3), uniformly at every horizon. For a good \(n\) let
\[
                      I_i(n)=[p_i(n),p_i(n+L)).
\]
The length lies between \((1-\eta)L r^i\) and \((1+\eta)Lr^i\). By (1) the mean digit differs from \(r\) by at most \(\eta/(1-\eta)<|r-q|\), including at the bottom row.

Take \(B=4\cdot 2^L\) starts \(0\le n<B\). With probability at least \(1/2\) at least half are good. In that event, two good starts \(n<m\) have the same initial \(L\)-word. The words on \(I_i(n),I_i(m)\) are then equal for **all** \(i\le H\). In fact equal inputs produce identical or complementary words. Complementary outputs would have their means on opposite sides of \(q\), or both equal to \(q\), impossible here.

For any fixed pair let \(E_{n,m}\) denote the event just described for the pair, requiring goodness and equality of the initial words. On it, by (4), \(0<d_i\le (B+2L)r^i\). By (1) and the equality of the words, the difference of the two values of \(f\) at matched offsets is constant throughout the two intervals. In particular
\[
         f(T^{p_i(m)+j}x^{(i)})-f(T^{p_i(n)+j}x^{(i)})
               =d_{i+1}-r d_i,\quad 0\le j<|I_i(n)|,\quad i<H.       \tag{5}
\]
We claim that for each fixed pair
\[
             E\left[\mathbf1_{E_{n,m}}\sum_{i<H}|d_{i+1}-r d_i|^2\right]
                         \le K(B,L,r) M^2.                         \tag{6}
\]
The constant can be very large. Its independence of \(H\) is essential.

## 3. A square-function bound at matched offsets

Let \(s_i=\lfloor r^i\rfloor,\ k_i=\lceil 2(B+2L)r^i\rceil\), and let \(F_i=s_i^{-1}\sum_{j<s_i} f\circ T^j\), starting at \(j=0\). Put
\[
              G_i(x)=\frac{1}{2k_i+1}\sum_{|a|\le k_i}
                                      |F_i(T^a x)-F_i(x)|^2 .
\]
For two sites \(u,v\) in one row with \(|u-v|\le k_i\),
\[
 |F_i(T^u x)-F_i(T^v x)|^2\le
                4\big(G_i(T^u x)+G_i(T^v x)\big).
\]
Indeed compare each value with the same third site and average over the intersection of the two neighborhoods, of size at least \(k_i+1\).

On \(E_{n,m}\) take \(u=p_i(n)+j,\ v=p_i(m)+j\) for \(0\le j<s_i\). By (5) the left side is \(|d_{i+1}-r d_i|^2\), since \(2s_i\le |I_i(n)|\). Average in \(j\). For either endpoint, say \(n\), we have
\[
 E\left[\mathbf1_{E_{n,m}}\frac1{s_i}\sum_{j<s_i}
                  G_i(T^{p_i(n)+j}x^{(i)})\right]
                   \le \frac{r^i L}{s_i}\int G_i\,d\mu .            \tag{7}
\]
To see this, retain only the condition that the \(L\) consecutive \(i\)-tiles from \(p_i(n)\) span at least \(s_i\) sites. This test uses just the marked row at that \(i\)-cut. By (2) the conditional expectation is the ordinary integral restricted to such cuts times \(r^i\). Translate each offset back to the origin. At most \(L\) of the permitted portions can cover any site, since the tile containing the site has to be among those \(L\) consecutive tiles. This proves (7) without assuming a uniform density of cuts.

Finally
\[
                         \sum_{i\ge0}\int G_i\,d\mu\le K'(B,L,r)M^2 . \tag{8}
\]
Use the spectral measure of \(f\) for the unitary shift on \(L^2(\mu)\), of mass \(M^2\). At \(|z|=1\), \(w=|1-z|>0\), the multiplier under the integral is bounded by
\[
         \min(4,k_i^2 w^2)\min(1,4/(s_i^2 w^2)).
\]
The first bound is for the shifts, the second for the geometric average. The product is summable uniformly in \(w\) by splitting at \(r^i w=1\) and using two geometric series. At \(w=0\) the multiplier vanishes. This proves (8), hence (6) since \(r^i/s_i\le2\).

## 4. The arithmetic obstruction

Sum (6) over the fixed finite list of pairs. The probability that at least one pair works is at least \(1/2\). Therefore at every \(H\) there exists a sequence of positive integer distances with \(1\le d_0<B\) and with the sum in (6) bounded by a common finite constant. Each \(d_{i+1}\) is at most \(2d_i\). A diagonal subsequence yields
\[
              d_i\in\mathbb N,\quad d_i>0,\qquad
              \sum_{i\ge0}(d_{i+1}-r d_i)^2<\infty .                \tag{9}
\]

For clarity we give the integer argument for the Pisot conclusion. Write \(e_i=d_{i+1}-r d_i\). The integers
\(\det(d_{i+j})_{0\le i,j<m}\) vanish for every sufficiently large \(m\). In fact \(d_i=O(r^i)\) by summing the normalized errors. From right to left subtract \(r\) times the preceding column from each column except the first. Hadamard's bound is now
\[
                  O(r^m)\prod_{j=0}^{m-2}
                            \left(\sum_{i\ge j}|e_i|^2\right)^{1/2},
\]
which tends to zero since the factors tend to zero.

Let \(s\ge1\) be the last nonsingular size. Solve for rational coefficients \(c_j\) with
\(d_{i+s}=\sum_{j<s}c_jd_{i+j}\) on the first \(s\) rows. If the first failure were at \(k\ge s\), in the matrix of size \(k+1\) subtract this combination of the preceding \(s\) columns from each column indexed \(s\) or higher, again from right to left. The upper right block is zero and the lower right block is triangular after reversing its columns, with the nonzero residual at \(k\) on the reversed diagonal. This contradicts maximality of \(s\). We have an exact recurrence.

Let \(v_i=(d_i,\ldots,d_{i+s-1})^\top\) and \(A\) be its advance matrix. The subgroup of \(\mathbb Z^s\) generated by all \(v_i\) has full rank by the nonsingular minor. It is mapped into itself, so \(A\) has monic integer characteristic polynomial. For any complex left eigenvector \(w\) of eigenvalue \(\beta\), \(w v_0\ne0\) since the vectors \(A^i v_0\) span. Therefore
\[
          (\beta-r)\beta^i w v_0=w(v_{i+1}-r v_i)\longrightarrow0 .
\]
There is at least one eigenvalue of modulus at least one, since otherwise \(v_i\to0\). Every such eigenvalue must equal \(r\). Hence \(r\) is a real algebraic integer greater than one, with every other algebraic conjugate strictly inside the unit disk. It is a Pisot number.

Even the small [height-12 stack calculation](stack_bound.md) puts \(r\) in \([1199/800,1201/800]\). Indeed the two endpoint expectations of \(f_i\) agree by (2), so the expected lengths from \(m\) consecutive top letters are \(m r^i\) by (3). Their expected digit excesses are \(m r^i(2r-3)\) by (1). The finite driver inequality for the sum over \(0\le i\le12\) gives
\[
        |2r-3| m\sum_{i=0}^{12}r^i
                  \le \Big(m\sum_{i=0}^{12}r^i +15557\Big)/400 .
\]
Divide and let \(m\) grow. The [integer Pisot exclusion](best_line.md#4-a-small-pisot-exclusion-with-integer-coefficients) rules out this entire interval. Thus (1) with \(r\ne q\) is impossible. Both finite inputs can be checked by the standard-library programs [verify_bound.py](verify_bound.py) with the option `--stack 12` and [verify_line.py](verify_line.py).

## 5. The central case

Here \(r=3/2\). After doubling \(f\) and taking its integer part, we have an integer-valued \(g\in L^2(\mu)\) with
\(g(Tx)-g(x)=2x_0-3\). Use the **real** centered function \(v=g-E(g\mid\mathcal I)\) where \(\mathcal I\) is the horizontal invariant field. Along one row its values differ by integers and have the same increments.

For fixed large \(L\) retain the good starts of §2, now with \(\eta=1/8\). Use \(B=2^H\) and let \(H\) tend to infinity at this fixed \(L\). Fix the sampled hierarchy and choose one of the \(B\) starts uniformly. The initial \(L\)-word and the successive numbers
\(v_i(n)=v(T^{p_i(n)} x^{(i)})\), \(0\le i<H\), determine the start. Indeed equality of the numbers gives \(d_{i+1}=3d_i/2\) exactly. Then \(2^H\) divides \(d_0\). Also the word in \(I_i(n)\) is known before the \(i\)-th number is read. Given the earlier numbers its starting parity at each earlier step is known by comparing to the value at site zero, since the increments are odd. The hierarchy and those reference values are held fixed.

The current word specifies every value of \(v\) on \(I_i(n)\) relative to its left end. Predict \(v_i(n)\) by subtracting the average of these relative values from zero. Its error is the average of \(v\) on \(I_i(n)\). Uniformly over \(i,H,n\) we have
\[
 E\left[\mathbf1_{\{n\ {\rm good}\}}
                 |\operatorname{avg}_{I_i(n)} v|^2\right]=o_L(1).   \tag{10}
\]
Indeed at every site inside this interval the same average is bounded by the supremum of absolute interval averages containing the site, with length at least \(L/2\). That supremum tends to zero almost surely by the two-sided ergodic theorem, and in square mean by the \(L^2\) maximal inequality on the two half-lines. Average its square over the interval. As in (7), the conditional density factor \(r^i\) is canceled by the length at least \(Lr^i/2\) and the multiplicity at most \(L\). This proves (10).

Use the real prediction on a translate of \(\mathbb Z\), fixed within the hierarchy. The entropy cost in nats of the number given its prediction is at most \(\log(1.272)+2 E|\text{error}|^2\), by the [discrete Gaussian bound](log_spread.md#3-integer-information-forces-a-cost-on-the-physical-line). In a hierarchy with at least \(B/2\) good starts, choose uniformly just among the good starts. The entropy is at least \((H-1)\log2\), whereas the initial word costs at most \(L\log2\). Sum the conditional costs by the chain rule, then average over these hierarchies. They have probability at least \(1/2\), and restriction to good starts costs at most another factor two in (10). Thus
\[
         (H-1)\log2\le L\log2+H\big(\log(1.272)+o_L(1)\big).
\]
Taking \(L\) large and then \(H\) large gives a contradiction.

## 6. Consequence for ordinary interval sums

If the squared norms of the sums \(S_n=\sum_{j<n}(x_j-r)\) were bounded, then a weak cluster point of the averages \(N^{-1}\sum_{n=1}^N S_n\) in \(L^2(\mu)\) would have difference with its translate equal to \(x_0-r\). Indeed \(S_n\circ T=S_{n+1}-(x_0-r)\), and the end terms divided by \(N\) vanish. A change of sign gives (1). In fact even a bounded subsequence of \(N^{-1}\sum_{n=1}^N\|S_n\|_2^2\) is impossible. On that subsequence the averaged vectors are bounded and \(\|S_N\|_2=O(\sqrt N)\), which suffices for the same argument. Thus these Cesàro means tend to infinity.
