# Exact arithmetic close to three halves

16 December 2026

This calculation is independent of the large prefix searches. Those searches determine which interval can be used in the [alphabet-size argument](alphabet_size.md). Call \(r>1\) a weak Perron number here if it is an algebraic integer and every algebraic conjugate has modulus at most \(r\), with ties allowed. Put
\[
            A=3/2,\quad E=1/(2Q),\quad L=A-E,\quad U=A+E .
\]

**Results for weak Perron numbers in \([L,U]\).**

* For \(Q=8192\) the degree is at least seven.
* For \(Q=28000\) or \(32000\) it is at least eight. Also for \(s\ge2\), the degree \(d\) of \(r^s\) satisfies \(s d\ge10\).
* For \(Q=32000\), the first possible integral power has exponent at least 18, and \(d=2\) fails also for \(s=5,6\). There are exactly **38** possibilities for \(r\) of degree eight. Every one is a nonunit of negative trace and differs from \(3/2\) by more than \(0.0000075\). [The list](data/perron_eight.csv) gives the coefficient vector, the floor of \(10^{13}r\), the norm and the trace. Arithmetic admissibility does not make a number the growth rate of an actual Kolakoski presentation.

## 1. The short exclusion

For the monic minimal polynomial \(P\) of degree \(n\), \(k=2^nP(A)\) is an odd integer. Factoring it over its complex roots gives
\[
                1\le |k| \le 2^n E(3+E)^{n-1}.                   \tag{1}
\]
Through degree six the right side is below 1 even at the largest interval.

Take \(n=7,\ Q=32000\). Then \(k=\pm1\) and the six remaining conjugates \(z_i\) satisfy \(\prod |A-z_i|\ge500\). Let \(T=r+\sum z_i\), an integer. If \(T\ge-5\), the arithmetic-geometric mean inequality gives
\[
 \prod |A-z_i| \le
     \left(A^2+U^2-2A\,\frac{-5-U}{6}\right)^3 < 500 ,
\]
by applying it to the six squared moduli. Hence \(T\le-6\). Now
\[
       |P(-1)|\le (1+U)
       \left(1+U^2+2\,\frac{-6-L}{6}\right)^3 <2 .
\]
Irreducibility makes this value \(1\) or \(-1\). But \(k\equiv 2^7 P(-1)\pmod 5\) since \(3\equiv -2\pmod5\). The residues \(\pm1\) cannot equal \(\pm2^7\) modulo five. This proves the exclusion **without** a polynomial search for this interval.

For \(Q=28000\) replace 500 by \(56000/128\). The same proof excludes \(T\ge-4\) and \(T\le-6\). Section 3 covers the remaining trace \(-5\).

## 2. The short power tests

The number \(r^s\) is itself an algebraic integer with conjugates bounded by \(r^s\). Its degree-\(d\) monic polynomial \(P\) must satisfy
\[
   1\le |2^{sd}P(A^s)|\le
      2^{sd}(U^s-A^s)(A^s+U^s)^{d-1},\qquad
   |a_i|\le {d\choose i} U^{si},                                \tag{2}
\]
where \(a_i\) is the coefficient of \(x^{d-i}\). The first upper bound uses \(U^s-A^s\ge A^s-L^s\). Enumerate the possible odd scaled integers in (2). The first \(j+1\) coefficients including the leading 1 must already give the desired value modulo \(2^{s(j+1)}\), and the last coefficient is forced. Reject zero constant coefficients and test the roots as below.

At \(Q=28000\) for \(s\ge2,\ sd\le9\), the only polynomials passing the outer disk test are thirteen for \((s,d)=(2,4)\). Their roots are **all inside** the disk of radius \(L^s\). At \(Q=32000\) there are no additional survivors in the annulus for the extra tests at the start of this note. The two radii differ from any possible upper-modulus root value \(r^s\) since both endpoints \(L^s,U^s\) are rational nonintegers.

**Disk test.** To test a real polynomial \(P\) at radius \(R\), rescale to \(P(Rx)\). For its descending coefficient list \(b_0,\ldots,b_j\) require \(|b_j|<|b_0|\), then pass to the degree-\((j-1)\) list
\[
               b_0 b_i-b_j b_{j-i},\qquad 0\le i<j.
\]
All roots are strictly inside the disk exactly when each test succeeds. Indeed if all are inside, the first strict inequality follows from their product. Under that inequality, subtract the indicated multiple of the reversed polynomial, which has equal modulus on the unit circle for real coefficients before multiplying. Rouché's theorem preserves the inside count and one zero at the origin is then removed. A unit-circle zero would persist in the reduced polynomial. This gives both directions by induction. We clear denominators and remove common factors throughout.

## 3. Enumerating the degree-eight candidates

For \(n=8\), \(Q=32000\), (1) gives \(k\in\{\pm1,\pm3,\pm5,\pm7\}\). For each, enumerate prefixes of the coefficient list with the congruences of §2 at \(s=1\). We use extra necessary conditions to shorten this enumeration.

Write \(t_j\) for the sum of the \(j\)-th powers of all roots. Newton's identities give
\[
                t_j=-j a_j-\sum_{i=1}^{j-1}a_i t_{j-i},\qquad
                   |t_j|\le n U^j .
\]
This gives a finite interval to try at each step. For the seven remaining roots the real moments \(\sum_i(z_i/U)^j\), including moment zero, form positive semidefinite symmetric Toeplitz matrices. For a single complex root the corresponding Hermitian matrix has conjugate entries across the diagonal and is positive semidefinite by the Poisson kernel on the unit circle, or its boundary point mass. Summing over conjugate pairs gives the real matrix.

For orders through eight use the following strictly positive definite **necessary** test, which can be evaluated on integers. Set the diagonal to \(7\cdot81+3=570\) and the off-diagonal entry at distance \(j\) to
\[
                    m_j=\operatorname{round}(81t_j/A^j)-81 .
\]
To see why it is necessary, compare with 81 times the preceding positive semidefinite matrix. Changing the scale and removing \(1\) in place of \((r/U)^j\) costs at most \(81\cdot9((U/A)^j-1)\) per entry. Indeed \(1-(r/U)^j\) alone could require twice the one-sided error. Instead rewrite the difference as
\[
   \sum_i z_i^j(1/A^j-1/U^j)+ (r/A)^j-1
\]
with only the seven other roots in the sum. This costs at most eight such units. Rounding is exact through distance four and costs at most \(1/2\) in each of at most three entries per row beyond that. The absolute off-diagonal row error is less than 3, since the largest sum of these increasing bounds occurs at an endpoint row. The added diagonal 3 proves strict positivity.

For clarity, the integer recurrence used to evaluate this test is as follows. Let \(D_j\) be the determinant of the leading matrix of order \(j\), \(D_0=1\). At step \(j\) let the previous coefficients \(w\) be \(D_{j-1}\) times the solution of the order-\((j-1)\) system with right hand side \((m_1,\ldots,m_{j-1})\). Form
\[
   u=D_{j-1}m_j-\sum_{i=1}^{j-1}w_i m_{j-i}.
\]
The new positivity test is \(|u|<D_j\). The updates are
\[
 D_{j+1}=(D_j^2-u^2)/D_{j-1},\quad
 w'_j=u,\qquad w'_i=(D_j w_i-u w_{j-i})/D_{j-1}\quad(1\le i<j).
\]
These follow by eliminating the middle \(j-1\) rows and columns of the order-\((j+1)\) matrix. The two endpoint diagonal terms in the Schur complement are \(D_j/D_{j-1}\), and the off-diagonal term is \(u/D_{j-1}\). Reversal of the middle rows gives the second update. The program checks exact division. By Cramer's rule and the Gram determinant bound, each coefficient scaled in this way has modulus at most \(570^{j-1}\). There is no determinant update after step seven, so the multiplications for updates use minors of order at most six and \(2\cdot570^{12}<2^{127}\).

At the final coefficient use also the necessary Taylor bound
\[
         32000\,|k|\le |2^7 P'(A)|+50 .
\]
In fact on \([L,U]\) the second derivative is bounded by \(56(2U)^6\) by the root product formula. The contribution after scaling is less than 50. [The enumerator](perron.cpp) emits [7,126 candidates](data/perron_candidates.csv). [The exact check](perron.py) uses the outer disk test and verifies a fixed sign of the derivative throughout the interval for the remaining polynomials. It tests both endpoints, isolates each crossing by bisection and uses outward-rounded interval synthetic division by that real root. The quotient passes the strict disk test at \(L\) in every retained case. This also establishes irreducibility. Any proper monic factor containing the isolated root would have degree below eight, contrary to §1. The 38 remaining polynomials are therefore distinct minimal polynomials of actual weak Perron numbers.

The smaller calculation at degree seven, \(Q=28000,\ T=-5\), uses the same recursion with \(a_1=5\), scale \(3^6\) and diagonal \(6\cdot3^6+3\). No rounding is needed. All 32 candidates after the prefix tests fail the outer disk test or pass the smaller disk test.

~~~sh
python3 -B perron.py --arithmetic --bin build/perron
~~~

Omit the arithmetic-only flag to check the input precisions against the summaries of the expansion searches. The separate range and witness checks for those searches are given in [the fixed cost calculation](fixed_cost.md).
