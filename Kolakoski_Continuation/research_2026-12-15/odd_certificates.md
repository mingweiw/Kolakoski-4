# Rational certificates for the odd-alphabet exponents

16 December 2026

The exponent in the [odd-alphabet theorem](odd_complexity.md) is \(1+d\). The following strict bounds use integer and rational arithmetic. They concern the full language and do not estimate the number of factors in one fixed word.

| Alphabet | Previously proposed power, truncated | Lower bound | Upper bound |
|---|---:|---:|---:|
| \(\{1,3\}\) | 2 | 2.029190389276 | 2.029190389277 |
| \(\{1,5\}\) | 1.630929753571 | 1.645136526053 | 1.645136526054 |
| \(\{1,7\}\) | 1.5 | 1.506841856563 | 1.506841856564 |
| \(\{3,5\}\) | 1.5 | 1.500066191246 | 1.500066191247 |
| \(\{5,7\}\) | 1.386852807234 | 1.386856016745 | 1.386856016746 |

There are [13 certified intervals](data/odd_exponents.csv). Notice the two different powers at the same sum 8.

## Positive polynomial test

Use \(m=(a+b)/2,\ c=(b-a)/2\). In the scalar operator (7) of [the proof](odd_complexity.md) rescale \(x=\ell X,\ y=\ell Y\) where \(\ell=3/(2m)\). Write
\[
                  \alpha=9c^2/(4m^3),\qquad \theta_0=2/3 .
\]
Then \(\alpha\le1/3\) by \(c\le m-1\). The updates are \((\theta_0/(1\pm\alpha XY),X)\) and preserve the unit square. The larger square still gives the pressure since the initial point is the origin. Remove the common factor \(2m^{-t}\) from the operator, calling what remains \(V_t\). For \(t>0\) it sends each monomial \(X^{2i}Y^{2j}\) to
\[
          \sum_{k\ge0} w_{ik} X^{2(j+k)}Y^{2k},\qquad
          w_{ik}=\theta_0^{2i}\alpha^{2k}
                \frac{(t+2i)(t+2i+1)\cdots(t+2i+2k-1)}{(2k)!}.
\]
This follows from the binomial series, with the odd terms canceled by the sign average. All coefficients are nonnegative.

For a positive polynomial \(f\), if \(V_t f/f\) lies in \([l,u]\) on the unit square then
\[
        \log(2l)-t\log m\le P_*(t)\le\log(2u)-t\log m .
\]
Iterate the pointwise inequalities and bound \(f\) above and below by constants. At each proposed lower endpoint for \(d\) we verify that the left side is positive. At the upper endpoint we verify that the right side is negative.

## Exact residual

In [odd_alphabets.py](odd_alphabets.py) take \(Q=10^{32}\). The coefficients \(f_{ij}\) are integers, with \(f_{00}=Q\). Store \(W_{ik}=\lfloor Q w_{ik}\rfloor\) through a cutoff \(K\), and use \(i\le2K,\ j\le K\). The polynomial array \(T\) representing the truncated matrix product has
\[
                  T_{j+k,k}=\sum_i W_{ik}f_{ij}.
\]
The code packs columns of integers into disjoint 256-bit slots, checking a bound before every product to exclude carries. Replacing \(f\) by \(\lfloor Q T/T_{00}\rfloor\) entrywise produces a candidate. No convergence claim about that iteration is needed.

For each \(i\), put \(v_i=(t+2i-1)_+\). All ratios \(w_{i,k+1}/w_{ik}\) with \(k\ge K+1\) are at most
\[
              r_i=\alpha^2(1+v_i/(2K+3))(1+v_i/(2K+4)).
\]
These numbers are checked to be below one. Bound the discarded mass in units of \(1/Q\) by \(A_i=1+\lfloor Q w_{i,K+1}/(1-r_i)\rfloor\). On the final candidate, recompute the product and let
\[
     C=T_{00},\qquad
     E=\sum_{i,j} f_{ij}(K+1+A_i)
         +\left\lceil Q^{-1}\sum_{i,j}|QT_{ij}-Cf_{ij}|\right\rceil .
\]
Here the residual sum includes the union of the two supports. On the unit square every monomial has absolute value at most one and \(f\ge Q\). The first term covers rounding and the entire omitted tail, so
\[
              \frac{C-E}{Q^2}\le \frac{V_t f}{f}\le\frac{C+E}{Q^2}.
\]
The last column in the table of certificates is an integer upper bound for \(10^{20}E/Q^2\) at **both** endpoints. The logarithms use the series \(2\sum_{j\ge0} z^{2j+1}/(2j+1)\) for \(z=(x-1)/(x+1)\), reducing to \(1\le x\le2\) and bounding the tail by a geometric series. All success decisions are rational.

## Reproduction

~~~sh
python3 -B odd_alphabets.py --extended
~~~

In addition to the pressure test, this command checks the signed five-tree count against explicit smooth extensions at every length through 48 on the 13 alphabets. For example the direct counts at length 48 are 1,216 for \(\{1,3\}\), 816 for \(\{1,5\}\), 708 for \(\{1,7\}\) and 264 for \(\{3,5\}\). It also compares literal padded descendants with the matrix updates, including odd lengths, and checks the signed scalar recursion on the empty-root tree. The direct tests are finite regression checks. The strict inequality for every odd alphabet is analytic.
