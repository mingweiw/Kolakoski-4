# Exact smooth word counts at very large lengths

15 December 2026

Let \(P(n)\) be the [full smooth complexity](complexity.md), and extend it linearly between consecutive integers. Set
\[
 q=\frac32,\qquad d_0=\frac{\log2}{\log q},\qquad \gamma=1+d_0,\qquad
 X=x+3,\qquad R(x)=\frac{P(x)}{X^\gamma}.
\]
The following long finite range uses the [histogram through generation 30](data/strong_levels.csv) and the [height-28 smooth interval bound](smooth_bound.md). We do not assume the actual exponent equals \(\gamma\).

## Results

For **every** \(0\le j<1560\) and real \(x\) in the indicated interval,
\[
 \boxed{\quad \frac{59}{50}\le\frac{x+3}{6q^j}\le\frac65
       \quad\Longrightarrow\quad
       P(x)=2^{j+2}(x+3)-6\cdot3^{j+1} .\quad}                    \tag{1}
\]
For example put \(n=\lfloor(119/100)6q^{1500}\rfloor-3\). This is a 265-digit length, and the count is exactly \(2^{1502}(n+3)-6\cdot3^{1501}\), with 717 digits. The [table of examples](data/affine.csv) gives integer windows and a midpoint count in each.

There is also a sharp **continuous** maximum through a 276-digit length. With \(t_*=2d_0/(1+d_0)\),
\[
 \boxed{\quad
 \max_{1\le x\le(4/5)6q^{1560}-3} R(x)
       =6^{-d_0} t_*^{d_0}(2-t_*)
       \in(0.05135232765268,\ 0.05135232765269).
 \quad}                                                          \tag{2}
\]
Equality occurs at \(x+3=6q^k/t_*\) for \(k=0,\ldots,1560\). For integer lengths the upper bound holds and the exact affine formula applies in the corresponding windows. A maximizing real \(x\) need not be integral. For a lower bound on all scales see the [dilation calculation](dilation.md). The finite exponent in 1560 is a number of padded integrations, with only the first 30 enumerated.

## The shifted lengths and a cut formula

Use the tree of complementary pairs of nonempty strong bispecial words, starting at the pair \(12,21\). Each vertex has two children, one above each orientation of its parent. Write \(T=B+4\), where \(B\) is the word length at that vertex, and \(\Delta=\#_2-\#_1\) in either orientation. The two child lengths are
\[
                    T_\pm=qT\pm|\Delta|/2.
\]
Thus the child lengths add to \(3T\). Put \(A_j=T_j/(6q^j)\) on a fair branch. These variables form the mean-one martingale of the dilation proof.

For any \(X=x+3\ge4\), stop every branch on first reaching \(T>X\). This is a finite cut \(\mathcal C(X)\). If \(\mathcal I\) is the set of vertices before the cut, then
\[
    |\mathcal C|=1+|\mathcal I|,\qquad
    \sum_{\mathcal C}T=6+2\sum_{\mathcal I}T .
\]
The first identity counts edges in a binary tree, and the second telescopes the sum of child lengths less the parent length. The exact counting formula
\(P(x)=2x+2\sum_{\mathcal I}(X-T)\) becomes
\[
                \boxed{\qquad P(x)=\sum_{\mathcal C}(2X-T).\qquad} \tag{3}
\]
Vertices with \(T=X\) can be left unchanged or replaced by their children. Their contribution is unchanged. In particular whenever all lengths of one generation are at most \(X\) and all lengths of the next are at least \(X\), we can take the latter generation for the cut. Its size and total length give (1).

## Controlling the support without enumerating later generations

[affine.py](affine.py) certifies that for \(0\le j\le1560\),
\[
             \frac45\le A_j\le\frac{59}{50},\qquad
          E(A_j-1)^2\le0.00233 .                                  \tag{4}
\]
For \(j\le30\) the length table gives the narrower range
\([0.87,1.107]\) and \(E(A_{30}-1)^2<0.00232\). The variance is read from the counts, first moments and second moments of the shifted lengths. It is nondecreasing in \(j\).

To check the later support, suppose \(Q|\Delta|\le B+C\) holds on every smooth interval. The case \(Q=8192,\ C=25\,151\,710\) suffices. Every strong word is such an interval by two-sided extendability. Starting at
\(\ell_{30}=1\,001\,874,\ u_{30}=1\,272\,571\), use the integer recurrences
\[
 \ell_{j+1}=\left\lceil\frac{(3Q-1)\ell_j-C+4}{2Q}\right\rceil,\qquad
 u_{j+1}=\left\lfloor\frac{(3Q+1)u_j+C-4}{2Q}\right\rfloor .
\]
These preserve \(\ell_j\le T_j\le u_j\). When several estimates are available take the maximum of the lower bounds and the minimum of the upper ones. Comparison with \(6q^j\) gives the first part of (4). Since \(q(4/5)=6/5>59/50\), the generations stay separated. This already proves (1), independently of all variance arguments.

For the variance, at step \(j\ge30\) use
\[
          s_j=\frac{\ell_j+C-4}{3Q\ell_j},\qquad
          |A_{j+1}-A_j|\le A_j s_j .
\]
Use the smallest such \(s_j\) if several estimates apply. The differences are orthogonal. For \(30\le j\le1560\) this gives
\[
 E(A_j-A_{30})^2\le
        \sum_{i=30}^{j-1}(59/50)^2s_i^2
          \le 0.000006493794079294 < w:=0.00001 .                 \tag{5}
\]
The [certificate](data/envelope.csv) rounds each summand up in units of \(10^{-18}\). This proves the second part of (4).

## Why the maximum is exact

Write \(H=t_*^{d_0}(2-t_*)\). Whenever the cut lies in a single generation \(k\), (3) gives
\[
             6^{d_0}R(x)=t^{d_0}(2-t),\qquad t=6q^k/X.
\]
This expression has its maximum \(H\) at \(t=t_*\). We have \(59/50<q/t_*<6/5\), so (1) supplies equality at every specified positive \(k\). The first point \(k=0\) lies in the initial interval \(4\le X\le(4/5)6\).

It remains to exclude a larger value when \(X\) cuts through one generation. Let \(y=X/(6q^j)\in[4/5,59/50]\) with \(0\le j<1560\). By separation, only generation \(j\) can straddle \(X\). Begin with that whole generation as a cut and replace every vertex of length \(T<X\) by its children. The gain per replacement is \(2(X-T)\). Since \(E A_j=1\),
\[
       6^{d_0}R(x)=
       \frac{2y-1+2E(y-A_j)_+}{y^\gamma}
       =\frac{3y-2+E|y-A_j|}{y^\gamma} .                           \tag{6}
\]
The numerator is convex in \(y\). By (4),
\[
 E|y-A_j|\le\sqrt{(1-y)^2+0.00233}.
\]
Outside the narrower interval \([l,u]=[0.87,1.107]\), we also have
\[
 E|y-A_j|\le |1-y|+\frac{w}{2\,\operatorname{dist}(y,[l,u])}.
\]
This is immediate through generation 30. At later generations, for \(y<l\) use \((y-A_j)_+\le (A_j-A_{30})^2/(4(l-y))\) and (5). For \(y>u\) exchange the sign.

For completeness the verifier checks that these bounds on the numerator imply a strict upper bound \(H y^\gamma\) throughout the interval. Split it into 190 intervals of length \(1/500\). At each endpoint bound the numerator using the better available inequality above. The chord between these two bounds dominates the true numerator by convexity. At the midpoint \(c\), take the tangent of \(1.09854 y^\gamma\),
\[
                1.09854\,c^{d_0}\{c+\gamma(y-c)\}.
\]
It lies below \(H y^\gamma\). At both endpoints of every segment it exceeds the chord by more than \(0.0000161\). The checks are rational. Bound the square root by rounding upward, and \(c^{d_0}\) from below by its cubic Taylor polynomial at 1 since its fourth derivative is positive. The logarithm bounds in [the dilation verifier](verify_dilation.py) enclose \(d_0,H\) and the constant in (2). This proves (2) over the stated finite range.
