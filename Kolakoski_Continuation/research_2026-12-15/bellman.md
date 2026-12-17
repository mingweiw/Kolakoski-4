# Using two successive orientations to bound length moments

15 December 2026

This note uses the fact that the magnitudes of two successive discrepancies are almost unchanged by a flip of the earlier color. It combines a [whole-stack search](growth.md) with a [uniform interval estimate](smooth_bound.md) to improve the bounds on the [smooth complexity exponent](complexity.md) and the [growth pressure](length_pressure.md). The calculation is a three-variable inequality checked at finitely many rational points. It requires no independence between increments except for the fresh choice of the next entering color in the seed-2 experiment.

## Statement and notation

Use the seed-2 lengths \(L_j\), discrepancies \(\Delta_j=\#_2-\#_1\), pressure \(\Psi(t)=\lim_j j^{-1}\log E L_j^t\), and exponent \(1+d\) from the complexity proof. The \(j\)-th color determines the sign of \(\Delta_j\), while \(L_j\) and \(|\Delta_j|\) are known from the first \(j-1\) colors. Let \(q=3/2,\ \rho=2/3\). Here \(\rho\) denotes a number. Define
\[
           x_j=\Delta_j/(3L_j),\qquad L_{j+1}=qL_j(1+x_j).
\]
Let \(Q\) be a completed smooth-interval scale and \(h,\beta\) the height and improved charge from a completed whole-stack search. The [verification](bellman.py) checks parameters \(r,\theta\) giving, for every \(0<v\le2\),
\[
 \begin{split}
  \Psi(-v)&\le -v\log q+\theta B_v(r),\\
  \Phi(-1)&\le\theta\, r^2/(1-r^2),\qquad
  J\le\theta\,r^2/(2(1-r)),                                      \tag{1}\\
  v\log q-\log2\ge\theta B_v(r)&\quad\Longrightarrow\quad d\le v.
 \end{split}
\]
Here \(B_v(r)=v(v+1)r^2/2+r^4(5-3r^2)/(1-r^2)^2\), \(\Phi\) is the fair-seed normalized pressure, and \(J=\Phi'_+(1)\). The last line follows from the first by strict increase of \(\Psi\). In the simple calculation which uses only a bound \(|x_j|\le r+o(1)\), one can take \(\theta=1\). The point of this proof is to give a smaller factor.

All occurrences of \(o(1)\) in estimates on single words below are **uniform over the color lists** as the depth increases. We keep \(h\) fixed. The values in [the results table](data/bellman.csv) are rounded outwards. At height 12 alone the parameter \(r=1/720\) permits \(\theta\le0.731842184\), so the exponent is at most \(2.709519355101385\).

## The accumulated discrepancy

The uniform interval estimate first gives \(|x_j|\le r_0+o(1)\) with \(r_0=1/(3Q)\). Every seed-2 length tends to infinity uniformly, as proved in the complexity argument. We can twice replace \(r_0\) by
\[
             \min\left(r_0,\frac{\beta}{3(q(1-r_0))^h}\right).
\]
In fact the final color may be chosen to align the last discrepancy with the total of all preceding ones in the stack. The stack bound \(\beta L_{j-h}+O(1)\) therefore holds also for \(|\Delta_j|\). Use \(L_j/L_{j-h}\ge(q(1-r_0))^h-o(1)\) to make the replacement. Take \(r\) at least the resulting bound and set \(a=q(1-r)>1\).

Now put \(S_j=\sum_{i=0}^j\Delta_i\). Splitting at the last \(h+1\) terms gives
\[
       |S_j|\le |S_{j-h-1}|+\beta L_{j-h}+O(1).
\]
Consequently
\[
      \limsup_{j\to\infty}\ \max\frac{|S_j|}{3rL_j}
            \le K_0:=\frac{\beta}{3r a^h(1-a^{-h-1})},             \tag{2}
\]
where the maximum is over all phases. Indeed the ratios are bounded by summing a geometric comparison on lengths, using a lower expansion factor strictly between 1 and \(a\) at sufficiently large levels. Their upper limit is at most \(a^{-h-1}\) times itself plus \(\beta/(3ra^h)\). This proves (2).

Just before revealing color \(j\) record
\[
                 u=\frac{|S_{j-1}|}{3rL_j},\qquad
                 y=\frac{|\Delta_j|}{3rL_j}.
\]
We have \(y\le1+o(1)\), \(u\le K_0/a+o(1)\) and \(u+y\le K_0+o(1)\), using the final color which aligns the signs. Let \((u'_+,y'_+),(u'_-,y'_-)\) be the two possible states at the next step, labeled by alignment and opposition respectively. If there is a tie either order works. Up to errors in the **first** coordinate bounded by \(\rho K_0 r/(1-r)+o(1)\), the new first coordinates are
\[
                      \rho(u+y),\qquad \rho|u-y|.
\]
Indeed their exact denominators contain the additional factor \(1+x_j\).

The two next magnitudes obey
\[
                   |y'_+-y'_-|\le 2r/(1-r)+o(1).                \tag{3}
\]
To see it, the two possible current words are complements of each other and have equal length \(L_j\). The next discrepancy in absolute value is the absolute alternating sum of the current letters. Complementation changes that sum \(b\) to \(3(L_j\bmod2)-b\), so the absolute values differ by at most 3. Dividing by \(3rL_{j+1}\) contributes only \(o(1)\) from this difference. The two next lengths differ by at most \(2qrL_j+o(L_j)\), giving the displayed error since each next magnitude is at most \(1+o(1)\).

Write \(z=(y'_++y'_-)/2\). For parameters
\[
               K\ge(1+r)K_0+r/(1-r),\qquad
               U\ge\max(K_0/a,\rho K)
\]
the triple \((u,y,z)\) satisfies, to within \(o(1)\),
\[
  0\le u\le U,\qquad 0\le y,z\le1,\qquad
         u+y\le K,\quad \rho(u+y)+z\le K.                       \tag{4}
\]
For the last bound use \(u'_++y'_+\le K_0+o(1)\), \(\rho(u+y)\le(1+r)u'_++o(1)\) and (3). All limit points therefore belong to the stated compact polytope. The uniform estimates for continuous test functions on it transfer back with \(o(1)\) error by compactness.

## The finite calculation

Choose \(A<0,\ B>0,\ C,D\le0\), with \(1+\rho^2 A-B\ge0\). Define
\[
     W(u,y)=E_0+A u^2+B y^2+C u+D y,\quad E_0=-AU^2-CU-D .
\]
On the indicated rectangle \(0\le W\le E_0+B\), by bounding the terms of known sign separately. Let \(g\) be the maximum over (4) of
\[
 y^2+\tfrac12\{W(\rho(u+y),z)+W(\rho|u-y|,z)\}-W(u,y).            \tag{5}
\]
Split at \(u=y\). On each piece the quadratic part is
\[
          (\rho^2-1)A u^2+(1+\rho^2 A-B)y^2+B z^2 .
\]
This is convex and the other terms are affine on that piece. It suffices to inspect the vertices of each half. The verifier takes every independent triple of face equations, solves with determinants and checks all the inequalities before evaluating (5). The coefficient choices used for each calculation are listed in the script. For instance at \(h=12\) take \(K=1.81,\ U=1.21,\ (A,B,C,D)=(-414,739,-228,-446)/1000\), giving \(g=0.724023\).

Define the following three error allowances:
\[
 \begin{split}
  e_1&=(2|A|U+|C|)\rho K r/(1-r),\\
  e_2&=B(r/(1-r))^2,\\
  e_3&=(E_0+B)((1-r)^{-2}-1),\qquad
                 \theta=g+e_1+e_2+e_3.
 \end{split}
\]
The first corrects the first-coordinate error by the derivative bound. The second accounts for using the average \(z\). The mean of the two squares exceeds \(z^2\) by \((y'_+-y'_-)^2/4\). The third covers the factor \((1+x_j)^t\) in front of the new potential for any \(|t|\le2\), since that factor is at most \((1-r)^{-2}+o(1)\). Thus if \(\mathcal F_{j-1}\) is the information in the first \(j-1\) colors,
\[
   y^2+E[(1+x_j)^t W(u',y')\mid\mathcal F_{j-1}]
                \le W(u,y)+\theta+o(1).                          \tag{6}
\]
The potential is nonnegative up to \(o(1)\) at all these states. Equivalently one may add a fixed positive constant and then take it to zero in the error bound.

## Multiplying the one-step estimates

Take \(t=-v\) with \(0<v\le2\) and \(b=B_v(r)\). By the even-power calculation in [the complexity note](complexity.md),
\[
        E[(1+x_j)^t\mid\mathcal F_{j-1}]
              \le 1+b y^2+o(1).
\]
Indeed at every even degree \(2k\ge2\) the factor \(y^{2k}\) is at most \(y^2\) on \([0,1]\), and the function is continuous on a larger compact interval. For \(t=-1\) one can take \(b=r^2/(1-r^2)\) directly. For \(1<t\le2\) Taylor's formula gives the same bound with \(b=t(t-1)r^2/(2(1-r))\), by the second derivative on \([-r,r]\).

Add \(b\) times (6) to this one-step inequality. The \(y^2\) terms cancel. With \(H_j=1+b W(u,y)\) we get
\[
        E[(1+x_j)^t H_{j+1}\mid\mathcal F_{j-1}]
          \le H_j+b\theta+o(1)\le(1+b\theta+o(1))H_j.
\]
Here \(H_j\) is bounded and at least \(1-o(1)\). Multiply by \(L_j^t\), which is already known, and iterate from any sufficiently large fixed depth. The sum of uniform \(o(1)\) log errors is \(o(j)\). This proves \(\Psi(t)-t\log q\le\log(1+b\theta)\le b\theta\).

At \(t=-1\) or near 1 the fair-seed formula in [the complexity proof](complexity.md) gives \(\Phi(t)=\Psi(t)-t\log q\), since \(d>1\). Divide by \(t-1\) as \(t\downarrow1\) and use the [right derivative identity](length_pressure.md) to finish (1).

## A conditional consequence for the fixed word

Set \(v_0=\theta r^2/(1-r)\). In the [single collision test](length_pressure.md), if the logarithm of the trit collision factor is sublinear along an unbounded sequence of heights in the corresponding complete prefixes, then every **existing** ordinary mean \(\lambda\) satisfies
\[
          q(1-v_0/2)\le\lambda\le q/(1-v_0/2).
\]
Use \(\Phi(-1)\le v_0,\ J\le v_0/2\) and \(e^{-x}\ge1-x\). The last two columns of the table subtract one to give the corresponding two-frequency. Both existence and the count hypothesis remain open. The exponent upper estimate in (1) does not require those hypotheses.

The height-33 stack with the height-28 interval input gives \(r=1/32000,\ \theta\le0.282083234\) and \(1+d\le2.709511292924919\). The [mesh certificate](mesh.md) sharpens that number using the same search inputs.
