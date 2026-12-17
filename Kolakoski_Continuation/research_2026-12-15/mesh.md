# Piecewise quadratic certificates for length growth

15 December 2026

Here we strengthen the [two-orientation bound](bellman.md) by allowing a different affine correction in each triangle of a mesh. The resulting [exponent and pressure bounds](data/mesh.csv) are unconditional for the full smooth language. The two columns labeled **if_tests** still require the two hypotheses at the end of the earlier proof. There is also a [finite version](finite_energy.md) that bounds the squared discrepancy of the tile at a canonical mark.

## 1. State and transition

Take any completed fixed-charge stack of height \(h\), with [improved charge](growth.md) \(\beta\), and a smooth interval bound \(1/Q_0\). Use \(q=3/2,\ \rho=2/3\). Starting at seed 2, let \(L_j,d_j\) be length and signed discrepancy at height \(j\) for successive fair orientations. Put \(x_j=d_j/(3L_j),\ C_j=\sum_{i=0}^j d_i\). Choose \(r\) with \(|x_j|\le r+o(1)\) uniformly over all orientations. The [verifier](mesh.py) uses the same two improvements from \(1/(3Q_0)\) as the preceding proof. Let
\[
 a=q(1-r),\qquad K_0=\frac{\beta}{3r a^h(1-a^{-h-1})},\qquad
 K\ge\max\left(1,(1+r)K_0+\frac r{1-r}\right),\quad
                  K_0/a\le\rho K.
\]
Use coordinates scaled by \(K\),
\[
       u=\frac{|C_{j-1}|}{3rK L_j},\qquad
       y=\frac{|d_j|}{3rK L_j}.
\]
At each new sign, label the outcomes by alignment or opposition to the earlier sum. By the two-orientation argument the two next states lie close to
\[
        (\rho(u+y),z),\quad(\rho|u-y|,z),
             \qquad z=(y'_++y'_-)/2 .
\]
The first-coordinate error is at most \(\rho r/(1-r)+o(1)\) and the second at most \(r/(K(1-r))+o(1)\). The latter uses the change of at most three in the absolute alternating sum on complementation, and the relative difference in the next lengths. All limit triples belong to
\[
   0\le u\le 2/3,\quad 0\le y,z\le b,\quad u+y\le1,\quad
                      \rho(u+y)+z\le1,                            \tag{1}
\]
where \(1/K\le b\le1\). In fact \(u+y\le K_0/K+o(1)\). States used below can be treated on the closed domain by taking limit points. Equivalently project to that domain whenever the excess is \(o(1)\), changing every continuous expression here by \(o(1)\).

## 2. Certifying an inequality everywhere

Use
\[
                   W(u,y)=A u^2+B y^2+P(u,y)
\]
with \(A\le0,\ B\ge0,\ 1+\rho^2A-B\ge0\). Here \(P\) is the continuous linear interpolant of the [given values](data/mesh_parameters.csv) on the grid of mesh \(1/m\), split along descending diagonals. The grid contains precisely the points of \(0\le u\le2/3,\ 0\le y\le b,\ u+y\le1\) with integer multiples of \(1/m\) as coordinates. In the tables \(b=\mathrm{cap}/m\). Subtract the minimum of \(W\) when using it as a nonnegative potential. This constant cancels in
\[
   g=\max_{(1)}\left\{y^2+\tfrac12\big(W(\rho(u+y),z)
                         +W(\rho|u-y|,z)\big)-W(u,y)\right\}.      \tag{2}
\]
After all three evaluations of \(P\) are confined to particular triangles and \(u-y\) has fixed sign, the nonlinear part of the expression is
\[
              (\rho^2-1)A u^2+(1+\rho^2 A-B)y^2+B z^2 .
\]
It is convex, so on that polytope the maximum occurs at a vertex.

For reproducibility write \(X=mu,Y=my,Z=mz\). The relevant planes are from these families, with integral \(i\),
\[
\begin{gathered}
 X=i,\quad Y=i,\quad Z=i,\quad
 2(X+Y)=2i\ \text{or}\ 3i,\quad 2(X-Y)=3i,\\
 2(X+Y)+3Z=3i,\quad 2(X-Y)+3Z=3i,\quad 2(Y-X)+3Z=3i .
\end{gathered}
\]
These include all boundary faces of (1), the plane \(X=Y\), the input mesh and the inverse images of the two output meshes, on the respective sides of \(X=Y\). Outside the relevant side a plane can be discarded. It suffices to include the planes for grid coordinates and diagonal sums in their actual ranges. Extra subdivisions are harmless.

Every vertex is an intersection of three independent planes. All nonzero absolute determinants of these displayed normals divide 48, checked by enumeration. We use units \(1/144\) for \(X,Y,Z\) so that the output coordinates multiplied by \(m\) are also on that lattice. The verifier computes all these intersections and tests the inequalities with integers. It evaluates (2) using barycentric coordinates on each triangle. The first two stored parameters are \(A,B\), followed by the grid values in increasing order of index pairs, all in units of \(10^{-8}\). A linear program was used to suggest the numbers. The proof only uses the final integer tests.

## 3. Accounting for the errors

Let \(d_u,d_y\) be the largest absolute changes of \(P\) along horizontal and vertical grid edges. An upper bound \(H\) on the range of \(W\) and two Lipschitz bounds are
\[
  H=\max P-\min P-A\rho^2+B b^2,\qquad
      H_u=md_u-2A\rho,\qquad H_y=md_y+2B b .
\]
On each triangle the derivatives of the affine part are given by the horizontal and vertical edges scaled by \(m\). Integrate the gradient on a line segment inside the domain to use both bounds together.

For \(|t|\le2\) take
\[
 \boxed{\quad
 \theta=K^2\left(g+H_u\frac{\rho r}{1-r}
              +H_y\frac r{K(1-r)}
              +H\big((1-r)^{-2}-1\big)\right).
 \quad}                                                           \tag{3}
\]
Then with the potential \(K^2 W\) we have precisely (6) of [the earlier proof](bellman.md), with its coordinates rescaled. Indeed the two Lipschitz bounds cover the two state errors, the oscillation covers the factor \((1+x_j)^t\) and \(K^2 y^2=x_j^2/r^2\). Therefore all of (1) there holds with (3). In particular if \(0<v\le2\) and
\[
 v\log q-\log2\ge\theta\left(\frac{v(v+1)}2r^2+
                                 \frac{r^4(5-3r^2)}{(1-r^2)^2}\right)
\]
then the full smooth complexity exponent is at most \(1+v\). The right derivative giving canonical excess speed satisfies \(J\le\theta r^2/(2(1-r))\).

For the small height-12 input, \(m=9,\ b=5/9\) gives 1,899 candidate vertices. The verified \(\theta\le0.692234563\) gives an exponent at most \(2.709518918684517\). The improvement here is within the height-12 calculation. The stronger interval search at height 28 already gives a smaller exponent.

For the height-33 stack with the height-28 scalar input, \(K=1,\ m=12,\ b=1\). The [integer table](data/mesh.csv) uses 5,882 vertices and gives \(\theta\le0.255968451\), \(1+d\le2.709511292779251\), and \(J\le1.24989\cdot10^{-10}\). The [finite-height version](finite_energy.md) uses the same grid with extra slack in the scale.

With the [height-35 interval bound](fixed_cost.md) and the same stack we may take \(r=1/84000,\ K=21/8,\ m=42,\ b=16/42\). The check on 84,098 vertices gives a gain at most 0.142290672, hence \(\theta\le0.980738917\). The smaller scale \(r\) more than compensates for the larger \(\theta\). We obtain
\[
               1+d\le 2.709511292145371,\qquad J\le6.9498\cdot10^{-11}.
\]
The integer coefficients in [the saved certificate](data/mesh_parameters.csv) can be checked directly without the floating-point optimization.
