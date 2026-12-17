# Log lengths on neighboring phases

15–16 December 2026

Use a uniform list \(\phi\) of \(h\) entering colors. Write \(L_h(a,\phi)\) for the length from seed \(a=1,2\). Let \(g_a\) be the phase permutation on reading that digit. We give an unconditional comparison at each edge, then a quantitative implication from the [odd phase gaps](phase_gap.md) to the fluctuations of lengths. This argument does not use the physical length tilt, the splitting of components or the interval search.

Let
\[
      X=L_h(2,\phi),\quad Y=L_h(1,\phi),\quad q=3/2,
      \quad G_h=\min_{1\le j\le h}\delta_j .
\]
Here \(G_h\) is the spectral gap on **all nonconstants**. Indeed the functions even in the last color are the functions on the preceding level, with the preceding permutation action. Split off the odd part and iterate. Each finite gap is positive by transitivity.

## The estimates

For every \(h\ge1\),
\[
 \begin{split}
  \sum_{c=1}^2 E\left|\log X(\phi)-\log X(g_c\phi)\right|&\le12\log q,\\
  E \exp\left(\frac{G_h}{100}\,\left|\log X-E\log X\right|\right)&\le25 .
 \end{split}                                                       \tag{1}
\]
In the first inequality \(X(\phi)\) denotes the same seed-2 length even on the edge for digit 1. In particular the distribution of the ratio across a single edge is tight uniformly in height, in both directions. This does not bound the maximum ratio.

Some consequences:

* Along a single sequence of fair entering colors, \(|\log X-E\log X|=O(\log(h+1)/G_h)\) almost surely, by Markov and Borel–Cantelli.
* If \(\inf_h\delta_h=g>0\), then the [length pressure](complexity.md) satisfies
\[
                   \Psi(t)=t u,\qquad |t|\le g/100,               \tag{2}
\]
  where \(u\) is the [almost sure fair growth rate in logarithms](fair_speed.md). At an individual height \(0\le\log E X^t-t E\log X\le\log 25\) throughout this range. In particular a failure of linearity on every neighborhood of zero would force \(\liminf_h\delta_h=0\). This implication requires no threshold on the size of a hypothetical uniform gap. It leaves the value of \(u\) unspecified.
* At any height, a large measured logarithmic spread itself bounds a gap from **above**. For example \(\operatorname{Var}(\log X)\le500000/G_h^2\) by \(x^2\le2e^x\) at \(x\ge0\). The purpose is uniform control in \(h\), not good numerical constants at small heights.

A different estimate, using a quantitative gap and a length certificate, is in [the decay test](spectral_decay.md). It reaches a larger interval of pressures and the critical inverse moment under its stated hypothesis.

## A logarithmic edge identity

Write \(u_h=E\log L_h(1)\), \(v_h=E\log L_h(2)\), \(m_h=(u_h+v_h)/2\). The seed-1 expansion is a prefix of the seed-2 expansion at fixed colors. Also \(u_{h+1}=m_h\). For the fair seed, the mean ratio of successive lengths conditional on the current word up to complementation is \(q\). Consequently \(m_{h+1}-m_h\le\log q\). Thus
\[
                0\le v_h-u_h=2(m_h-m_{h-1})\le2\log q .
\]
For each \(c\) put \(x_c=L_h(c,\phi),\ y_c=L_h(c,g_c\phi)\). By a first expansion into \(cc\),
\[
       v_{h+1}=\frac12\sum_{c=1}^2 E\log(x_c+y_c) .
\]
Since \(x_c,y_c\) have identical marginal laws and \(x_c+y_c\ge\max(x_c,y_c)\),
\[
      \sum_c E|\log x_c-\log y_c|\le 4(v_{h+1}-u_{h+1})
                                                \le8\log q .
\]
Replace both endpoints on the \(c=1\) edge by the seed-2 lengths there. This costs at most \(2(v_h-u_h)\), proving the first bound in (1).

## Small powers on the graph

For \(0<|t|=p\le1/4\) set \(a_h=E Y^t,\ b_h=E X^t,\ M_h=(a_h+b_h)/2\). The same recursions give
\[
       a_{h+1}=M_h,\qquad b_{h+1}=\tfrac12\sum_c E(x_c+y_c)^t .
\]
If \(t>0\), then \(1\le M_{h+1}/M_h\le q^t\). For \(t<0\) both inequalities reverse. Use nondecreasing lengths and conditional Jensen. In particular
\[
 \begin{aligned}
  E(X^{t/2}-Y^{t/2})^2
      &\le |b_h-a_h|=2|M_h-M_{h-1}|\le2(q^p-1) M_h,\\
  b_h &\ge(2-q^p)M_h .
 \end{aligned}                                                     \tag{3}
\]

For positive \(x,y\),
\[
  (x^{t/2}-y^{t/2})^2
        \le3\,\big|x^t+y^t-2((x+y)/2)^t\big| .                    \tag{4}
\]
For negative \(t\) the arithmetic-geometric inequality gives even constant one. For positive \(t\), set \(a=x^t,\ b=y^t\). Since \(2t\le1\), twice the power of the arithmetic mean is at least \(\sqrt{2(a^2+b^2)}\). Subtract \(a+b\) and rationalize. The resulting lower bound is
\[
 \frac{(a-b)^2}{\sqrt{2(a^2+b^2)}+a+b}
            \ \ge\ \frac{(\sqrt a-\sqrt b)^2}{\sqrt2+1}.
\]
The expression inside the absolute value in (4) has the same sign on all edges. Consequently, writing \(D_c=E(x_c^{t/2}-y_c^{t/2})^2\), one has
\[
       D_1+D_2\le12|M_h-2^{-t}b_{h+1}|\le12(2^p-1)M_h .
\]
For the last comparison, when \(t>0\) the value \(2^{-t}b_{h+1}\) lies between \(M_h\) and \(2^{-t}(2q^t-1)M_h\), by Jensen and the one-step ratio bound. The upper factor is at most \(2^t\), since \(2q^t-1\le q^{2t}\le4^t\). For negative \(t\) the value lies below \(M_h\) and above \(2^p(2q^{-p}-1)M_h\). Equivalently one needs \(2^p(2q^{-p}-1)\ge2-2^p\), which follows from \(2\ge q\).

Apply the spectral inequality to \(Z=X^{t/2}\). For \(g_1\) first change the seed at each endpoint, bounding the square of a sum of three terms by three times their squared sum. From (3) we get
\[
 \begin{aligned}
 G_h\operatorname{Var} Z
  &\le\tfrac14(3D_1+D_2+6E(X^{t/2}-Y^{t/2})^2)\\
  &\le[9(2^p-1)+3(q^p-1)]M_h
   \le 10p\, E Z^2 .
 \end{aligned}
\]
For example the last inequality follows from the chords from 0 to \(1/4\), using \(2^{1/4}<1.19\) and \(q^{1/4}<1.11\).

Take \(t=\pm G_h/100\). The gap is at most 2, and \(\operatorname{Var}Z\le E Z^2/10\). Any median \(m\) of \(\log X\) gives a median \(e^{tm/2}\) of \(Z\). Each median lies at least at the mean minus one standard deviation by the one-sided Chebyshev inequality. Hence \(e^{tm/2}\ge(\sqrt{0.9}-\sqrt{0.1})\|Z\|_2\). Squaring and summing the two signs gives \(E\exp(G_h|\log X-m|/100)\le5\). Jensen and the triangle inequality give the second bound in (1). The limit \(E\log X/h\to u\) follows by the fair growth theorem and bounded convergence. This proves (2).

See [critical sums, §3](critical_sums.md) for a consequence if the gaps stay positive. In that case divergence of \(\sum_h\exp(m_h-hu)\) would force the canonical component digit means all to equal \(3/2\) up to a null set.
