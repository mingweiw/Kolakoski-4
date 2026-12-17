# A fifth-root bound by sorting tiles by their error

17 December 2026 · Proposed proof for review

Use the [ordinary two-sample test](two_samples.md). Let \(D_N=2\cdot3^N\), \(q=3/2\), \(1\le k\le N\), \(0\le m\le k/2\), and
\[
                          a=(m+1)/k .
\]
A slot specifies a type with one marked output digit. For an ordinary complete \(N\)-tile \(T\) in the prefix \(W[0:D_N]\), let \(\delta(T)\) be the total variation distance of its depth-\(m\) slot law from uniform. Give discarded sites score zero. Let \(\nu\) be the law obtained by sampling the physical site uniformly. As before write

* \(M\) for the number of complete copies of its \(N\)-type and \(G=E_\nu M\),
* \(F=C\log R\) for the product of the observed length factor with the log collision score inside this tile, and \(J=E_\nu F\).

The definitions and observations for \(G,J\) are unchanged. In particular the [rational upper estimate](two_measurements.md) using \(C(R-1)\) suffices if its rounding error is added back.

**Proposed bound.** Put \(z=G^2(1+J)a\). Then
\[
 \boxed{\qquad
   \Pr_\nu\{\delta>d\}\le9z^{1/5}d^{-4/5}\quad(0<d\le1),\qquad
   E_\nu\delta\le45z^{1/5}.
 \qquad}                                                         \tag{1}
\]
Consequently at every \(D_N/3\le n\le D_N\), the total variation error for all words of length \(l\) in \(W\), using lookahead, is at most
\[
             3(2/3)^N+135 z^{1/5}+(l-1)q^{-m}.                   \tag{2}
\]
One can always take the minimum with one. The constants here prioritize a simple estimate. The improvement over the seventh-root bound concerns the asymptotic rate. At the measured depths (2) by itself is trivial.

## 1. A tail for the type under a uniform slot

View \(\delta,F\) as functions on **all** abstract \(N\)-types. For \(U\ge1\) and \(0<d\le1\), write \(Q\) for the uniform slot law, giving each type weight proportional to its length. Then
\[
                   Q\{\delta>d,\ F\le U\}
                      \le 68\sqrt{aU}/d^2 .                      \tag{3}
\]
To prove it put \(\lambda=d/2\). In every tile with \(\delta>d\), at least a fraction \(d/2\) of its marks must be persistent at tolerance \(\lambda\). Indeed the stopping partition within that single tile gives \(\delta\le\lambda+\) its persistent fraction, simultaneously for every set of \(m\)-slots.

Apply (9) of the two-sample proof with \(w=(3m/2)\log(1/a)\), using \(w=0\) at \(m=0\). Since \(a\le1\),
\[
        w/k\le(3/e)\sqrt a ,
\]
by maximizing \(\sqrt a\log(1/a)\). When \(m>0\) the exponential tail in (9) is \(\sqrt a\). For \(m=0\) it is absent. The bound on the uniform probability of persistence with \(F\le U\) is therefore at most
\[
           \left[2(1+4\sqrt2+3/e)+1\right]\frac{\sqrt{aU}}\lambda
                  \le17\frac{\sqrt{aU}}\lambda .
\]
We used \(k-m+1\ge k/2\) and \(1/k\le\sqrt a\). Dividing by \(d/2\) proves (3).

## 2. A separate cutoff for each size of error

Let \(p=\Pr_\nu(\delta>d)\), assumed positive. Take
\[
                    U=5(1+J)/p .
\]
Removing \(F>U\) costs at most \(p/5\). On complete tiles the density of the observed slot law relative to \(Q\) is \(M\), taking zero on absent types. Its squared norm is \(G\). Cauchy–Schwarz and (3) give
\[
     \frac45 p \le \sqrt{G Q\{\delta>d,\ F\le U\}}
              \le\sqrt{68G}\left(\frac{5a(1+J)}p\right)^{1/4}
                     \frac1d .
\]
Rearrange and use \(5(5/4)^4\,68^2<9^5\). This proves the first bound of (1). The power of \(d\) is integrable at zero, giving the second bound by integrating the tail from zero to one. This step lets the tolerance for persistence vary with the tile error.

For any shorter prefix take just the complete \(N\)-tiles in it. The total error over those tiles is bounded by \(D_NE_\nu\delta\), by the triangle inequality for the signed error of each event. The last partial tile has length at most \(2^N\). Divide by \(n\ge D_N/3\), then couple uniform and empirical slots as in the two-sample proof. The chance that a uniform slot does not determine \(l\) letters is bounded by \((l-1)q^{-m}\). This proves (2). Passing to \(K=1W\) adds at most \(1/n\), and omitting lookahead costs at most \((l-1)/n\).

For instance, bounded \(G,J\) and \(k=\lfloor N/3\rfloor\) would give error
\[
        O\!\left(\left[\frac{\log(l+1)+\log\log n}{\log n}\right]^{1/5}\right)
\]
by taking \(m=\lceil\log_q(l N^{1/5})\rceil\) in the range \(m\le k/2\). Outside this range use the trivial bound, since the quantity on the right is then bounded below for large \(n\). The boundedness assumptions remain open.

## 3. Other moment orders

For \(r,s>0\), put \(G_r=E_\nu M^r\), \(J_s=E_\nu(1+F)^s\), and define
\[
      A=aG_r^{2/r}J_s^{1/s},\qquad b=\frac1{2+2/r+1/s}.
\]
The same argument gives
\[
                   p\le C_{r,s} A^b d^{-4b}.                     \tag{4}
\]
In fact take \(U=(2J_s/p)^{1/s}\) and apply Hölder's inequality to obtain
\[
              p/2\le G_r^{1/(1+r)}
                    (68\sqrt{aU}/d^2)^{r/(1+r)} .
\]
Here \(E_Q M^{1+r}=G_r\). Raising to \(2(1+r)/r\) and substituting \(U\) gives (4).

For \(0<A<1\) integrate the minimum of one and the bound in (4), splitting at \(d=A^{1/4}\). This yields
\[
  E_\nu\delta\ll_{r,s}
   \begin{cases}
     A^b & 2/r+1/s>2,\\
     A^{1/4}\log(e/A) & 2/r+1/s=2,\\
     A^{1/4} & 2/r+1/s<2 .
   \end{cases}
\]
Thus bounded **second** moments of both scores at a physical site would give a fourth-root rate for slots. These estimates use moments of observed scores. They require no tail hypothesis on tiles absent from the sample. All statements about moments staying bounded indefinitely are conditional.
