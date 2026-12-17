# Two one-sided bounds for the prescribed sequence

15 December 2026

A [whole-stack certificate with fixed charge](fixed_cost.md) bounds the sum of consecutive digit discrepancies. The last two colors can be chosen almost independently as far as that sum is concerned. Here we use both choices to constrain **how fast prefix discrepancies can change**. The resulting upper and lower frequency endpoints have different magnitudes.

Write \(W=221121\ldots\), \(S(n)=\sum_{i<n}W_i\), \(D(n)=2S(n)-3n\), \(q=3/2\). Thus the fraction of twos up to \(n\) is \((1+D(n)/n)/2\). Put \(n_j=S^j(n)\), \(d_j=D(n_j)\), with \(n_0=n\). Fix an exhausted stack search with height \(h\ge4\), scale \(Q\), toll \(T\), peak \(M\) and greatest successful driver length \(l\). Use
\[
          p=h+1,\qquad
          \beta=\max_{1\le i\le l+1}\frac{\lfloor iT/Q\rfloor}{i}.
\]
By the [integer improvement](growth.md), any driver interval \(v\) in a smooth hierarchy satisfies
\[
               \left|\sum_{j=0}^{h}\Delta_j(v)\right|
                         \le\beta |v|+O(1),                       \tag{1}
\]
where \(\Delta_j\) is the discrepancy after \(j\) integrations. The additive term is independent of the interval and entering colors. The previous annulus argument also gives \(\limsup |D(n)|/n\le1/Q\).

## The envelope

For \(j\ge2\) put
\[
     G_j=|d_j-d_{j-1}|+|d_{j-1}-d_{j-2}|+|d_{j-2}|,\qquad
     \sigma=\limsup_{n\to\infty}G_2/n_2 .
\]
For every fixed \(j\ge2\), \(\limsup G_j/n_j=\sigma\). Indeed the arguments \(S^{j-2}(n)\) cover a sequence with bounded gaps, while \(S,D\) have bounded increments. The same observation shows \(\limsup|D(n)|/n\le\sigma\). We have \(\sigma\le5/Q\) by the preceding paragraph.

Flip the last entering color in (1) to align the last discrepancy with the earlier sum. Then flip the penultimate entering color and again align the last discrepancy. The penultimate discrepancy changes sign. The last one retains its absolute value to within three. Indeed its signed value up to sign is the alternating sum of the penultimate word, and complementing the digits changes that sum from \(z\) to \(3\epsilon-z\) for length parity \(\epsilon\). Consequently
\[
     |\Delta_h|+|\Delta_{h-1}|+
             \left|\sum_{j=0}^{h-2}\Delta_j\right|
             \le\beta|v|+O(1).
\]
This uses the search at **all** phase choices. The alternative signs need not occur in \(W\). Apply the bound to \(v=W[n:S(n)]\) in its actual orientations. Successive expansions are the consecutive annuli \([n_j,n_{j+1})\). The sum telescopes, giving
\[
                  G_p\le\beta(n_1-n_0)+|d_0|+O(1).               \tag{2}
\]

Suppose \(0<x<1/20\) is an upper bound for \(\sigma\) and put \(a=q-x/2\). For \(d\in[-x,x]\) set
\[
       F_x(d)=
       \frac{\beta(1+d)+2|d|}
            {(3+d)a^h+2(a+1)a^{h-2}\max(d,0)},\qquad
       F(x)=\max_{d=-x,0,x} F_x(d).
\]
Then
\[
               \boxed{\quad \sigma\le F(x),\qquad
                 \limsup_{n\to\infty}D(n)/n\le(a/q)^2 F(x).\quad}    \tag{3}
\]
For the second bound we require \((5/8)(a/q)^2 F(x)<1\), automatic for the iterations used here.

**Proof.** Pass to any subsequence along which all \(n_i/n,d_i/n\) through \(p\) converge. Use the same symbols for the limits after dividing by \(n\), so \(n_0=1,\ d_0=d\in[-x,x]\). The recurrence \(n_{i+1}=q n_i+d_i/2\) gives \(n_{i+1}\ge a n_i\). The two inequalities
\[
     2d_0-d_1\le |d_1-d_0|+|d_0|\le x n_1,\qquad
     2d_0-d_2\le G_2\le x n_2
\]
give more when \(d>0\). The first uses the bound for \(G_2\) starting one step earlier, with the possible rounding of \(S^{-1}(n)\) causing only bounded errors before passage to the limit. Thus \(n_2\ge a n_1+d_+\), \(n_3\ge a n_2+d_+\), where \(d_+=\max(d,0)\). Propagation yields
\[
       2n_p\ge(3+d)a^h+2(a+1)a^{h-2}d_+.
\]
Divide (2) by the resulting lower bound to get \(G_p/n_p\le F_x(d)\). The function is fractional linear separately on the two sides of zero. Taking the three endpoints proves the first assertion.

For the positive discrepancy, put \(A=G_p\). We have \(A\ge d_p-2d_{p-i}\) for \(i=1,2\) by the triangle inequality. Hence
\[
        n_p\ge q^2 n_{p-2}-(5/8)(A-d_p).
\]
Applying the earlier lower length estimate only through \(p-2\) is permitted by \(p-2\ge3\). It gives \(A\le c q^2 n_{p-2}\), with \(c=(a/q)^2 F(x)\), still using (2) for \(A\). Therefore
\[
                   (1-5c/8)A+(5c/8)d_p\le c n_p .
\]
Since \(A\ge d_p\), this gives \(d_p/n_p\le c\). Bounded gaps transfer the result to all prefix lengths, proving (3).

## Producing the interval

Starting at \(x=5/Q\), iterate the first bound in (3), rounding each result **up** on the grid \(10^{-21}\), until the grid value is unchanged. At the last step let \(c=(a/q)^2 F(x)\). The final frequency interval is
\[
                      [(1-x)/2,\ (1+c)/2].
\]
When \(\beta\ge27\), the maximizing branch is \(d=0\). Indeed on the negative half the derivative has sign \(2\beta-6\), and on the positive half the numerator's relative slope at zero is \(1+2/\beta\). That of the denominator is \((1+2(a+1)/a^2)/3\ge29/27\). In this case the iteration thus uses simply \(F(x)=\beta/(3a^h)\).

[The rational calculation](prefix_envelope.py) uses only the rows marked as fixed-cost stack searches in [the search summary](data/fixed_summary.csv). The [results table](data/prefix_envelope.csv) also records the last maximizing branch, the number of rounds and both discrepancy bounds. For example the small height-12 calculation gives
\[
                  [0.498758194392862,\ 0.501239750350012].
\]
Both endpoints are rounded outwards. These are bounds for subsequential limits in the particular fixed word and also in \(1W\), which differs by an initial letter. They have no finite prefix-length cutoff at which they must already hold.

With the [completed height-33 test](fixed_cost.md), \(\beta=18239/301\) and the maximizing branch is zero. The enclosure becomes
\[
                  [0.499984389353803,\ 0.500015610321276].
\]
[Overlapping stacks](tower.md) improve this interval slightly, and give a specified additive error for every length. For an exact cutoff at a slightly wider radius see [the last exceptions](departures.md).
