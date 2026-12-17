# A digit test using only lengths of repeated strings

15 December 2026

Let \(P(l)\) be the number of length-\(l\) smooth words in the full language. Set
\[
 q=3/2,\quad d_0=\log2/\log q,\quad \gamma=1+d_0,\quad
 R(l)=P(l)/l^\gamma\quad(l\ge1).
\]
For \(W=221121\ldots\) take the prefix of length \(m=D_N=2\cdot3^N\).
At distinct starts \(x,y\) measure the longest forward match \(l(x,y)\), stopping at a mismatch, the end of the prefix or the length cap \(\lfloor q^N\rfloor\). Define
\[
    C_N(w)=\frac1{m^2}\sum_{0\le x\ne y<m}w(l(x,y)),\qquad w(0)=0 .
\]
All the tests below use just this **one forward length histogram** and weights independent of the word being tested. In particular there is no need to differentiate the matched substrings as in [the two-direction test](raw_matches.md).

## Three sufficient conditions

**Theorem.** Each of the following sets of hypotheses suffices for ordinary half-density in \(W\) and \(1W\).

1. For some fixed \(\epsilon>0\), \(C_N(P R^\epsilon)=O(N^2)\).
2. The [smooth complexity exponent](complexity.md) is \(\gamma\), and \(C_N(P)=O(N)\).
3. \(P(l)=O(l^\gamma)\) and \(C_N(l^\gamma)=O(N^2)\).

In 1 no assumption is made on the growth of \(P\). In particular the single choice \(w(l)=P(l)^2/l^\gamma\) suffices with the quadratic bound. In 2 an exponent equality means \(P(l)=l^{\gamma+o(1)}\), a weaker assumption on complexity than in 3. The estimates on the scores remain open.

There is a scale-dependent version. Define \(T(l)\) to be the first height at least 1 at which a literal integration of the seed 2 with independent fair colors has length \(L_{T(l)}>l\). Define
\[
        X_h=L_h/q^h,\qquad a(l)=E X_{T(l)}^{-d_0}\quad(l\ge0).
\]
Then \(a\) is positive and nondecreasing, \(a(l)\asymp R(l)\) for \(l\ge1\). Put
\[
 b=\lfloor N/4\rfloor,\quad k=\lfloor b/128\rfloor,\quad
 v=\lfloor(4/3)^{k-4}\rfloor,\quad u=2^b.
\]
For large \(N\) another sufficient test is
\[
       \boxed{\quad (1+C_N(P))\log\!\frac{a(u)}{a(v-1)}
                              =o(N^2).\quad}                       \tag{1}
\]
In all cases the proof bounds the maximum discrepancy on *every subinterval* divided by \(m\), and works equally for any sequence of smooth intervals of lengths \(D_N\) satisfying the corresponding assumptions. It is only for the passage to ordinary density in the prescribed word that we require the scores at all large \(N\).

## 1. The change in potential at one length

The filtration at height \(h\ge1\) reveals the first \(h-1\) colors. The length \(L_h\) and the absolute mean sign \(U_h=|\#_2-\#_1|/L_h\) are known. The two choices of the next color multiply \(X_h\) by \(1\pm U_h/3\) in passing to \(X_{h+1}\). Thus the conditional mean increment of \(X_h^{-d_0}\) is
\[
 X_h^{-d_0} f(U_h),\qquad
 f(z)=\frac{(1+z/3)^{-d_0}+(1-z/3)^{-d_0}}{2}-1\asymp z^2
                   \quad(0\le z\le1).
\]
The comparison follows from the two bounds on the second derivative. Both stopping times at consecutive thresholds are bounded for each fixed threshold, by the [uniform growth estimate](complexity.md). Telescoping between them gives the **exact** formula
\[
    a(l)-a(l-1)=
      \sum_{h\ge1} E\big[\mathbf1_{\{L_h=l\}}X_h^{-d_0} f(U_h)\big]
                  \quad (l\ge1).                                  \tag{2}
\]
Every visit to length \(l\), including a repeated visit, contributes. The initial value is \(a(0)=(q/2)^{d_0}\).

Since \(l<L_{T(l)}\le 2l\) for \(l\ge1\) and \(q^{d_0}=2\),
\[
 a(l)\asymp l^{-d_0} E 2^{T(l)-1}\asymp l^{-\gamma}P(l).
\]
Indeed \(E2^{T(l)-1}\) counts the first longer vertices in the orientation-pair tree. This is the \(U(l)\) of [the lower-tail comparison](weak_tails.md), where \(P(l)\asymp lU(l)\). The same argument gives \(a(2l)\le C a(l)\). For instance after reaching a length at least three, each additional step grows it by at least \(6/5\), so at most four additional steps suffice to more than double it. The exceptional smallest thresholds cost only a fixed factor.

For the proof it suffices to use one of the increasing weights
\[
           w_\beta(l)=l^\gamma a(l)^\beta,\qquad
                   \beta=0,1,1+\epsilon .
\]
These are respectively comparable to \(l^\gamma,P(l),P(l)R(l)^\epsilon\). They satisfy \(w_\beta(2l)\le C_\beta w_\beta(l)\) and \(w_\beta(s)/w_\beta(t)\le(s/t)^\gamma\) for \(1\le s\le t\). By the positive lower bound on \(a\) it suffices to prove assertion 1 with \(0<\epsilon\le1\).

## 2. Many splits have two substantial children

Use the hierarchy of complete \(b\)-tiles contained in the tested interval, omitting the two possible partial ones at the ends. In a two-child split call a tile **balanced in length** if each child has at least \(\delta=1/1000\) of its length. This has no implication about the frequency of a digit. At all other tiles designate the sole child or the larger child as preferred.

Choose a uniform site in any one complete \(b\)-tile. At every step conditional on the path so far, the chance of going to a smaller, nonpreferred child of an unbalanced split is at most \(\delta\). The count \(J\) of these moves satisfies \(E2^J\le(1+\delta)^b\) by successive conditioning. Thus the fraction with \(J\ge b/64\) is at most \(((1+\delta)/2^{1/64})^b\), exponentially small.

If \(J<b/64\) and there are fewer than \(b/64\) balanced splits, the path differs from the deterministic preferred instructions at at most \(b/32\) steps, counting **all** balanced steps as exceptions. The number of these paths per complete tile is at most
\[
       \sum_{j\le b/32}\binom bj 2^j
          \le (1+2/64)^b 64^{b/32}<(4/3)^b .
\]
The ratio of the last two exponential bases is strictly less than one. The number of complete tiles is at most \(m(3/4)^b+3\), as in [the branching proof](raw_matches.md). The two partial tiles cost at most \(2^{b+1}=o(m)\). Thus all but \(o(m)\) sites have at least \(b/64\) balanced ancestors. In particular they have at least \(k\) such ancestors at heights in \([k,b]\).

## 3. Charging a length histogram

For every oriented type \(\theta\) of a balanced split at height \(h\) let \(c_\theta\) count its copies descending from the complete \(b\)-tiles. Let \(L_\theta\) be its length and \(U_\theta\) its absolute mean sign. Such a type has seed 2. The two child lengths are determined by the colors and the seed. With \(w=w_\beta\) set
\[
      Y_h=\frac1{m^2}\sum_\theta L_\theta c_\theta^2 w(L_\theta),
       \qquad K_h=E\!\left[\frac{2^h L_h}{w(L_h)}U_h^2\right],
\]
where \(K_h\) uses **all** oriented types of seed 2. Then
\[
        \sum_{h=k}^b Y_h\le C_\beta(1+C_N(w)).                       \tag{3}
\]
To see this, for each ordered pair of copies charge the first half of the identical offsets (round up) by \(w(L_\theta)\). Those positions match forward for at least half the length. For any given pair of positions there is at most one such charge at each height. Across charged heights the lengths are nested. The next smaller charged tile is in a child of the larger one, hence is at most \(1-\delta\) as long. The sum of charges is bounded by the largest divided by \(1-(1-\delta)^\gamma\). Doubling bounds the largest by a constant times the weight of the forward match, since \(2^b\le\lfloor q^N\rfloor\). On the diagonal we need only \(w(2^b)/m=O(1)\). Indeed \(T(l)\le C+\log_{4/3} l\) and so for \(0\le\beta\le2\),
\[
        w(l)\le C' l^{\gamma+2(\log 2/\log(4/3)-d_0)}\le C' l^5.
\]
Now \(2^{5/4}<3\). This proves (3).

Cauchy–Schwarz at one height bounds \(\sum_\theta L_\theta c_\theta U_\theta/m\) by \(\sqrt{Y_hK_h}\). Use the first \(k\) balanced visits from above in the specified range, allocating \(1/k\) at each, or at every available one in case of a shortfall. This selects entire tiles, and only \(o(m)\) sites can be short. On any subinterval \(I\), split off at most two boundary tiles per height. As in (4) of [the two-direction proof](raw_matches.md) this gives
\[
    \max_I\frac{|\#_2(I)-\#_1(I)|}m
       \le o(1)+\frac{2^{b+2}}{mk}
           +\frac1k\sqrt{C_\beta(1+C_N(w))\sum_{h=k}^b K_h}.        \tag{4}
\]

## 4. Summing over lengths

The point of (2) is that \(2^h L_h/w_\beta(L_h)=X_h^{-d_0}/a(L_h)^\beta\). Since \(v\le L_h\le u\) for \(k\le h\le b\), it gives
\[
 \sum_{h=k}^b K_h
    \le C\sum_{l=v}^u\frac{a(l)-a(l-1)}{a(l)^\beta}
    \le C\int_{a(v-1)}^{a(u)}\frac{dy}{y^\beta}.                    \tag{5}
\]
For \(\beta>1\) the integral tends to zero whether \(a\) stays bounded or diverges. This proves 1. For \(\beta=1\) the integral is the logarithm in (1). If the complexity exponent is \(\gamma\), then \(\log a(u)=o(N)\) by the comparison in section 1, proving 2. For \(\beta=0\) and \(P(l)=O(l^\gamma)\) the integral tends to zero since \(a\) increases to a finite limit. This proves 3. The ratio \(k/N\) tends to a strictly positive constant in each case.

In particular even without knowing the exponent, \(C_N(P)=o(N)\) would suffice by (5). That version is vacuous. In fact \(C_N(P)\ge cN\) for all sufficiently large \(N\) in every smooth word. At length \(l\) the sum of squares of the occurrence counts is at least \((m-l+1)^2/P(l)\). Use lengths \(l=2^j\le2^b\), multiply by \(P(l)\) and sum. The geometric comparison for \(w_1\asymp P\) bounds the total charged to an off-diagonal pair by a fixed multiple of \(P(l(x,y))\), while the diagonal divided by \(m^2\) contributes \(O(P(2^b)/m)\). This proves the lower bound.

## 5. Measurements

The [length table](data/length_matches.csv) sums the forward histogram of [the raw pair census](raw_matches.md). Here are rounded values. The last column uses hypothesis 1 with \(\epsilon=1\).

| \(N\) | Cap \(t\) | \(P(t)\) | \(C_N(P)\) | \(C_N(l^\gamma)\) | \(C_N(P^2/l^\gamma)\) |
|---:|---:|---:|---:|---:|---:|
| 11 | 86 | 9,662 | 9.649112 | 118.771691 | 1.969442 |
| 12 | 129 | 28,218 | 10.863994 | 141.816662 | 2.033425 |
| 13 | 194 | 83,630 | 12.098753 | 165.663600 | 2.097330 |
| 14 | 291 | 247,818 | 13.335152 | 189.805955 | 2.160634 |
| 15 | 437 | 739,358 | 14.583847 | 214.381092 | 2.224081 |

At \(N=15\) the exact numerator of \(C_N(P)\) is \(12\,010\,738\,936\,838\,044\), with denominator \(28\,697\,814^2\). The forward and backward scores of the derivative-height test at that level are about \(12.747036\) and \(12.747265\), respectively. The lengths agree as multisets in both directions.

The [checker](verify_length_matches.py) uses the second-difference formula for \(P(l)\) at every needed length, checks the word-count lower bound at each length in each prefix, and bounds nonintegral powers by rational intervals. It reduces logarithms to arguments between 1 and 2, uses the series for twice the inverse hyperbolic tangent with a geometric remainder, and reduces the exponential to \([0,1]\) with a degree-32 Taylor approximation and remainder at most \(2/33!\). The scores certify finite observations only.
