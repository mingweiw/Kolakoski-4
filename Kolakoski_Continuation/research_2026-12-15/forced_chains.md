# Forced chains of consecutive windows

16 December 2026 · Proposed proof for review

Consider all length-\(n\) smooth words, for \(n\ge1\). Holding the height, phase and terminal symbol fixed in the [rectangle calculation](coverage.md) gives a list of words. Read this list in order from the largest left extension to the smallest. We call a nonempty list a chain.

**Theorem.** In a bilateral smooth row the consecutive length-\(n\) windows are a concatenation of entire chains. The words in each chain are distinct. After restricting to **any finite interval of starts**, the counts of all words in a chain are equal with at most two exceptional chains. Even on an exceptional chain any two counts differ by at most one.

Put \(P(n)\) for full smooth complexity, \(d(m)=P(m+1)-P(m)\) and \(b(m)\) for the number of bispecial words, admitting both extensions on both sides. The number \(G(n)\) of chains satisfies
\[
 \boxed{\qquad G(n)=3d(n-1)-b(n-1).\qquad}                         \tag{1}
\]
For example the \(912\,143\,297\,883\,050\) words of length one million form \(6\,442\,436\,316\) chains. The counts of all the words on any one of these lists can move together. Even very accurate agreement with an independent-draw benchmark for the sum of squared counts can coexist with [large differences for the number of missing words](sampling_test.md).

There is a scale estimate for every real power. In the canonical law \(\rho\), all the words of one chain \(C\) have the same cylinder probability \(p_C\). For fixed \(s\in\mathbb R\) let
\[
       G_s(n)=\sum_C p_C^s,\qquad
       Z_s(n)=\sum_{|v|=n}\rho[v]^s=\sum_C |C|p_C^s.
\]
Then, with positive constants depending only on \(s\),
\[
       \boxed{\quad G_s(n)\asymp_s Z_s(n)/n
                     = n^{-t(s)+o(1)}.\quad}                       \tag{2}
\]
Here \(\Psi(t(s))=s\log3-\log2\) in the [length pressure formula](renyi.md). In particular \(G(n)=n^{d+o(1)}\) with \(1+d\) the full complexity exponent.

## 1. Identifying the chains

Use the directed graph whose vertices are the length-\((n-1)\) words, with a length-\(n\) word as an edge from its prefix to its suffix. A vertex with one incoming and one outgoing edge forces them to be taken together in any bilateral row. Call the other vertices special, meaning left or right special or both. We prove the rectangle lists are exactly the paths between consecutive special vertices, keeping each edge once.

At a fixed code let the two extension coordinates be \(x,y\), with ranges \([0,A]\) and \([0,B]\) in integers. The length is \(m+x+y\). A left special word is exactly one with \(x=A\), and a right special word has \(y=B\). Indeed the left extreme is obtained by always including the left flank in the inverse derivatives. At length at least two this is exactly the condition that the initial run be a single and the derivative allow both left extensions, recursively. When the derivative is empty the words \(12,21\) allow both. The two length-one words are separate singletons in the construction. Use reversal at the other end.

Consecutive entries \((x,y),(x-1,y+1)\) of a diagonal have common overlap \((x-1,y)\) on the shorter diagonal. This overlap is neither left nor right special. Conversely at every vertex with both sides forced, \(x<A\) and \(y<B\), so its two extensions are precisely the consecutive edges given by \((x+1,y),(x,y+1)\). This proves the path assertion and excludes an isolated cycle made of forced vertices. The canonical mass is constant along a path by stationarity and unique extension.

There are \(d(n-1)\) right special and as many left special vertices, by counting edges. Each right special vertex starts two paths. Each exclusively left special vertex starts one. This gives (1), including the empty vertex for \(n=1\). A finite interval of starts can cut at most two of the paths. If both ends cut copies of the same path, the partial lists are a suffix and a prefix, so each edge appears either zero or one extra time, or either one or two extra times. A single cut inside one occurrence just selects a subinterval of its list. This proves all count assertions. The assertions for a finite smooth word follow by [bilateral extendability](complexity.md).

An exact consequence for empirical variation is useful. Pool all occurrences of the words in each chain and compare with the pooled canonical masses \(|C|p_C\). If \(M\) starts were used, the total variation distance may decrease by at most \(2n/M\) on pooling. Indeed after uniform redistribution on each chain the distance equals that of the pooled laws. Only the two partial lists can change anything, each affecting at most \(n\) occurrences since \(|C|\le n\) by the diagonal description. The triangle inequality gives the bound.

## 2. Right special moments

Let \(R_s(m)=\sum_{v\ {\rm right\ special},\,|v|=m}\rho[v]^s\). Reversal gives the same sum for the left side, by the cylinder formula. At a branch the conditional split is either fair or in proportions \(1:2\) by the [prediction theorem](next_digit.md). Summing over path starts therefore gives
\[
          G_s(m+1)\asymp_s R_s(m).
\]
For \(s\ne1\), summing over all right extensions also gives
\[
      |Z_s(m+1)-Z_s(m)|\asymp_s R_s(m),                            \tag{3}
\]
since the two possible nonzero multipliers \(2^{1-s}-1\) and \((1/3)^s+(2/3)^s-1\) have the same strict sign. For \(s=1\) use \(R_1(m)\asymp1/(m+1)\) from (1) of [that theorem](next_digit.md), proving (2) at this order.

For the other orders put \(r=2/3^s\) and \(\tau_m=\min\{i:B_i\ge m\}\), with \(B_i\) the padded length from the empty word. The [hinge identity](renyi.md) gives
\[
                          R_s(m)\asymp_s E r^{\tau_m}.              \tag{4}
\]
To check this step explicitly, the two hinge differences \(X_i,Y_i\) there have first differences, from \(m\) to \(m+1\), equal to
\[
       \Pr(C_i<m)-\Pr(B_{i+1}<m),\qquad
       \Pr(B_i<m)-\Pr(C_i<m),
\]
where \(C_i\) starts at a singleton. Both are nonnegative by the padded prefix coupling. Their sum is \(\Pr(\tau_m=i+1)\). The two coefficients of the hinge series have the same strict sign for \(s\ne1\), with weight \(r^i\). Apply (3). This proof treats \(m\ge1\), and the finite initial case is immediate.

## 3. Comparing different lengths without a logarithmic loss

For \(1\le m\le k\), let \(T=\tau_k-\tau_m\) and \(v=(k+4)/(m+4)\). Stop the length martingale at both indices as in [the prediction proof](next_digit.md). The overshoot factor is at most \(5/3\), and the growth in one step is at most 2. Consequently
\[
 E(q^{-T}\mid{\cal F}_{\tau_m})\asymp v^{-1},\qquad
                 T\ge\log_2 v-1,\qquad q=3/2.
\]
Write \(r^T=q^{-T}(qr)^T\). If \(s<1\) then \(qr>1\), giving
\[
 E r^{\tau_k}\ge c_s v^{-1+\epsilon_s} E r^{\tau_m},
                   \qquad \epsilon_s=\log_2(qr)>0.
\]
If \(s>1\), \(qr<1\) and
\[
 E r^{\tau_k}\le C_s v^{-1-\epsilon_s} E r^{\tau_m},
                   \qquad \epsilon_s=-\log_2(qr)>0.
\]
These estimates give summable bounds even for orders very close to one. For \(s<1\) sum (3) forwards from length zero using the first estimate. For \(s>1\) sum backwards from infinity using the second, since \(Z_s(k)\to0\) by the uniform lower bound on height. In each case the series is bounded by \(C_s n E r^{\tau_n}\). The same upper bound for \(Z_s(n)\) follows directly from \(|C|\le n\) and (4).

For the reverse inequality sum (3) on \([n,2n]\) for \(s>1\) and \([\lceil n/2\rceil,n]\) for \(s<1\). On each interval the hitting times differ by at most an absolute constant, by the lower growth factor \(4/3\). Each difference in (3) therefore has magnitude at least \(c_s E r^{\tau_n}\), and all have the same sign. Their absolute sum is bounded by \(Z_s(n)\), proving (2).

## 4. A typical word has long forced surroundings

Sample a word \(v\) at length \(n\) with probability proportional to \(\rho[v]^s\), including uniform sampling at \(s=0\) and canonical sampling at \(s=1\). The probability of lying within the first or last \(k\) places in its chain is at most
\[
                     2kG_s(n)/Z_s(n)\le C_s k/n .
\]
At every remaining place both the preceding and following \(k\) digits are **uniquely determined** by \(v\), in every smooth row containing it. This is a two-sided conclusion even when the sampling scheme has no stationary extension.

[The verifier](verify_prediction.py) builds the directed graph from literal words at short lengths. Independently it reads the intrinsic code and moving gap from each derivative history, and checks that the groups of edges are exactly the indicated paths. The [larger counts](data/prediction.csv) use (1) and the two bispecial histograms. Their index is the vertex length \(n-1\).
