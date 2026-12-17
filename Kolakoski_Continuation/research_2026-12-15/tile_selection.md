# A direct test using just two collision sums

15 December 2026

This test for the classical word uses **whole-prefix** counts at several heights. It requires neither local repetition tests in short blocks nor tightness of any one count. A bounded contribution in a moving band can suffice. Its proof uses the [length martingale from the archive](../length_credit.md) and a selection of **whole** tiles. In particular it does not assume the canonical horizontal law is ergodic.

## A numerical sufficient condition

Use the two-start word \(W=221121\ldots\), \(q=3/2\) and \(D_N=2\cdot3^N\). Discard the one incomplete \(N\)-tile, if present, at the end of the first \(D_N\) sites. Write \(M\) for the remaining length. The discarded length is less than \(2^N\). The retained interval \(I=[0,M)\) is tiled at every height \(h\le N\).

Pair each \(h\)-tile type with the one obtained on flipping its last color. Their output words are complements of the same length \(L_u\), where \(u\) denotes the pair. There are \(2^h\) pairs and \(\sum_u L_u=3^h\). Write \(c_h(u)\) for the number of tiles in the pair, counting **both** orientations together, in all of \(I\). Form two numbers
\[
  C_{N,h}=\frac{3^h}{M^2}\sum_u L_u c_h(u)^2,\qquad
  T_{N,h}=\frac{2^h}{M^2}\sum_u L_u^2 c_h(u)^2 .                 \tag{1}
\]
They are at least one. In fact the probability of the pair at a uniform physical site is \(p_u=L_uc_h(u)/M\). The two sums are \(\sum p_u^2/\pi_u\) for the reference distributions \(\pi_u=L_u/3^h\) and \(\pi_u=2^{-h}\), respectively. The first is also \(3^h\) times the collision probability of the first \(h\) trits. The second is \(2^h\) times the collision probability of just the pair.

**Theorem 1.** Ordinary half-density in \(W\) and \(1W\) follows if for some \(k(N)\to\infty\), \(k(N)\le N\),
\[
  \boxed{\displaystyle
    \liminf_{N\to\infty}\sum_{h=k(N)}^N
           \frac{1}{\sqrt{C_{N,h}T_{N,h}}}>0 .}                \tag{2}
\]
For example it suffices for the geometric mean of (1) to be at most a fixed multiple of \(N\) on a positive fraction of the heights. A bounded geometric mean at **one** growing height per prefix suffices too. The theorem allows any intermediate trading of the two counts. The asymptotic condition has not been proved.

Here is a finite estimate behind (2). Denote the discrepancy of a tile by \(d=\#_2-\#_1\) in one of its two orientations. Put \(a_u=|d|/L_u\), \(m_u=L_u/q^h\) and define
\[
 K_h=2^{-h}\sum_u \sqrt{m_u}\,a_u^2,\qquad
 X_{N,h}=\frac{3^h}{M^2}\sum_u L_u c_h(u)^2\sqrt{m_u}.
\]
Then \(\sum_{h\ge1}K_h\le72\), and
\[
 \boxed{\displaystyle
 \max_{0\le n\le D_N}\frac{|\#_2(W[0:n])-\#_1(W[0:n])|}{D_N}
 \ \le\ \frac{2^N}{D_N}+
       \left(\frac{\sum_{h=k}^N K_h}{\sum_{h=k}^N 1/X_{N,h}}\right)^{1/2}.}          \tag{3}
\]
One may always replace \(X_{N,h}\) on the right by \(\sqrt{C_{N,h}T_{N,h}}\) by Cauchy–Schwarz.

**Proof.** Choose a seed and successive entering colors independently and fairly. For this paragraph the seed stays fixed as more colors are drawn. Let \(m_h\) be the normalized length of the word after \(h\) expansions and \(a_h\) the magnitude of its mean digit sign. The last color affects neither number. Revealing that color makes \(m_{h+1}=m_h(1\pm a_h/3)\) with fair signs. Thus
\[
 E\sqrt{m_h}-E\sqrt{m_{h+1}}\ \ge\ K_h/72
\]
by \((\sqrt{1+z}+\sqrt{1-z})/2\le1-z^2/8\), \(|z|\le1/3\). The same inequality at step zero uses the fair seed. Telescoping from \(m_0=1\) gives summability. This is precisely the square-root potential in the archive, with the discrepancy scaled by 3.

For fixed \(n\), keep the complete \(h\)-tiles before \(n\) in \(I\). The omitted part of that prefix has length at most \(2^N\), since either a single \(h\)-tile is clipped or \(n\ge M\). The sum of the absolute values of **all** the \(h\)-tile discrepancies in \(I\), divided by \(M\), is at most
\[
  \sum_u p_u a_u\le \sqrt{K_h X_{N,h}}.                         \tag{4}
\]
Indeed \(2^{-h}\sqrt{m_u}=L_u/(3^h\sqrt{m_u})\). Take the positive part of the left side of (3) minus \(2^N/D_N\), square, divide by \(X_{N,h}\), and sum over \(h\). This proves (3). The numerator tends to zero whenever \(k(N)\to\infty\). The same bound on discrepancy divided by \(n\) costs at most a factor three for \(D_N/3\le n\le D_N\). Restoring the initial 1 changes the discrepancy by at most a bounded amount after shifting the endpoint. This proves the theorem.

The needed tail of \(K_h\) is qualitative. For example a large value of the denominator at a single finite \(N\) gives no estimate of its future values.

## Different successful heights for different sites

There is a stronger version which can tolerate very large contributions to (1) from rare pairs. Let
\[
   r_h(u)=\frac{3^h c_h(u)}{M},\qquad
   Z_{N,k}(x)=\sum_{h=k}^N
          \frac{1}{r_h(u_h(x))\sqrt{m_{u_h(x)}}},
\]
where \(u_h(x)\) is the pair of the tile at \(x\in I\). There is never a zero denominator here. Use the **same prefix** to count at all heights.

**Theorem 2.** For \(1\le k\le N\) and any \(\delta>0\), the left side of (3) is at most
\[
 \frac{2^N}{D_N}+
 \Pr_{x\in I}\{Z_{N,k}(x)<\delta\}+
 \sqrt{\frac{\sum_{h=k}^N K_h}{\delta}}.                     \tag{5}
\]
In particular it suffices that on some \(k(N)\to\infty\),
\[
       \lim_{\delta\downarrow0}\limsup_{N\to\infty}
                   \Pr_I\{Z_{N,k(N)}<\delta\}=0 .              \tag{6}
\]
For example, if on all but a vanishing fraction of sites there is a growing number of heights at which \(r_h\sqrt{m_u}\) is at most a fixed multiple of that number, the sum stays bounded below there.

**Proof.** Go from the largest tiles to smaller ones. For a tile \(U\) at height \(h\) in pair \(u\), put
\[
  w(U)=\min\left(1-\sum_{V\text{ earlier ancestor of }U}w(V),\
                 \frac{1}{\delta r_h(u)\sqrt{m_u}}\right).
\]
The earlier sum is constant throughout \(U\) by nesting. A singleton expansion with unchanged support still counts as a separate height. The total weight on a site is \(\min(1,Z_{N,k}(x)/\delta)\), so the untreated mass is at most \(M\Pr\{Z_{N,k}<\delta\}\).

For any subprefix, every partially included tile lies in the single \(N\)-tile at its right endpoint. Since the weights total at most one at a site, these pieces together cost at most \(2^N\). If the prefix ends after \(M\) use this bound for the omitted tail instead. For the full tiles, write \(\mu(U)=L_u/M\) and \(v(U)=r_h(u)\sqrt{m_u}\). Cauchy–Schwarz gives
\[
 \begin{split}
 \left(\sum_U \mu(U) w(U) a_u\right)^2
 &\le \left(\sum_U\mu(U)v(U)w(U)^2\right)
       \left(\sum_U\frac{\mu(U)}{v(U)}a_u^2\right)\\
 &\le \frac1\delta\sum_{h=k}^N K_h .
 \end{split}
\]
In the first factor use \(v w\le1/\delta\) and \(\sum\mu w\le1\). In the second sum, grouping by pair cancels the count \(c_h(u)\) and only occupied pairs occur. This proves (5).

Theorem 1 is also a corollary. Put \(b_h=1/X_{N,h}\), so \(E_I v(U_h(x))=X_{N,h}\). By Cauchy–Schwarz at the site,
\[
        Z_{N,k}(x)\sum_{h=k}^N b_h^2 v(U_h(x))
                    \ge \left(\sum_{h=k}^N b_h\right)^2 .
\]
Taking expectations gives \(E_I(1/Z_{N,k})\le1/\sum b_h\), sufficient for (6). Formula (3) avoids the loss from thresholding.

## Further flexibility

Any nonnegative function \(w\) of the log length ratio satisfying
\[
       \sum_{j\in\mathbb Z} \min(1,e^j)\sup_{j\le s<j+1}w(s)<\infty
\]
can replace \(1/\sqrt{m_u}\) by \(w(\log m_u)\) in the site sum. Replace \(K_h\) by \(\sum_u(L_u/3^h)w(\log m_u)a_u^2\), which is summable by [the fixed-band estimate, equation (6)](../length_credit.md). Give zero capacity to a tile where \(w=0\) and otherwise use \(v=r_h/w\). The same proof gives (5). This permits, for instance, \(w(s)=1\) for \(s\le0\) and \(w(s)=(1+s)^{-1-\epsilon}\) for \(s>0\). Only logarithmic growth of normalized length enters this penalty.

The site sum can even use different capacities at different occurrences of the **same** pair. At each \(h,u\) give the occurrences \(U\) any nonnegative capacities \(b(U)\) obeying
\[
           \sum_{U\text{ in }(h,u)} b(U)
                   \ \le\ \frac{M}{3^h}w(\log m_u).
\]
Use \(Z=\sum_{U\ni x} b(U)\) in (5), with the last form of \(K_h\). In the proof use \(b(U)/\delta\) for the cap and \(v=1/b(U)\) when \(b(U)>0\). The second factor is unchanged as an upper bound. This allows unused capacity on a repeatedly covered region to help elsewhere, with a separate budget for every pair.

The proof gives a test for ordinary digit density only. No estimate on the canonical component entropy and no asymptotic uniformity within a tile have been used.

## An exact finite allocation test

One can allow a choice at each **site** within a tile as well. This gives a condition in terms of sets of distinct types and has a finite maximum-flow formulation.

Fix \(k\le N\), the same \(w\) as above, and write
\[
     b_{h,u}=\frac{L_u}{3^h}w(\log m_u),\qquad
     V(A)=\sum_{h=k}^N\ \sum_{u:\ \exists x\in A,\ u_h(x)=u} b_{h,u}
             \quad (A\subset I).
\]
A type is paid for once at each height, no matter how often it occurs and even if only one site of one copy is in \(A\).

**Theorem 3.** Ordinary half-density follows if for some \(k(N)\to\infty\), for every fixed \(\eta>0\),
\[
      \liminf_{N\to\infty}
           \min_{A\subset I:\ |A|\ge\eta M} V(A)>0 .             \tag{7}
\]
Here and below take \(0<\eta\le1\). It is enough to test sets consisting of unions of \(k\)-tiles.

To prove this, let \(E\) be the sites at which \(a_{u_h(x)}>\epsilon\) at **every** tested height. The set \(E\) is a union of whole \(k\)-tiles. Every pair it uses at each height has \(a_u>\epsilon\), so
\[
      V(E)\le\epsilon^{-2}\sum_{h=k}^N K_h .
\]
Outside \(E\) take the highest tile with \(a_u\le\epsilon\) at each site. These tiles form a disjoint partition of the complement, by nesting. A prefix clips at most one of them. Consequently
\[
  \max_{n\le D_N}\frac{|\Delta[0,n)|}{D_N}
       \le \frac{2^N}{D_N}+\epsilon+|E|/M .                     \tag{8}
\]
For fixed \(\epsilon\), (7) makes the last fraction tend to zero. Then let \(\epsilon\) decrease. This also shows why a sufficient lower bound cannot simply be checked on \(A=I\).

For a finite optimization let \(F(s)\) be the maximum flow in the following network, \(s>0\):

* The source supplies each physical site with capacity \(1/M\).
* Each site is connected with capacity 2 to the \(N-k+1\) different nodes \((h,u_h(x))\).
* A node \((h,u)\) has capacity \(s b_{h,u}\) to the sink.

Sites having identical lists of nodes can be merged by adding their source capacities. In particular one can work with \(k\)-tiles in place of individual sites. A minimizing cut has cost at most one and never cuts a capacity-2 edge. Thus max-flow min-cut gives exactly
\[
          1-F(s)=\max_{A\subset I} \big(|A|/M-s V(A)\big).
\]
Enlarging a site set to the union of its \(k\)-tiles adds no new nodes. Condition (7) is equivalent to \(\lim_{s\to\infty}\liminf_N F(s)=1\). In one direction take \(s\) larger than the reciprocal lower bound in (7) for the chosen \(\eta\). In the other, choose \(s\) so \(1-F(s)<\eta/2\) eventually and rearrange. The finite obstruction (8) therefore gives
\[
   \max_{n\le D_N}\frac{|\Delta[0,n)|}{D_N}
       \le\frac{2^N}{D_N}+\epsilon+1-F(s)
                        +s\epsilon^{-2}\sum_{h=k}^N K_h .
\]
No large network solution is needed for the simpler tests. For instance sending each occurrence its equal share of the budget \(b_{h,u}\), then dividing equally among its sites, gives a feasible assignment up to truncation at the site capacities and implies (7) from (6).

### Finite network check

[The literal implementation](verify_flow.py) starts from the first \(D_N\) digits, generates their prefix sums, then visits each complete \(N\)-tile and its descendants. It groups sites with identical lists of pairs. Here \(w(s)=\mathbf1_{\{s\le\log3\}}\). All capacities with scale \(s=1/r\) are multiplied by \(Mr3^N\) and computed as integers. The residual cut and the attained flow agree in all 71 [recorded cases](data/flow.csv) through \(N=12\). For instances with at most 14 groups the program additionally enumerates every cut on the group side.

At \(N=12\) take \(r=13-k\), so the total budget over all possible types in the selected levels is one. The values below are rounded for display.

| Heights | Equal division across occurrences and sites | Maximum flow |
|---|---:|---:|
| 12 | 0.737292 | 0.737292 |
| 11–12 | 0.806731 | 0.849434 |
| 10–12 | 0.855803 | 0.927528 |
| 9–12 | 0.887624 | 0.964019 |

For \(k=11,\ s=1\), even after optimal allocation the deficit is positive. The cut witnesses it with 8,454 sites. At \(k=10,\ s=1\) all sites can be covered in this example.

## Large-prefix inputs

For \(N=31\), the [integer moments](data/moments31.csv) give
\[
 C_{31,31}\le1.499968121910,\qquad
 T_{31,31}\le1.925057159054,\qquad
 \sum_{h=16}^{31}\frac1{\sqrt{C_{31,h}T_{31,h}}}
                    \ge 13.632476297594 .
\]
The last four terms alone sum to at least 3.048034673973. [verify_moments.py](verify_moments.py) evaluates the lower bounds by integer square roots on the integer products in (1), rounding each term down at scale \(10^{12}\).

There is a separate **all-site** check which needs only the [largest pair counts](data/paired.csv) and [largest lengths](data/lengths.csv). Use again the weight \(\mathbf1_{\{m\le3\}}\). At level \(h\) where every type meets the length restriction, each site gets at least \(M/(3^h\max_u c_h(u))\) times its demand by equal division with \(s=1\). Add these lower bounds, using zero for any failing level. At \(N=31\) the four highest levels have maximum counts \(16,26,48,103\) respectively, so the total guaranteed share is
\[
 \frac{M}{D_{31}}\left(\frac{2}{16}+\frac{6}{26}
          +\frac{18}{48}+\frac{54}{103}\right)\ge1.255041075358 .
\]
Every site is covered at \(s=1\) in this **finite** instance. The same four-level lower bound, using all available heights when \(N<4\), is at least this large at every \(2\le N\le31\). The [table](data/flow_bounds.csv) gives rigorous lower bounds from the maxima, with the first number of top levels sufficient by this calculation. It need not be the best possible number. This certificate sums lower bounds separately, without assuming a site realizes more than one of the maxima. It does not enumerate the large networks.

An asymptotic test suggested by the observations is to keep \(s\) fixed, take a growing lower cutoff such as \(\lfloor N/2\rfloor\), and prove that the mass of the uncovered part tends to zero. The theorem allows the more flexible order of limits stated above. Extrapolation from four consecutive levels at finite depth would be unwarranted.
