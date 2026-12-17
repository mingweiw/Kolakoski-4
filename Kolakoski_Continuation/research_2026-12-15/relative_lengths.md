# A global match count and the length of a typical tile

17 December 2026 · Proposed proof for review

The [one-count test](persistent_marks.md) asks for a match count of smaller order than \(N/\log N\) in probability. We give a condition on **lengths alone** which allows a count of order \(N\). Only one depth is used for comparing words. At the other depths we need only the boundaries of tiles.

Write \(W=22112122\ldots,\ K=1W,\ q=3/2,\ D_N=2\cdot3^N\), and \(S(t)=\sum_{i<t} W_i\). Number sites from zero. Here is the version using ordinary substrings.

* Choose \(x\) uniformly in the first \(D_N\) sites. Count the starts there matching the next \(l_N\) digits at \(x\), including \(x\) itself. Call this count \(M\). Use
\[
  l_N=\min\{\lfloor q^N\rfloor,\lceil D_N/T_N\rceil\},
             \qquad T_N=\min\{t:S^N(t)\ge D_N\}.
\]
Superscripts denote iteration. Comparisons can read past the last start.
* A tile of height \(h\) is \([S^h(i),S^h(i+1))\). Retain the complete height-\(N\) tiles in the sample, of combined length \(m\). Each lower height partitions this **same interval**. Let \(t_h\) be its number of height-\(h\) tiles and \(L_h(x)\) the length of the tile containing \(x\). Put
\[
                     Y_h(x)=\frac{L_h(x)t_h}{m}.                 \tag{1}
\]
Put \(Y_h=1\) outside the retained part. This changes a fraction at most \(2^N/D_N\) of the sample.
* Choose \(h\) independently and uniformly in \(1,\ldots,N\).

**Theorem 1.** If \(M/N\) and \(Y_h\) are tight, the ordinary frequency of twos in \(K\) tends to one half. In other words, a sufficient condition is
\[
 \boxed{\qquad \lim_{A\to\infty}\limsup_N
       \Pr\{M>AN\ \text{or}\ L_h(x)>A m/t_h\}=0 .\qquad}          \tag{2}
\]
The length event refers only to the retained part.

One can check the length hypothesis by bounding the average of the [actual second moments](length_moments.md)
\[
              B_{N,h}=\frac{t_h}{m^2}\sum_{\text{tiles }I}|I|^2 ,
\]
since this is the conditional mean of \(Y_h\) given \(h\) and retention. Tightness in (2) needs less. The denominator \(m/t_h\) uses only observed lengths. It need not approximate \(q^h\). No local string count is assumed.

## 1. Variants and a trade between the observations

The theorem also holds for the [stopped reading](single_count.md). Take any positive integer cap \(l_N\le Cq^N\) with fixed \(C\ge1\). Stop earlier when \(N\) trimmed run derivatives first leave a singleton. Count equality of the resulting strings, including their lengths. For a trimmed derivative list the run lengths and delete singleton runs at the two exposed ends, deleting a sole singleton just once. For the length statistic replace \(S(i)\) by \(P(i)=S(i)-1\) on \(i\ge1\). Begin the retained interval at 1. At most \(1+2^N\) sites are omitted. The shifted cuts can also be found by grouping equal exclusive stopping endpoints **before capping**. Indeed all starts in \([P^h(i),P^h(i+1))\) end at \(Q^h(i+1)\), where \(Q(j)=S(j-1)+2\) is strictly increasing.

Here are extensions for either reading. Choose any deterministic set \(\mathcal H_N\subset[1,N]\) of \(k_N\to\infty\) integer heights. At each site let \(Y_*\) be the \(\lceil\theta k_N\rceil\)-th smallest ratio in this set, for fixed \(0<\theta\le1\). Set \(X_N=L_N/q^N\), with value 1 at discarded sites. Use natural logarithms and let \(\log_+ y=\max(0,\log y)\).

**Theorem 2.** For any \(p>1,\ 0\le b<\log 3/\log(5/3)\), it suffices that
\[
   \boxed{\qquad
     \frac{M}{k_N}\,
     \frac{(1+\log_+Y_*)^p}{1+X_N^b}
                  \quad\text{be tight.}\qquad}                  \tag{3}
\]
In particular, take \(b=0\) to omit the extra length allowance. One can replace \(Y_*\) by the ratio at a uniform height in the set if \(\theta<1\). A failure at the quantile then causes failures on at least a fraction \(1-\theta\) of the heights. This proves Theorem 1 from Theorem 2 by taking all heights, \(b=0\) and, for instance, \(\theta=1/2\).

In (3) the count can be decreased to the minimum of
\[
          \frac{D_N}{|I|}\#\{y\in I:z(y)=z(x)\}
\]
over all intervals of starts in the sample containing \(x\), with \(z\) the chosen string. Thus one may optimize the comparison interval separately at each site. The ratios (1) still use the common retained interval.

For example if \(M(\log N)^\alpha/N\) and \(\log_+Y_h/(\log N)^\gamma\) are tight at a uniform height from 1 to \(N\), any \(0\le\gamma<\alpha\) suffices. Choose \(p>1\) with \(\gamma p<\alpha\). This includes some cases with \(0<\alpha<1\), where the single-height test needs further information.

These are conditional results. Neither growth hypothesis is established for the classical word. The proof explains why unusually **short** initial pieces of the expansion must be considered when the denominator in (1) is allowed to vary.

## 2. A weighted estimate in the uniform slot law

In either convention, a tile type consists of a seed digit and a list of entering colors. The slot specifies a type and a marked offset. Let \(\mathcal Q_j\) be uniform on its \(D_j\) slots. The digit sign is \(2d-3\). Write \(U_j\) for the sign mean in a tile and \(X_j\) for its length divided by \(q^j\). Use the [truncated length estimate](band_counts.md) in the form
\[
 \sum_{h\ge1} E_{\mathcal Q_h} U_h^2{\bf1}_{X_h\le R}
                          \le 18(1+\log(4R/3)),\qquad R\ge1.       \tag{4}
\]
This follows by taking the concave function equal to \(x(1+\log(4R/(3x)))\) up to \(4R/3\) and constant thereafter, on the length martingale under fair bits. Its expected loss at time \(h\) dominates the summand divided by 18.

Put \(\phi(y)=(1+\log_+y)^p\). For \(D\ge1\), define
\[
       F_h(D)=E_{\mathcal Q_h}\frac{U_h^2}{\phi(X_h/D)} .
\]
Integrate (4) at \(R=D e^v\) with probability density \(p(1+v)^{-p-1}\) on \(v\ge0\). This gives
\[
      \sum_{h\ge1}F_h(D)
         \le 18\left(1+\log(4D/3)+\frac1{p-1}\right).             \tag{5}
\]

Split a uniform \(j\)-slot at height \(h\le j\). Let \(A_{j,h}\) be the number of height-\(h\) subtiles divided by \(q^{j-h}\). It is the normalized length of the word after the first \(j-h\) integrations, before the remaining \(h\). We have
\[
    (U_h^2,X_h)\ \text{independent of } A_{j,h},\qquad
    \Pr\{A_{j,h}\le z\}\le z\quad(z>0).                            \tag{6}
\]
Here \(U_h,X_h\) refer to the subtile at the mark. An upward trit specifies an only child, a first child of a pair or a second child of a pair. Indeed the first \(h\) upward trits give its length and squared mean, without using the final digit. The remaining \(j-h\) trits give the normalized length of the earlier word. These two sets of trits are independent by the [two projection rules](persistent_marks.md). The earlier word has the uniform slot law for its length, hence density \(X_{j-h}\) against fair bits. This proves the lower-tail estimate, also for \(j=h\) with \(A=1\).

Use \(A_{j,h}\ge1/2\) as bin zero, and \([2^{-a-1},2^{-a})\) for \(a\ge1\). Then
\[
 E_{\mathcal Q_j}\frac{U_h^2}{\phi(X_h A_{j,h}/D)}
      \le G_h(D):=\sum_{a\ge0}2^{-a}F_h(2^{a+1}D),\qquad
 \sum_{h\ge1}G_h(D)\le C_p(1+\log D).                              \tag{7}
\]
In particular the bound on a given \(h\) works for **all** \(j\ge h\).

## 3. An estimate inside actual large tiles

Fix \(d=0\) for the stopped reading. For ordinary strings take \(d\) a large fixed positive integer. Write \(H=N+d\). Work in complete height-\(H\) tiles \(T\) of the sample. Define the ratio using only this parent
\[
       Y'_h=\frac{L_h(x)\#\{h\text{-tiles in }T\}}{|T|}
            =\frac{X_h A_{H,h}}{X_H}.                             \tag{8}
\]
In the ordinary case drop the last \(l_N\) sites of each \(T\), or all if shorter. The discarded fraction is at most \(2(3/4)^d+o(1)\) by the [ceiling inverse bound](plain_substrings.md), since \(l_N T_N\le2D_N\). In either case the \(H\)-slot now specifies the reading at every retained start.

We use a counting rule for a set of sites with the same reading and \(M\le B\). There are at most \(2B\) such sites, even for the optimized count. Indeed keep a subfamily of the witnessing intervals covering their union, minimal under deletion. Its overlap is at most two since among three intervals sharing a point, two of them cover the third. Each kept interval \(I\) contains at most \(B|I|/D_N\) matches. Sum these bounds. For a given depth-\(j\) slot specifying the reading on a set of sites, its threshold \(B\) may depend on that slot. Dividing by \(D_N\) when summing over slots gives the factor \(2\cdot3^{j-N}\) times a uniform slot average. We will use the rule at a **single threshold per slot**.

An actual seed expands in \(r\) steps to length at most \(\kappa v^r\) with \(\kappa=2,\ v=5/3\). Indeed in each row the piece is an interval of \(W\). The next length is its digit sum in either convention. Since there is no 222, length \(l\) increases to at most \((5l+2)/3\). Add one and iterate from a single digit.

Fix \(K_0>1\) and write \(C\ge1\) for the fixed cap multiplier, using 1 for ordinary strings. Put \(D_*=\kappa K_0 C\). In a tile \(T\) choose \(r=0\) when \(X_H<vD_*\). Otherwise take the integer \(r\ge1\) with
\[
               v^r D_*\le X_H<v^{r+1}D_* .
\]
Since \(X_H\le(4/3)^H\), we have \(r<H\). Put \(j=H-r\). When \(r>0\), split \(T\) into at most \(\kappa v^r\) tiles of height \(j\) and drop the last \(l_N\) sites of each, or the entire piece if shorter. This discards at most \(\kappa v^r l_N/|T|\le1/K_0\) of each large tile. On the rest the \(j\)-slot specifies the reading. For the stopped rule this uses the fact that the uncapped word reaches at least the right boundary of the \(N\)-tile.

Write \(E_h\) for the event on these remaining sites
\[
                 M\phi(Y'_h)\le B k_N (1+X_H^b),                 \tag{9}
\]
where \(B\) is fixed. We claim
\[
          \frac1{k_N}\sum_{h\in\mathcal H_N}
                  E_x U_h^2{\bf1}_{E_h}\longrightarrow0.          \tag{10}
\]

First take \(h\le j\). All the \(h\)-tiles of the \(j\)-piece also occur in \(T\), so \(A_{H,h}\ge q^{-r}A_{j,h}\). Thus
\[
          Y'_h\ge\frac{X_h A_{j,h}}{vD_*(qv)^r}.
\]
Also \(1+X_H^b\le C_1 v^{br}\) with \(C_1=1+(vD_*)^b\). At fixed \(r\) this gives a threshold in (9) depending only on the \(j\)-slot. Apply the counting rule to bound this part of \(E_x U_h^2{\bf1}_{E_h}/k_N\) by
\[
       2 B C_1 3^d (v^b/3)^r\,G_h(vD_*(qv)^r).                   \tag{11}
\]
The sum over \(r\ge0,h\ge1\) is finite by (7). This proves a vanishing contribution from the tail in \(h\). For every fixed finite initial set of heights, just bound the original terms by \(1/k_N\) each.

When \(h>j\), the same counting rule with \(U_h^2\le1,\ \phi\ge1\) gives (11) with \(G_h\) replaced by 1. There are at most \(r\) such heights. Hence the tail in \(r\) is uniformly small by \(v^b<3\). Every fixed finite initial set of \(r\)'s again gives a vanishing contribution, using the trivial \(1/k_N\) per term and at most \(r\) heights per \(r\). This proves (10).

## 4. Returning to the observed mean

On complete \(H\)-tiles let
\[
           R_h(T)=\frac{Y'_h}{Y_h}
                  =\frac{m\,\#\{h\text{-tiles in }T\}}
                              {|T|t_h}.
\]
Give it value zero elsewhere. For fixed \(h\), \(E_x R_h\le1\) by summing over tiles, since the complete \(H\)-tiles lie in the retained part at \(N\). Thus, except on a fraction at most \(2/(\theta F)\) of the sample, at most \(\theta k_N/2\) heights in the set have \(R_h>F\). Use \(F>1\). For the remaining sites, at least \(\theta k_N/2\) heights satisfy \(Y'_h\le FY_*\). Also \(X_N\le q^d X_H\) by containment. Since \(\phi(Fy)\le\phi(F)\phi(y)\), a fixed upper bound in (3) then gives (9) with another fixed \(B\) at each of these heights.

For \(\lambda>0\), stop a complete \(H\)-tile if its absolute sign mean is at most \(\lambda\). Otherwise split and repeat until reaching individual digits. By the [nested partition argument](persistent_marks.md), on any prefix of at most \(D_N\) starts the absolute signed sum divided by \(D_N\) is at most
\[
         (1+2^H)/D_N+\lambda+
          \Pr_x\{|U_h|>\lambda\text{ at every }1\le h\le H\}
\]
where the event uses complete \(H\)-tiles only. For sites outside the discards and satisfying both selections, this event gives
\(\sum_{h\in\mathcal H_N} U_h^2{\bf1}_{E_h}\ge\theta k_N\lambda^2/2\). Their contribution to the probability therefore vanishes by (10). Make the exceptional probability in (3) small by tightness, choose \(F,K_0\) and, if needed, \(d\) large to control the discards, and then let \(N\) grow. The error can be made arbitrarily small by also taking \(\lambda\) small. Each large prefix of length \(n\) has \(D_N/3\le n\le D_N\) for some \(N\). Restoring the initial 1 changes the discrepancy by at most one. This proves Theorem 2.

Any uniform upper bound \(\kappa v^r\) for actual seed lengths, \(v>4/3\), gives the corresponding range \(b<\log3/\log v\). For instance the [finite interval bound](fixed_cost.md) gives \(v=3/2+1/56000\) with a larger constant, since the next length is at most \(v l+5\,338\,214\,283/56\,000\). The elementary choice \(v=5/3\) already allows \(b=2\).

One can also reduce the price of a long subtile in (3). Replace \(\phi\) by any positive nondecreasing function \(\psi\), equal to one up to 1, such that \(1/\psi(e^v)\) is a continuous survival function of finite integral on \(v\ge0\) and \(\sup_{y>0}\psi(Fy)/\psi(y)<\infty\) for fixed \(F>1\). Use this survival function in (5) and the bounded ratio in the selection step. For instance, with \(u=1+\log_+y\), one can take \(\psi(y)=u(1+\log u)^p\) for any \(p>1\). The integral then equals \(1/(p-1)\).

**What failure would require.** Suppose \(M/N\) is tight but half-density fails. There are a constant \(\delta>0\) and arbitrarily large \(N\) on which at least fraction \(\delta\) of sites have \(|U_h|>\delta\) at all \(1\le h\le N\). For a uniform site among these and an independent uniform \(h\in[1,N]\), one must have along this subsequence
\[
                  \frac{(1+\log_+Y_h)^p}{1+X_N^b}\to\infty
                    \quad\text{in probability}.                   \tag{12}
\]
Indeed take the offending sites from the stopped partition. If using \(H=N+d\) for ordinary readings, require persistence only through \(N\), discard incomplete \(H\)-tiles and use (10) with \(R_h\le F\) at the chosen height. For any fixed upper threshold on the ratio, (9) then holds unless \(M/N\) is large. Make all discarded fractions arbitrarily small as before. In particular, almost all intermediate tiles seen by these sites would have to be arbitrarily long relative to the **observed** average at the same height.

## 5. Removing the cap and choosing the length comparison

The same estimate covers a reading with **no cap**. For instance take the full first-singleton strings at depth \(N\), and a uniform \(h\) between 1 and \(N\). Half-density follows if
\[
      \frac{M}{N}
      \left(1+\log_+\min\{X_h,X_N Y_h\}\right)^p
                    \quad\text{is tight},\qquad p>1 .              \tag{13}
\]
With no cap, subdividing a large parent need not determine the entire reading. The factor \(X_N\) now appears explicitly inside the logarithm. One can always use just \(X_h=L_h/q^h\) in (13). No estimate on the number of ancestors in the sample is needed in this version.

Here is a more general statement, also including small and growing caps. In the stopped rule take any positive integer cap \(l\), or set \(l=\infty\) for no cap. For ordinary substrings read any fixed number \(l\) of digits with \(l T_N=O(D_N)\). The parameters can depend on \(N\). In particular the ordinary length \(\lceil D_N/T_N\rceil\) is allowed on its own. Put \(c=l/q^N\).

**Theorem 3.** At every tested \(h\), choose any deterministic probability weights \(w_t\) on \(h\le t\le N\). They may depend on \(h,N\), and even on the site's abstract \(h\)-slot as defined in §2, using the same rule for each copy of that slot. Form
\[
   Z_h=\min\left\{X_h,\ cY_h,\
          Y_h\left(\sum_{t=h}^N w_t/X_t\right)^{-1}\right\}.
\]
Omit the middle entry when \(l=\infty\). Take the same quantile as in Theorem 2, now of the \(Z_h\)'s, denoting it by \(Z_*\). As before take the ratios to be one on the omitted end sites. With \(p,b,k_N\) as in that theorem, half-density follows from tightness of
\[
              \frac{M(1+\log_+ Z_*)^p}{k_N(1+(L_N/l)^b)} .        \tag{14}
\]
Use just 1 for the denominator factor in parentheses if \(l=\infty\). The optimized match intervals and the uniform random height variant are still valid. Taking all weight at \(t=N\) gives (13). Giving positive weights to several heights permits a separate choice of the best upper height at each site, with cost at most \(1/w_t\) on the entry \(X_tY_h\).

**Proof.** Use the complete \(H\)-tiles of §3. For ordinary strings the first discard costs \(O((3/4)^d)+o(1)\) since \(lT_N=O(D_N)\) and \(l=O(2^N)\). For finite \(l\) use the same subdivision with \(D_*=\kappa K_0 c\), allowing even \(c<1\). We still have \(r<H\), since \(X_H\le\kappa v^H/q^H<v^H D_*\). The fractional discard for \(r>0\) remains at most \(1/K_0\). Also \(L_N/l\le q^d X_H/c\le q^d v^{r+1}\kappa K_0\). When \(l=\infty\) use \(r=0,\ j=H=N\) throughout.

For \(h\le t\le H\) define \(R_{t,h}\) as the ratio of the within-\(t\)-tile version of (1) to (1) itself. Only use sites in complete \(H\)-tiles, setting \(R_{t,h}=0\) elsewhere. As in §4,
\[
     X_t Y_h R_{t,h}=X_h A_{t,h},\qquad E_x R_{t,h}\le1 ,
\]
with the identity on complete tiles. For each \(h\) we have the simultaneous bound
\[
           \Pr_x\left\{\max_{h\le t\le H}R_{t,h}>F\right\}\le1/F .
\]
Indeed, on any \(t\)-tile the ratio is the average of \(1/Y_h\) over that tile. Take the maximal tiles violating the bound, keeping only one copy in the case of equality of intervals. They are disjoint and the total of \(1/Y_h\) on the retained sample is \(m\). Thus at all but \(2/(\theta F)\) of the sites we lose at most \(\theta k_N/2\) heights.

For \(h\le j\), define the following variable read in the \(j\)-slot,
\[
              V=1+\frac{1}{A_{j,h}}
                     +\sum_{t=h}^N\frac{w_t}{A_{\min(t,j),h}} .
\]
Under the uniform slot law, condition on the \(h\)-slot. The weights are fixed and every denominator uses only trits above level \(h\). Each reciprocal has conditional mean one by canceling the length bias in (6), so \(E(V\mid h\text{-slot})=3\). Since \(A_{t,h}\ge q^{-r} A_{\min(t,j),h}\), on the surviving heights we have
\[
 \sum_t w_t/X_t
   = \frac{Y_h}{X_h}\sum_t w_t R_{t,h}/A_{t,h}
   \le \frac{Y_h}{X_h} F q^r V .
\]
For finite \(l\), the middle entry satisfies
\(cY_h\ge X_h/(F\kappa K_0 v^{r+1} q^r V)\) by the identity at \(t=H\). Hence
\[
                  Z_h\ge X_h/(F\kappa K_0 v(qv)^r V).
\]
Bin \(V\) in \([2^a,2^{a+1})\) for \(a\ge0\). The conditional probabilities are at most \(3\cdot2^{-a}\), so the same slot threshold argument as in (11) now uses \(3G_h(F\kappa K_0 v(qv)^r)\), up to fixed factors outside \(G_h\). The cases \(h>j\) cost at most \(r\) heights as before. Both sums still converge. Applying (10) with this modified event to the surviving heights at or below the quantile proves (14) by the same partition. The proof uses no independence between different upper heights.

**Separate moving bounds.** One can save the power \(p>1\) if the bounds are specified separately. Suppose that \(B_N,a_N\ge1\) satisfy
\[
 \Pr\!\left\{\frac{M}{1+(L_N/l)^b}>B_N
                 \ \text{or}\ Z_*>a_N\right\}\longrightarrow0,
           \qquad B_N(1+\log a_N)=o(k_N).
\]
This too suffices. On the selected heights use the indicator of \(Z_h\le a_N\) instead of the reciprocal of \(\phi\). In (7) replace \(F_h(D)\) by \(E_{\mathcal Q_h}U_h^2{\bf1}_{X_h\le D}\), and include \(a_N\) in the argument \(D\). By (4), summing over the bins for \(V\) and the subdivisions \(r\) now costs at most a constant times \(B_N(1+\log a_N)/k_N\), including the \(h>j\) terms. This argument uses the entire sum, without requiring a uniform tail estimate.

For example, with \(l=\lfloor q^N\rfloor\) in the stopped reading, take the count to be \(O_{\rm p}(N/\log N)\). Half-density follows if \(\log_+Y_h=o_{\rm p}(\log N)\) at an independent uniform height. Indeed the middle entry in \(Z_h\) is at most \(Y_h\). Choose \(\log a_N=o(\log N)\) by a diagonal choice at a fixed quantile, then multiply \(N/\log N\) by a sufficiently slowly increasing factor for \(B_N\).

## 6. Checks and measurements

The [ordinary cut table](data/relative_lengths.csv) covers every pair of heights \(1\le h\le N\le 27\) with \(N\ge2\). Choose a uniform height and a uniform retained site independently. Here is the mean of (1), its largest individual value and the probability of exceeding two. The mean is the average of \(B_{N,h}\) over the heights.

| \(N\) | Retained sites | Mean ratio | Peak ratio | Above two |
|---:|---:|---:|---:|---:|
| 10 | 118,085 | 1.25566619 | 2.00987424 | 0.2189101% |
| 16 | 86,093,378 | 1.26664664 | 2.03705577 | 0.4166630% |
| 20 | 6,973,565,232 | 1.26992245 | 2.04597616 | 0.4952189% |
| 24 | 564,859,072,837 | 1.27216818 | 2.04858129 | 0.5504972% |
| 25 | 1,694,577,182,693 | 1.27261727 | 2.04910535 | 0.5608529% |
| 26 | 5,083,731,637,614 | 1.27303315 | 2.04926270 | 0.5707402% |
| 27 | 15,251,194,954,168 | 1.27341757 | 2.04935279 | 0.5797614% |

At the last depth exactly 2,387,354,727,140 out of 411,782,263,762,536 site-height pairs exceed two. The [ordinary match experiment](data/plain_tests.csv) uses all starts in the original sample for its global count. The omitted end for (1) has \(D_N-m\) sites. No bound for all depths follows from the observed ratios.

For a further comparison the earlier [second moments at depth 31](data/moments31.csv) give mean \(1.27470556\) at that depth, on \(1\,235\,346\,792\,498\,210\) retained sites. The comparison only uses sums of squares. They do not determine the peak or the fraction above two.

The [shifted measurements](data/relative_shifted.csv) test the version without a digit cap. For example, at \(N=24\) the retained part starts at 1 and has \(564\,859\,055\,166\) sites. Over the uniform height and retained site, the mean of \(X_h\) is \(1.16515514\), its maximum is \(1.80086717\) and the mean of \(Y_h\) is \(1.16516274\). The [uncapped match counts](stopping_counts.md) include all \(564\,859\,072\,962\) starts, with mean \(1.99959570\) and maximum 10. The [second checker](verify_shifted_cuts.py) compares shifted endpoints and computes key counts directly under both conventions.

The [enumerator](relative_lengths.cpp) generates the driver from its run equation. A key at height \(h\) stores the seed and the first \(h-1\) entering colors. Flipping the last color preserves length. At the first integration the first child has key given by the remaining bits. A double gives a second child of the same digit, with the other colors advanced through the first child. The program uses these transitions both to scan complete tiles at the top and to add their counts into lower levels. One table suffices. To get length at smaller height, add initial steps from a singleton with successive colors chosen to leave a singleton and finally the required seed. To get an outgoing color prefix, ignore higher colors.

The [checker](verify_relative_lengths.py) compares every row with the [paired counts](data/paired.csv), matches the diagonal to the [single-height table](data/lengths.csv) and checks all second moments at height parameter ten. It reconstructs cuts directly through \(N=12\) in extended mode and tests 6,551 individual shifted endpoints by trimming literal words. At every split of every tile through depth nine, it checks the joint frequencies of the upper length and lower type by transporting the colors. The two conventions give 9,636 and 9,408 distinct joint entries across the tests. The simultaneous check in §5 uses the entire vector of upper lengths for each lower type, giving 63,120 joint entries in the shifted convention and 26,324 in the ordinary one. Direct partitions of the actual prefix through depth seven give 415 and 391 thresholds for the maximum over upper heights. These are finite checks of the reductions.
