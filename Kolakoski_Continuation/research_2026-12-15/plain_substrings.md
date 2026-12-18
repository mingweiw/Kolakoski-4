# Two ordinary substrings and one prefix endpoint

18 December 2026 · Proposed proof for review

Here is a test for the classical sequence that compares **fixed numbers of digits** at each of two scales. The measurements use neither a run derivative nor an address. One additional observation locates the sample end among the values of an iterated prefix sum. A second version in §5 uses only the lengths of ordinary matches and deterministic weights.

Write \(K=1W\), \(W=221121\ldots\), \(S(t)=\sum_{i=0}^{t-1}W_i\). Set
\[
    q=3/2,\quad D_h=2\cdot3^h,\quad l_h=\lfloor q^h\rfloor,
    \quad k=\lfloor N/3\rfloor .
\]
Choose \(x\) uniformly among the first \(D_N\) starting positions in \(W\). Define three statistics.

* \(G\) counts matches of the next \(l_N\) digits from \(x\) in the full sample.
* \(J\) counts matches of the next \(l_k\) digits from \(x\) within its block of \(D_k\) starts. Blocks begin at multiples of \(D_k\).
* \(T_N\) is the smallest integer \(t\) with \(S^N(t)\ge D_N\), where superscripts mean iteration.

Both counts include the chosen start. Words may extend beyond the last allowed start. In the third test \(T_N\) can be found without reading beyond the sample. Start with \(D_N\) and apply the map \(u\mapsto\min\{v:S(v)\ge u\}\) exactly \(N\) times.

**Theorem 1.** Suppose
\[
     \boxed{\quad T_N=O(2^N),\qquad G\text{ is tight}.\quad}        \tag{1}
\]
Then the ordinary frequency of twos tends to one half. If also \(J\) is tight, the **whole distribution** of words of length \(w(n)=n^{o(1)}\) at uniform starts in the first \(n\) digits converges in total variation to the canonical distribution at that length. Both conclusions hold for \(W\) and \(K\).

Tight means \(\lim_{A\to\infty}\limsup_N\Pr(G>A)=0\), with the analogous definition for \(J\). Bounded means suffice. For all fixed frequencies it is enough to add just \(\log J=o_{\rm p}(N)\) to (1). No limiting assumption in this test is established for the classical row. In particular the endpoint bound asks for control over an increasing number of iterations. An error estimate for a single application of \(S\) cannot be substituted directly.

## 1. Ordinary slots

Use the ordinary run integration, in which a digit \(a\) produces \(a\) copies of its current color and successive input digits alternate colors. The depth-\(h\) tiles are the intervals \([S^h(i),S^h(i+1))\). A type specifies the original digit followed by the \(h\) entering colors. A slot includes the offset inside its output. Under the uniform law \(Q_h\) on all \(D_h\) slots the marked digit is fair and the \(h\) choices going up are independent uniform trits. These choices are an only child of 1 or the first or second child of 2. A marked child determines the entering color at the parent. To move back past an earlier child one inverts the permutation of the remaining colors obtained by passing its word. Thus there are exactly three lifts of each slot and the laws project consistently. Equivalently the type law has density \(X_h=L_h/q^h\) relative to independent fair bits, where \(L_h\) is its full length.

Say that the sample at depth \(H=H_N\to\infty\) satisfies **absolute continuity in the limit** if
\[
 Q_H(E_N)\to0\quad\Longrightarrow\quad
          \Pr(\mathrm{slot}_H(x)\in E_N)\to0 .                    \tag{2}
\]
This descends to any smaller depths. It holds uniformly over such depths in the sense that the same implication applies to any sequence of choices. For complete tiles it is unchanged if the sampling rule inside a type is replaced on both sides by the same random experiment. This follows by first conditioning on the type and then truncating the conditional probability at a small constant.

For (1) use \(H=N\). At depth \(N+j\) the number of intersected tiles is at most \((3/4)^j T_N+O(1)\). Indeed \(W\) has no three successive ones, so \(S(t)\ge(4t-2)/3\). Taking the ceiling inverse repeatedly gives the estimate. Discard the last \(l_N\) offsets of every tile, or the entire tile if shorter. Their sample fraction is \(O((3/4)^j)+O(2^{-N})\). Every remaining slot determines the next \(l_N\) digits. Lifting any event \(E\) from \(N\) to \(N+j\) and counting the remaining occurrences with \(G\le A\) gives
\[
 \Pr(\mathrm{slot}_N(x)\in E)
     \le \Pr(G>A)+O((3/4)^j+2^{-N})+A3^jQ_N(E).
\]
First fix \(A,j\), take the upper limit for events of vanishing uniform mass, then increase both constants. This proves (2).

## 2. Why the abstract lengths are controlled

An empirical observation excludes escape of the length weights. Among all \(N\)-tiles with \(X_N>U\), subdivide each into at most \(2^c\) tiles of depth \(N-c\), for a fixed positive integer \(c\). Except on the last \(l_N\) sites of those smaller tiles, each string of interest is determined by a slot of depth \(N-c\). All such strings together can therefore account for at most \(A D_{N-c}\) sites with \(G\le A\). In a complete large tile the exceptional fraction is at most \(2^c/U\). One partial tile costs at most \(2^N/D_N\). Hence
\[
 \Pr(X_N>U)\le\Pr(G>A)+A3^{-c}+2^c/U+2^N/D_N.                   \tag{3}
\]
Thus \(X_N\) is tight under sample sites. By (2) there is a fixed finite \(U\) with \(\liminf_N Q_N(X_N\le U)>0\). Otherwise take a subsequence on which the uniform probabilities tend to zero for a cutoff having sample mass at least one half.

Under fair bits \(P\), \(X_h\) is a nonnegative mean-one martingale with its final orientation hidden. The preceding conclusion gives
\[
           \liminf_h E_P\min(1,X_h)>0 .
\]
By the [length equivalences](regularity.md), \(X_h\) is uniformly integrable under \(P\) and is tight under \(Q_h\). Also for the absolute digit imbalance \(U_h\) of a tile divided by its length,
\(\sum_h E_{Q_h} U_h^2<\infty\). Hence \(U_N\to0\) in sample probability by (2), and its sample mean tends to zero. For any prefix of at most \(D_N\) starts, bound the absolute digit discrepancy by summing over the complete \(N\)-tiles and adding at most \(2^N\) for the last tile. This proves the first assertion by taking \(D_N/3\le n\le D_N\).

## 3. A local comparison for growing words

We give the remaining argument in a form usable with other global observations. Suppose (2) holds for some \(H\le N\) tending to infinity, and \(X_i\) is tight under \(Q_i\) for all \(i\). Take \(k=\lfloor H/3\rfloor\) in the local experiment. For any integers \(m=m_N\ge0\) with \(m=o(H)\) require
\[
                     (m+1)\log J=o_{\rm p}(H).                     \tag{4}
\]
We claim convergence in total variation at every word length \(w=o(q^m)\), uniformly for \(D_N/3\le n\le D_N\). In particular for tight \(J\) choose \(m=o(H)\) large enough to cover any \(\log(w+1)=o(H)\). For fixed word lengths and \(\log J=o_{\rm p}(H)\), take \(m\to\infty\) sufficiently slowly.

Fix \(0<\eta<1/4\). Put \(s=0,\ldots,S_*=\lfloor k/4\rfloor\), \(a=H-s\), and choose \(b=k+j\) where \(j\ge1\) is fixed for now. We use complete tiles \(T\) of depth \(a\). They omit at most \(2^H\) sites in any prefix. The sample mass of those with \(|T|<D_k\) vanishes uniformly by (2), since
\[
        Q_a(|T|<D_k)\le D_k/q^a\to0 .
\]
Here \(3^{1/3}<q^{11/12}\). Omit also sites with fewer than \(l_k\) remaining digits in their depth-\(b\) tile. Their uniform probability is at most \(q^{-j}\). By (2) their limiting sample cost can be made arbitrarily small by increasing \(j\). In this use of (2), small positive probabilities are handled by taking a diagonal sequence if the assertion fails.

Consider a depth-\(b\) type \(v\) occurring \(c_v\) times inside \(T\), with \(|T|\ge D_k\). At each retained offset all its copies produce the same \(l_k\) digits. They meet at most \(2+|T|/D_k\) blocks. Thus the fraction of those copies with \(J\le A\) is at most \(3A|T|/(D_k c_v)\). Write
\[
                       r_T(v)=D_b c_v/|T|.
\]
Excluding \(r_T(v)>R\) at retained good sites costs at most \(3^{j+1}A/R\) in the full sample. By (4) choose \(A\to\infty\) with \(\Pr(J>A)\to0\) and \((m+1)\log A=o(H)\). Take \(R=A^2\). We may also exclude \(X_b>U\) for a sufficiently large constant \(U\) at arbitrarily small sample cost by (2).

Here are the conditional estimates used to conclude. We spell out the change of convention from the [fixed-height proof](fixed_letters.md), §§2–4. That proof uses the shifted integration in order to read a stopped string from a slot. In this application the count comparisons have already been made on ordinary tiles. All subsequent estimates use the following properties of ordinary integration.

1. The last orientation complements the entire output, and does not change its length. For a fixed earlier history and position the final \(m+1\) bits are in bijection with the depth-\(m\) type at that position. The orientation specifies the digit there. Invert the effect of the preceding word on each subsequent entering color in order.
2. The grouping by earlier history and position refines as ancestors are added. From the longer history, the child boundaries before the last \(m\) integrations are known even without the final orientation. They give the shorter history and relative position. Complementing the final output preserves the outcomes of the tests.
3. Under the uniform slot law the trits are independent. For the number \(t\) of letters of \(T\) before its last \(b\) integrations and \(Z=|T|/(tq^b)\), one has \(E_{Q_a}(1/Z)=1\) by first summing over offsets and then averaging \(t\) under fair bits.

Use \(d=m+1\). Choose a constant \(V\ge1\) with \(Q_m(X_m>V)\le\eta/2\) for all \(m\). Take the resolutions \(b,b-d,\ldots\) down to \(b-S_*\), keeping only terms at least \(b-S_*\), all at least \(m\) eventually. At resolution \(i\), undo \(i\) steps and use the distribution of the \(i+1\) type bits among those letters. Let \(p\) be the conditional probabilities of the final \(d\) bits given the initial ones, and \(f\) the fair probabilities. Failure means \(p/f>1+\eta\) on the chosen block or
\(1-\sum\sqrt{pf}>\eta^2/(32V)\).

By (4) of the fixed-height proof, within any \(T\) the depth-\(m\) slot distance to uniform is at most \(3\eta\) plus the site fraction failing at **all** these resolutions. Now follow the single letter selected before the last \(b\) steps. Count its failures \(C\) at \(i=b,b-d,\ldots\ge m\) in the corresponding earlier tiles, each with \(b-i\) integrations undone. By (5) there and property 3, the uniform depth-\(a\) slot probability of
\[
         r_T(v)\le R,\quad X_b\le U,\quad C>L
\]
is at most \(U\sqrt R\exp(-\eta^2 L/(256V))\). Choose \(L\) a sufficiently large constant multiple of \(\log A\). This tends to zero under the uniform law, so also under the sample law by (2).

For the residual event of failing all resolutions with \(C\le L\), use a common string of \(H\) uniform trits, its suffix of length \(H-s\) at \(s\). On each residue class modulo \(d\) every later occurrence is counted amongst the first occurrence's failures at the earlier tiles, at \(i=b-(s_{\rm later}-s_{\rm first})\). This includes the first occurrence itself. The mean over \(s\) of the uniform probabilities is at most
\[
                        dL/(S_*+1)=o(1).
\]
The sample mean of the event probabilities therefore tends to zero as well. For instance, discard the indices \(s\) with uniform probability larger than the square root of its mean and apply (2) uniformly on the others. These events concern the abstract slot alone.

Average the complete-tile estimates over \(s\), bounding exceptional fractions by counts in the whole sample. For any prefix up to \(D_N\) starts this gives absolute count error at most \((3\eta+o(1))D_N\) plus the arbitrarily small costs chosen via \(j,U\), uniformly over events of depth-\(m\) slots. Decrease these costs and \(\eta\) to zero. A uniform slot determines \(w\) digits except on a set of mass at most \((w-1)/q^m\), by counting the last offsets in each tile. This proves the claim. Restricting to words fully contained in the prefix changes the law by \(o(1)\). Adding the initial 1 changes it by at most \(1/n\).

## 4. The endpoint and the substring length can be traded

The same proof works with \(H\le N\), \(H\to\infty\), and a global substring length \(1\le l\le Cq^H\). Write \(T_{N,H}=\min\{t:S^H(t)\ge D_N\}\). Replace (1) by
\[
    lT_{N,H}=O(D_N),\qquad
    \frac{D_H}{D_N}\#\{0\le y<D_N:W[y:y+l)=W[x:x+l)\}
                       \quad\text{tight}.                         \tag{5}
\]
Use the local height in §3. The discarded fraction in §1 is still \(O((3/4)^j)+o(1)\) and the count bound after lifting is unchanged. In (3) replace \(2^c/U\) by \(C2^c/U\) and \(2^N\) by \(2^H\). The positive overlap along unbounded heights \(H\) suffices by monotonicity of \(E_P\min(1,X_h)\).

In particular one can prescribe the single length
\[
           l=\min\big(\lfloor q^H\rfloor,\lceil D_N/T_{N,H}\rceil\big).
\]
This gives \(lT_{N,H}\le D_N+T_{N,H}\le2D_N\). At \(H=N\) **tightness of this one ordinary match count suffices for half-density**. The test uses only one substring length per prefix, chosen from the prefix sums before comparing any words.

## 5. Replacing the endpoint by a histogram

There is another way to get (2). Set \(\gamma=\log3/\log q\) and let \(P(l)\) count all smooth words of length \(l\). Here \(P(l)\) is a count, distinct from the fair probability law. Compute the [forward length score](length_matches.md)
\[
  C_N(w)=D_N^{-2}\sum_{x\ne y} w(l(x,y)),\qquad
  w(l)=P(l)\left(\frac{P(l)}{l^\gamma}\right)^\epsilon,\quad
  w(0)=0,                                                         \tag{6}
\]
where \(l(x,y)\) is the ordinary common prefix length stopped at the sample end or at \(\lfloor q^N\rfloor\). Fix any \(\epsilon>0\).

**Theorem 2.** Suppose \(C_N(w)=O(N)\). For \(b=\lfloor N/4\rfloor\), \(H=\lfloor b/128\rfloor\) and \(k=\lfloor H/3\rfloor\), the local condition (4) alone now suffices for the conclusion of §3. In particular tight local counts with this choice of \(k\) give all lengths \(n^{o(1)}\). This version uses much shorter local blocks. The measurement in (6) needs no calibration of the classical prefix. If \(P(l)=O(l^\gamma)\) is already assumed, one can use \(w(l)=l^\gamma\) in (6).

First (6) forces \(P(l)=O(l^\gamma)\). Indeed \(P(l)/l^\gamma\) is comparable to the nondecreasing potential of [the length score](length_matches.md). If unbounded it tends to infinity. Restrict to dyadic lengths between \(2^{\lfloor N/8\rfloor}\) and \(2^b\). At each such length \(l\) the off-diagonal sum of counts of equal words is at least
\[
               (D_N-l+1)^2/P(l)-D_N\ \ge\ cD_N^2/P(l)
\]
for large \(N\), since \(P(2^b)=O(2^{5b})=o(D_N)\) by the length bound there. Multiply by \(w(l)\) and sum. Each pair is charged at most a fixed multiple of its contribution to (6) by the geometric growth of the comparable potential weight. This contradicts the linear upper bound if the ratio tends to infinity.

Apply [the lower-tail equivalences](weak_tails.md). For the fixed seed 2 there is a \(p>\gamma-1\) for which the normalized lengths have uniformly bounded inverse \(p\)-moment under fair colors. In particular \(X_i\) is tight under \(Q_i\) by the length equivalences. At a uniform slot one has
\[
      \sup_h E_{Q_h}[\mathbf1_{\text{seed 2}} X_h^{-1-p}]<\infty,   \tag{7}
\]
since the site law includes one length factor. Keeping the seed restriction matters here.

Retain the complete depth-\(b\) tiles and use the sample denominator \(D_N\) even for these retained sites alone. Let \(r_h\) be their density on slots relative to \(Q_h\). Call a split balanced if it has two children each containing at least \(1/1000\) of its length. This event \(E_h\) requires seed 2. Sections 2–3 of the length score give
\[
 \begin{split}
 &\text{all but }o(D_N)\text{ sites have at least }H
                 \text{ balanced ancestors in }[H,b],\\
 &\sum_{h=H}^b E_{Q_h}[\mathbf1_{E_h} r_h^2 X_h^\gamma]=O(N).       \tag{8}
 \end{split}
\]
For the second formula, if an oriented type of length \(L\) occurs \(c\) times then each of its slots has \(r_h=D_h c/D_N\). Its summand including all offsets is \(2Lc^2 L^\gamma/D_N^2\), precisely twice the charge for the power weight. This weight is now comparable to (6).

Let \(t=(1+p)/(1+p+\gamma)>1/2\). Hölder with (7) and (8), first on each level and then across the levels, gives
\[
          \sum_{h=H}^b E_{Q_h}[\mathbf1_{E_h} r_h^{2t}]=O(N).
\]
For any event \(F\) on depth-\(H\) slots, lift it to \(F_h\) at each of these depths. Every lift has mass \(Q_H(F)\). Count each retained site with sufficiently many balanced visits at least \(H\) times and apply Hölder once more. This gives
\[
 \Pr(\mathrm{slot}_H(x)\in F)
   \le o(1)+\frac1H\sum_{h=H}^b E_{Q_h}
       [\mathbf1_{E_h}\mathbf1_{F_h} r_h]
   \le o(1)+O\big(Q_H(F)^{1-1/(2t)}\big).                          \tag{9}
\]
This is (2). It proves Theorem 2 by §3. The small positive exponent in (9) comes from the improved inverse moment above the critical order. A bound exactly at that order would not give it by this argument.

## 6. Finite measurements

The [paired tests](data/plain_tests.csv) use \(H=N,\ k=\lfloor N/3\rfloor\). The ceiling in §4 leaves the unadjusted length \(l_N\) unchanged at all the reported sizes. The means are weighted by sites, including the start itself.

| \(N\) | \(T_N\) | \(l_N\) | \(l_k\) | Mean \(G\) | Mean \(J\) | Peak \(G\) | Peak \(J\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 20 | 2,097,274 | 3,325 | 11 | 47.387347 | 25.434110 | 122 | 38 |
| 21 | 4,194,500 | 4,987 | 17 | 47.429285 | 29.572749 | 127 | 72 |
| 22 | 8,388,967 | 7,481 | 17 | 47.452604 | 29.572685 | 128 | 72 |
| 23 | 16,777,857 | 11,222 | 17 | 47.468328 | 29.572692 | 124 | 72 |
| 24 | 33,555,452 | 16,834 | 25 | 47.474018 | 36.104892 | 125 | 85 |
| 25 | 67,110,555 | 25,251 | 25 | 47.482206 | 36.104917 | 133 | 85 |
| 26 | 134,220,177 | 37,876 | 25 | 47.489069 | 36.104897 | 133 | 85 |
| 27 | 268,438,321 | 56,815 | 38 | 47.490050 | 38.925099 | 133 | 120 |

The last row compares 15,251,194,969,974 starting positions in 387,420,489 blocks. The [sample endpoint](data/global.csv) is the number of complete ordinary tiles plus one if the tail has positive length. The [global count](data/capped_words.csv) is taken from scale one. Through this range the earlier stopping rule never intervenes, as checked from the zero count reaching its singleton threshold.

For the [local histograms](data/plain_blocks.csv) the [program](plain_blocks.cpp) uses shifted tiles purely to compress the finite calculation. It generates the [guarded words](single_count.md) and verifies they reach the requested length at every offset. Associate to each ordinary word the multiset of all tile types supplying it, repeated once per contributing offset. Words with equal multisets have the same number of occurrences in the complete tiles of any block. Evaluate that sum once per group and add its contribution with the number of words in the group. Finally correct the individual word counts for both partial tiles, combining the two corrections before updating the histogram if a word occurs at both ends. The [checker](verify_plain_blocks.py) compares byte strings directly for small samples, inverts the literal prefix sums at small depths, and checks the groups and the two resulting tables. Running the [conditional tests](verify_marked_letter.py) with `--ordinary` checks the change of integration convention in §3. The finite calculations give no uniform bound on the counts.
