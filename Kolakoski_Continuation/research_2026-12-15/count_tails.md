# A test using only the distribution of parity counts

17 December 2026 · Proposed proof for review

In \(W=221121\ldots\), sample the first \(n=2^N\) starting positions. Write \(S(i)\) for the sum of the first \(i\) letters. Select **one** sampling rule for the whole test.

* Retain every position.
* Retain just the ones.
* Retain just the twos.

Group the retained positions by their \(H=H_N\) parities \(i,S(i),\ldots,S^{H-1}(i)\) modulo two. Keep only a histogram of the \(2^H\) class counts, including zeros. In particular the labels of the lists can be thrown away. Let \(X\) have this histogram as its probability law. The randomness is just a uniform list. Put \(\mu=EX\), \(g=X/\mu\). For one-digit sampling this divides by the actual number retained per list. It never compares the proportions of the two digits.

## 1. Three conclusions

**Theorem 1.** If \(H_N\to\infty\) and for each \(\eta>0\)
\[
                       \Pr\{g<1-\eta\}\ \longrightarrow\ 0,          \tag{1}
\]
then all ordinary word frequencies are canonical. Conversely if the frequencies are canonical some choice of \(H_N\to\infty\) passes (1). Only the lower side of the histogram is used.

To quantify this, take \(H_N/N\to\alpha\in(0,1]\). Write \(q=3/2\), \(\chi=\log q+J\) for the [canonical physical growth rate](fair_speed.md), \(J\ge0\), and \(\beta\) for the [ordinary word threshold](sharp_windows.md). Thus every strictly smaller positive power of the prefix length is allowed as word length in convergence in total variation.

**Theorem 2.** Suppose some \(\sigma>0\) works in the following estimate, for every fixed \(0<\eta<1\).
\[
         E\big(|g-1|-\eta\big)_+\ \le\ n^{-\sigma+o(1)}.             \tag{2}
\]
Then \(S^j(t)\sim q^j t\) uniformly for \(0\le j\le C\log t\) at **all** integer \(t\), for every fixed \(C\), and
\[
        \boxed{\displaystyle
             \beta\ \ge\
             \frac{\chi}{\log q+\max\{\log2/\alpha,\ J/\sigma\}}.}  \tag{3}
\]
In particular \(\alpha=1\) and \(\sigma\ge J/\log2\) would give the optimal exponent \(\chi/\log3\). The finite [growth bound](growth.md) gives \(J/\log2\le\log_2(1.500015600271525/q)<0.000016\). This observation requires no lower bound on \(J\).

**Theorem 3.** If the displayed calibration of \(S^j\) is already available, one can replace (2) by just
\[
             \Pr\{g<1-\eta\}\ \le\ n^{-\sigma+o(1)}                 \tag{4}
\]
for all fixed \(0<\eta<1\). In fact to deduce calibration separately it suffices that **some** sampling rule, possibly a different one, gives uniformly \(g=1+o(1)\) at a height \(\lfloor bN\rfloor\) for some fixed \(0<b<1\). In (4) with \(J=0\), an arbitrarily small positive \(\sigma\) suffices for the bound \(\chi/(\log q+\log2/\alpha)\).

These are sufficient conditions for the numerical exponents, not estimates proved for the classical sequence. In §6 we translate them to a comparison with the [observed count laws](forecast.md).

## 2. Projection and the digit

At a shorter list length \(m\le H\), the ratio \(g_m\) equals the average of \(g\) over the longer lists starting with the given one. Thus (2) holds at every shorter length, by convexity. Under (4) we have instead
\[
 \Pr(g_m<1-\eta)\le (2/\eta)\,E(1-\eta/2-g_m)_+
     \le (2/\eta)\Pr(g<1-\eta/2).                                  \tag{5}
\]
The probability bounds are uniform in \(m\) and we allow the term \(o(1)\) in the exponent to depend on \(\eta\).

Under (1), \(Eg=1\) implies \(E|g-1|=2E(1-g)_+\to0\). The same holds for every fixed shorter list. The [parity theorem at powers of two](plain_clocks.md) gives all ordinary canonical word frequencies for any of the three choices. In particular the fraction retained in the one-digit tests is \(1/2+o(1)\) and
\[
                        S^j(t)\sim q^j t                            \tag{6}
\]
for every fixed \(j\), through all \(t\). Conversely, by that theorem each fixed list length gives convergence to uniform if all frequencies are canonical. A diagonal choice proves the converse of Theorem 1.

In the rest of the proof write
\[
  p_m(t;a,v)=\frac{2^{m+1}}{t}\#\{i<t: W_i=a,\ \theta_m(i)=v\}
\]
for the density relative to the fair law on digit \(a\) and color list \(v\). Encode even as color 2 and odd as color 1. Let \(T_c\) advance a list on reading \(c\). At any complete output cut the run identity reads
\[
 p_m(S(t);c,v)=\frac{qt}{S(t)}
 \frac{p_{m+1}(t;1,cv)+p_{m+1}(t;2,cv)+
            p_{m+1}(t;2,cT_c^{-1}v)}{3}.                           \tag{7}
\]
Each term uses the unadvanced list for the first site of the run or the advanced list for its second site. The change of variable in the third term is a permutation for each \(c\).

## 3. Passing lower estimates to every prefix

Fix \(0<a<\alpha\). Under (4) we claim that at every \(t\), uniformly for \(0\le m\le a\log_2 t\), and every fixed \(0<\eta<1\),
\[
              P_m\{p_m(t)<1-\eta\}\le t^{-\sigma+o(1)},             \tag{8}
\]
where \(P_m\) is fair on the \(2^{m+1}\) keys. Here and below uniformity in \(t\) means a limit through all integers. This step uses (6) only for fixed \(j\).

Prove successively that the lower bound \(1-r\) holds up to arbitrarily small fixed tolerances outside sets of probability \(t^{-\sigma+o(1)}\). Start with \(r=1\), by nonnegativity. Require the assertion for every \(a<\alpha\), so we can use a slightly larger \(a\) before any bounded change of \(m\) or bounded factor in \(t\).

At a dyadic \(n\), the all-position test controls the sum of the first two entries in (7) from below by 2 up to any fixed tolerance, by (5). The third is at least \(1-r\) with the same convention. For a one-digit test each appearance of the measured digit is at least 1 up to the tolerance, by (5) and the retained proportion. At most two terms then need the old bound \(1-r\). The union of the bad sets still has probability \(n^{-\sigma+o(1)}\), since each of the three maps in (7) sends uniform keys to uniform lists with a specified digit. Thus at \(S(n)\) we have improved \(r\) to \(r/3\) or \(2r/3\), respectively, using (6). Further applications of (7) preserve the improved bound through any fixed number of steps. There are only a bounded number of preimages to test and the loss in the tolerance can be made arbitrarily small.

To return to a given large \(t\), choose \(n=2^N\) and \(1\le j\le C_\delta\) so that \(q^j n\) is between \((1-2\delta)t\) and \((1-\delta)t\) for small fixed \(\delta>0\). This uses a finite net from the irrational rotation \(\log_2 q\). By (6) the true endpoint \(S^j(n)\) lies between \((1-3\delta)t\) and \(t\) for all sufficiently large \(t\). Each unnormalized count increases with the endpoint. Hence the improved bound transfers to \(t\) with an arbitrarily small additional tolerance, by choosing \(\delta\) first. The input and target lengths differ only by bounded factors. Finitely many iterations, depending on \(\eta\), prove (8).

## 4. Calibrating the lengths without a rate on small errors

We prove the last assertion of Theorem 3 about a separate calibration test. Suppose \(g=1+o(1)\) **uniformly** on lists at \(\lfloor bN\rfloor\). This projects uniformly to every smaller height. Theorem 1 gives (6).

At dyadic lengths and any of these heights the densities \(p_m\) are uniformly bounded above. For the all-position test this follows by taking the sum over the two digits. In the one-digit test let \(a\) be the retained digit, \(c=3-a\). Every \(c\) except possibly in the first two positions follows \(a\) or \(ac\), since there are no triples. Hence
\[
 p_m(n;c,v)\le p_m(n;a,T_a^{-1}v)+p_m(n;a,T_a^{-1}T_c^{-1}v)
                          +2^{m+2}/n.
\]
The last term tends to zero since \(b<1\). At any intermediate length use the next dyadic endpoint for an upper bound, costing a factor at most two.

We now have \(|p_m(t)-1|\le R\) for some constant \(R\), at all sufficiently large \(t\) and all \(m\le a\log_2t\) for any \(0<a<b\). Apply exactly the argument of §3 with no exceptional sets and with **both sides** of the interval. In (7) the measured sum differs from 2 by \(o(1)\), or the measured digit entries differ from 1 by \(o(1)\). Thus \(R\) improves to at most \(2R/3\) up to any fixed tolerance. For upper bounds use the analogous grid point just above \(t\). Repeating a fixed number of times for each tolerance proves
\[
                \max_{m\le a\log_2t}\|p_m(t)-1\|_\infty\to0 .
\]
The physical length ratio \(S^m(t)/(tq^m)\) is the average of \(p_m(t)\) under \(Q_m=(L_m/q^m)P_m\), where \(L_m\) is the tile length. This proves the ratio tends to one uniformly in the stated range. Concatenate a bounded number of such ranges to reach \(C\log t\), since each iterated argument is at least \(t\).

Finally (2) supplies this uniform calibration test. Choose \(0<b<\min(\sigma,\alpha)\). At \(m=\lfloor bN\rfloor\), any single cell with \(|g_m-1|>2\eta\) would contribute at least \(\eta\,2^{-m}\) to the projected left side of (2), impossible for large \(N\). Thus Theorem 2 reduces to Theorem 3.

## 5. From lists to physical windows

Fix \(0<d<\min\{\alpha/\log2,\sigma/J\}\), with the second constraint omitted if \(J=0\). Take \(m=\lfloor d\log t\rfloor\). On the set where \(L_m/q^m\le e^{(J+\epsilon)m}\), (8) makes the \(Q_m\)-probability of the lower exceptions \(o(1)\) for small enough \(\epsilon>0\). The complementary length set has \(Q_m\)-probability \(o(1)\) by the physical growth law. Taking each tolerance in turn gives
\[
 E_{Q_m}(1-p_m(t))_+\to0,\qquad
 E_{Q_m}p_m(t)=S^m(t)/(tq^m)\to1.
\]
Together they give \(E_{Q_m}|p_m(t)-1|\to0\). Both the empirical law in \(S^m(t)\) sites and the canonical law distribute the sites of any given tile type uniformly over its offsets. Normalizing by the displayed mean therefore gives convergence in total variation for the full address at that endpoint.

This covers all physical lengths. Given a target \(s\), take \(m=\lfloor d\log s/(1+d\log q)\rfloor\) and \(t=\lfloor s/q^m\rfloor\). Then \(m=d\log t+O(1)\), which is within the margins of the preceding argument, and \(S^m(t)\sim s\). Moving to \(s\) costs \(o(1)\). The [window theorem](sharp_windows.md) gives \(\beta\ge\chi d/(1+d\log q)\). Increasing \(d\) to its endpoint proves (3).

## 6. A quantitative version of the Poisson comparison

Total variation alone usually gives no bound for the expectation of an unbounded function. Here the normalized mean is known exactly. If the count law is at distance \(\epsilon_N\) from a Poisson law of the **same mean** \(\mu\), then
\[
       E(|g-1|-\eta)_+\le 2\epsilon_N+2e^{-c_\eta\mu},
       \qquad 0<\eta<1,                                             \tag{9}
\]
where \(c_\eta>0\) depends only on \(\eta\). Indeed the expectation on the left equals
\[
       E(1-\eta-g)_++1-E\min(g,1+\eta).
\]
The two bounded functions have oscillations \(1-\eta\) and \(1+\eta\). For the Poisson variable \(Z\) divided by \(\mu\), exponential Markov bounds give the lower tail with exponent \((1-\eta)\log(1-\eta)+\eta\). For the upper excess write \(r=\log(1+\eta)<1\), \(a=(1+\eta)\mu\). Then \((Z-a)_+\le Z e^{r(Z-a-1)}\). Indeed if \(0<Z-a<1\), use \(Z\ge1\) and \(\log(Z-a)\le Z-a-1\). For \(Z-a\ge1\) the exponential is at least one. The identity \(E[Z e^{r(Z-1)}]=\mu E e^{rZ}\) now gives the exponent \((1+\eta)\log(1+\eta)-\eta\). Take the smaller exponent for \(c_\eta\).

Consequently if \(\mu/N\to\infty\), a bound \(\epsilon_N\le n^{-\sigma+o(1)}\) would suffice for Theorem 2. With all positions retained, \(H_N=N-\lceil2\log_2 N\rceil\) is one choice giving \(\alpha=1\). There is no need to verify a specific reference law if the two truncated averages themselves can be bounded. At fixed \(N-H\), even perfect Poisson agreement would still allow a positive lower tail. The small distances at fixed means in the numerical experiment do not establish these hypotheses.

## 7. The finite lower tail

The [tail table](data/count_tails.csv) takes \(1/\eta=2,4,8,16\) and the three choices of digit, coded 0 for all positions, 1 or 2 for a single digit. Divide the two columns `low` and `high` by the number of classes to get the probabilities of lying strictly outside the interval on either side. Each excess column divided by the final denominator is the average amount by which the ratio lies outside on that side. Their sum gives (2).

At \(N=29,\ h=20\), all \(1\,048\,576\) lists have counts between 407 and 628. The mean is 512. At \(h=21\) the mean falls to 256 and 26 lists have fewer than 192 occurrences. The largest height tested with every count within a quarter of its mean is 20 for all positions and 19 for either single digit at this prefix. In each case the next height fails. Failure persists at every greater height by projection, since averaging numbers in the target interval preserves the interval.

At \(N=33,\ h=24\) the minimum and maximum of the 16,777,216 counts are 390 and 644. A single list exceeds 640, and none fall below 384. At height 23 all counts lie in \([868,1205]\) and at height 25 there are 395 below 192. The largest passing height for all positions is therefore 23 for the two-sided quarter test and 24 for the lower test.

At \(N=32,\ h=23\), **one** of the \(8\,388\,608\) lists prevents the upper quarter test from holding. It has count 643 against a threshold of 640. The smallest count is 391, above the lower threshold 384. At \(h=22\), the counts lie in \([869,1191]\) around the mean 1,024. Thus the largest two-sided height here is 22. If only the lower tail is checked it is 23, since 203 lists at height 24 fall below 192.

The [exact checks](verify_count_tails.py) also verify monotonicity of both truncated excesses under each projection. Nothing in the finite cutoff at a fixed tolerance bounds its asymptotic growth.

## 8. Locating the count of 643

Writing the parity of \(i\) first, the list is
\[
                    00001100101011100001100 .
\]
Its integer label, with the first coordinate at bit zero, is 1,602,864. Of its 643 visits, 332 begin on a 1 and 311 on a 2. The first visit is at 675,054 and the last at 4,289,072,608. These positions are in \(W\), starting at zero. Add one to locate the digit in \(K=1W\). All iterates of \(S\) in the test refer to \(W\).

The [complete list](data/parity_643.csv) includes the gaps since the preceding visit. The smallest is 654 between 2,898,516,708 and 2,898,517,362. The largest is 35,415,130 ending at 2,369,456,124. For comparison, the list of smallest total count has label 3,890,511. Its 391 visits split into 200 on a 1 and 191 on a 2.

| Observation at height 23 | Least count | Label | Greatest count | Label |
|---|---:|---:|---:|---:|
| All positions | 391 | 3,890,511 | 643 | 1,602,864 |
| Ones | 176 | 7,024,649 | 349 | 4,402,344 |
| Twos | 175 | 7,060,846 and 7,971,765 | 346 | 7,728,971 |

A [separate traversal](parity_extrema.cpp) scans the entire prefix for the labels attaining both endpoints in all three experiments. It projects the top lists onto shorter ones, retaining ties. On the second pass it saves the positions of each chosen label. Each of the 32 pieces starts with an indexed value and the algorithm checks every join along with the initial value. Thus even if the proposed initial lists were wrong, the boundary conditions would detect that. The [summary](data/parity_summary.csv) and [positions](data/parity_extrema.csv) include heights 22 through 24 and a smaller test at \(2^{17}\) starts, with 14,711 position records across 38 lists. The [verifier](verify_parity_extrema.py) checks all the endpoint multiplicities against the independent histogram. It also has options to replay individual positions and the 23 successive sums for each of the 643 visits.

## 9. Locating the count of 644

At \(2^{33}\) starts, the unique exception to the same upper test at height 24 has label 6,744,462. Its 24 parities in order from \(i\) through \(S^{23}(i)\) are
\[
                     011100011001011101100110 .
\]
Dropping the last bit gives label 6,744,462 at height 23, since that bit was zero. The earlier exception at \(2^{32}\) had a different label. This new one has 311 visits in the first half and 333 in the second half, so the excess of four over the cutoff 640 combines a deficit of nine and a surplus of thirteen relative to 320. The first half has 145 ones and 166 twos among the visits. The second half has 173 ones and 160 twos.

The [644 positions](data/parity_644.csv) start at 14,879,460 and end at 8,571,428,544. The shortest gap is 95,750 from 3,734,209,416 to 3,734,305,166. The longest is 75,922,032 from 7,395,742,006 to 7,471,664,038.

| Observation at height 24 | Least count | Label | Greatest count | Label |
|---|---:|---:|---:|---:|
| All positions | 390 | 4,426,699 | 644 | 6,744,462 |
| Ones | 174 | 9,509,124 | 352 | 895,167 |
| Twos | 175 | 13,176,454 | 346 | 315,950 |

The new [extrema](data/parity_summary33.csv) cover heights 23, 24 and 25, including ties. There are 11,050 [recorded visits](data/parity_extrema33.csv) in 19 lists. The endpoint multiplicities match the independent histograms at all three heights. An additional [index](word_index.md) pass checked the depth-24 images and the starting digits at all 644 peak visits. Each list specifies the entire parity vector, with no restriction on the starting digit when collecting visits.
