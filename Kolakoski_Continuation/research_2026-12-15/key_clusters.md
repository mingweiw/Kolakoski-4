# How many equal words fit in a short interval?

17 December 2026 · Proposed proof with finite inputs

Let \(r\ge4\) equal words of length \(n\ge74\,438\) occur in a smooth row. Measure the span \(p\) from the first start to the last and write
\[
       r-1=2m+\epsilon,\quad \epsilon\in\{0,1\},\qquad
       \rho=19486/19487 .
\]
**Theorem.** Under the finite checks below,
\[
  \boxed{\quad p>(228.18665\,m+2.37385\,\epsilon-1.08212)n^\rho .\quad}        \tag{1}
\]
This holds in particular in the classical words \(W\) and \(K\). For four copies the coefficient is 229.47838. Through length \(10^{1163}\), starting at length 74,438, no four copies can begin within a span of \(200n\).

For any fixed word of length \(n\ge74\,438\), the upper density of its starting sites, uniformly over translated intervals in smooth rows, is at most
\[
                       \frac{1}{114.093325\, n^\rho}.
\]
Indeed (1) bounds the number of starts in every interval, and \(m/r\to1/2\). No hypothesis of stationarity is needed here. With stationarity the same upper bound applies to the probability of the word.

We prove a spacing result at a fixed height first. A **key** at height 24 consists of the digit at a site and the list of entering colors at that site for the next 24 integrations. The colors at other sites are determined by reading the intervening digits through the run decoders. A common key can have several returns in one row.

## 1. A finite calculation with four sites

Write \(B=1538\). Three occurrences of a key will be called close when the distance from the first to the third is less than \(B\). That distance is even, so the [complete triple list](triple_extension.md) covers every such event. At each of its 40,480 entries let the three positions be \(0,f,d\), including both endpoints of the driver \(v\) of length \(d+1\).

Extend \(v\) through site 3,076 in every smooth way. At **every** site \(e>d\) up to this limit test for the initial key again. Count only the prefix through \(e\) when a match is found. The [matches](data/fourth.csv) have the following three successive gaps.

| First | Second | Third | Total span | Entries | Distinct words |
|---:|---:|---:|---:|---:|---:|
| 520 | 290 | 1,784 | 2,594 | 2 | 1 |
| 64 | 1,216 | 1,000 | 2,280 | 4 | 1 |

These are all the cases **with the first three close**. This table alone does not give an exact minimum for four arbitrary occurrences. Each case uses the two suppressed high bits of [the triple calculation](triple_spans.md). Restoring them leaves equality at all the cuts unchanged.

The [program](triple_continue.cpp) starts from each listed driver and maintains its entire chain of trimmed derivatives while trying both possible next digits. It rejects an extension exactly when a triple is formed in one of the rows. It undoes the successful appended digits on return. For each new letter the already known incoming list is tested against the starting list, then advanced by the one-digit decoder. The first bit excludes odd positions. In a second pass one can keep only twelve colors and recompute all 24 from the last of the original three cuts whenever the first twelve agree.

The [audit](data/fourth_audit.csv) records 478,415,620 new prefixes and 607,162 complete extensions. At 119,663,824 new prefixes the endpoint is even and the digit matches. The remaining columns partition those endpoints by the number of agreeing low bits up to first disagreement, capped at 24. At each starting word the sum of the [canonical cylinder weights](returns.md) of the complete extensions must equal the starting weight. The program checks this exactly. We use the [Python check](verify_key_clusters.py) to test the six hits by literal integrations as well.

Reversing the rows preserves equality of keys by the [mirror argument](key_times.md). Hence the table also applies starting from the right end when the last three are close. Two consequences are useful.

1. **Five sites.** If the first three or the last three are close, the span exceeds 3,076. Otherwise the finite list would include two different right continuations ending at matches for one and the same original entry, at the fourth and fifth sites after choosing the appropriate direction. No identifier occurs twice.
2. **Seven sites.** If the first three and last three are both close, the span is at least \(3B=4614\). Split at the middle site. Both halves have span at least 2,280. A half exceeding 3,076 suffices, and so does a half of span 2,594. Two halves of span 2,280 would have to be the indicated word and its reverse joined at the middle digit. This joined word fails the smoothness test. The checker rejects all sixteen ordered choices, even before checking whether the entering lists agree.

## 2. Packing in the driver row

For \(r\) occurrences of a single height-24 key let \(d\) be the span in this row. Then
\[
                d\ \ge\ 1538 m+16\epsilon \qquad(r\ge4).        \tag{2}
\]
The [return table](data/returns.csv) excludes a pair at distance less than 16. For four sites, if the first three are close use the first table. Otherwise the first two gaps already sum to at least 1,538 and the last contributes 16.

For an odd number \(r=2m+1\ge5\), pair the successive gaps in order to obtain \(m\) numbers \(b_1,\ldots,b_m\). Call a number small if it is below \(B\). Two adjacent numbers cannot both be small by the five-site result. Assign each small number to any one of its neighbors. There is always at least one, even at the ends. Each neighbor receiving a single assignment has sum with it at least \(2B\) by the same five-site result. A neighbor receiving two assignments has sum with them at least \(3B\) by the seven-site result. These groups are disjoint. Each unassigned number left over is at least \(B\). Summing proves (2). For even \(r\ge6\) apply the odd case to the first \(r-1\) sites and use 16 for the final gap.

In particular a single digit and just **24** specified entering colors have mass at most \(1/769\) in every horizontally stationary row law. This reaches the [36-color bound](key_times.md) earlier, despite the existence of triples only 292 sites apart. Inequality (2) applies to any selected occurrences, including a selection omitting intervening matches.

## 3. Back to arbitrary equal words

The [descent proof](triple_returns.md) applies to any number of equal factors. At each step they have the same trimmed word and flags. Their retained runs give distinct ordered starts. The tracked cut has the same offset within each copy, so all lists of entering colors agree. At the last nonempty derivative they agree on a seed, and the original span \(p\) is the complete image length of the interval of \(d\) top-row digits from the first tracked cut to the last. If there are \(j\) integrations, then \(j\ge24\) and \(n\le Y u^j\) with \(Y=6.663905,\ u=1.500015600271525\).

For completeness we give the common affine estimate for all \(d\) in (2). Write \(y_i\) for the image length after \(i\) integrations. Start the lower estimate \(y_{17}\ge s_{17}d-t_{17}\) with
\[
 s_{17}=\frac{990\cdot3^{17}}{1000\cdot2^{17}},\qquad
 t_{17}=\frac{532729814330}{1000\cdot2^{17}}
\]
by the [positive charge calculation](triple_returns.md). Let \(a=(3-1/8192)/2\). For \(17\le i<61\) set
\[
 s_{i+1}=a s_i,\qquad t_{i+1}=a t_i+
 \begin{cases}
 25151710/16384 & i<28,\\
 10356958/16384 & i\ge28 .
 \end{cases}
\]
These are the [arbitrary-interval and complete-tile estimates](interval_bounds.md), respectively. Put \(l=1.499984389662743\). Apply the lower linear form from the [growth calculation](growth.md) at time 61. In the notation of the [interval checker](interval_bounds.py) its lower coefficient is
\[
            (A(s_{61}d-t_{61})-D)/(B_0 l^{61})
\]
with \(0<A\le B_0,\ D>0\), writing \(B_0\) for the upper comparison coefficient. This also works for times 17 through 61. Indeed the affine lower bounds remain positive for \(d\ge1538\), and dividing by \(l^i\) gives a decreasing sequence because \(a<l\). The final comparison only lowers that last bound.

Dividing the coefficient by \(Y\), write the resulting affine function as \(s d-t\). The rational check gives
\[
          1538s>228.18665,\qquad16s>2.37385,\qquad t<1.08212 .
\]
Since \(l^{19487}>u^{19486}\) and \(Y>1\), we have \(p\ge Y(s d-t)l^j>(s d-t)n^\rho\). Inserting (2) proves (1). Finally \((229.47838/200)^{19487}>10^{1163}\) by an integer comparison. All constants refer to distances between starting positions.
