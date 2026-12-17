# Which periods allow two copies at least a third as long as their separation?

17 December 2026 · Proposed proof using finite certificates

For two equal strings of length \(n\) starting \(p\) positions apart, call \(g=p-n\) their gap. The factor of length \(p+n\) has period \(p\). In particular \(3n\ge p\) means it has exponent at least \(4/3\) relative to this period. We count periods, whether or not they are least periods. The language here is all finite factors of bilateral smooth rows on 1 and 2.

**Results.** Among \(1\le p\le10^{80}\) exactly **347** periods allow \(3n\ge p\). The last is \(592\,669\), where the maximum match length is \(202\,631\). The two copies have \(390\,038\) digits between them. For the entire unbounded range \(p>592\,669\) we obtain
\[
           \boxed{\qquad g>0.6687\,p^{19486/19487}.\qquad}          \tag{1}
\]
The exponent is strictly below one. The argument leaves open the existence of further examples beyond the finite cutoff.

Here are other thresholds from [the same calculation](data/third_ranges.csv). A row counts all \(p\le10^e\) reaching the indicated ratio. Logarithms and rounded floating-point outputs are unnecessary in deciding the endpoints.

| Required \(n/p\) | \(e\) | Number of periods | Last period | Best \(n\) there |
|---:|---:|---:|---:|---:|
| \(1/3\) | 80 | 347 | 592,669 | 202,631 |
| 0.335 | 143 | 335 | 592,669 | 202,631 |
| 0.34 | 333 | 294 | 592,669 | 202,631 |
| 0.35 | 707 | 149 | 10,389 | 5,070 |
| 0.40 | 2,515 | 145 | 10,389 | 5,070 |
| 0.45 | 4,248 | 139 | 10,389 | 5,070 |
| 0.50 | 5,946 | 75 | 4,633 | 2,513 |

For \(10\,390\le p\le10^{409}\) the largest ratio is \(135\,102/394\,987\), attained only at \(p=394\,987\). For \(28\le p\le10^{8035}\) it is \(32/57\), attained only at 57. The latter extends one conclusion of [the earlier near-square argument](near_squares.md). The [cut targets](data/third_targets.csv) list all 1,422 optimal period words including the matched continuations, encoded by their derivative height, entering phase, terminal seed and left offset. Each period in this file has \(3n\ge p\). All these optima also occur in the classical sequence. The [first-appearance proof](third_locations.md) gives the positions and the shortest prefixes containing the examples.

## 1. Two intervals to carry down the hierarchy

We recall the [descent](smooth_squares.md). A match with at least five equal digits has an interior run change. Keep the runs between its first and last interior cuts and differentiate. The displacement between the retained run lists is even because the corresponding runs have the same color. In the opposite direction integrate the two lists with alternating colors. A single guard can be kept on each side, since the adjacent run colors agree even if their lengths differ. These guards cover the possible end losses in the descent. The new displacement is the sum of the digits of the old period.

For \(p>256\), descend until the current period \(P\) is at most 256 or the current matched length \(N\) is below five. The periods decrease, by the absence of triples and the fact that the displacement is then large. In the former case \(P\) is even and \(154\le P\le256\), since the previous larger period was at most \((5P+2)/3\). In the latter case with \(P>256\) the following test automatically holds.

**First stopping rule.** At any stage with \(P\ge154\) stop if
\[
                25(N+6)\le7P .                                    \tag{2}
\]
Put \(M=\lfloor7P/25\rfloor,\ G=P-M\). We have \(M\ge43,\ G\ge111\) and \(G/M\ge18/7\). Enclose the first match in a segment of length \(M\) with three sites to spare at either end. Put a segment of length \(G\) inside the gap, again with three sites to spare at both ends. These segments can touch. After one integration each margin of three has length at least four. Even after giving one digit to each end of the enlarged match, all four required margins survive. This remains true at every step.

Write
\[
          l=1.499984389662743,\qquad u=1.500015600271525.
\]
The [uniform length estimates](interval_bounds.md) now bound every descendant \(j\) levels down by
\[
        g\ge X l^j,\quad n\le Y u^j,\qquad
        X=.900G,\qquad Y=1.114M .                                \tag{3}
\]
Only the bounds for input lengths at least 74 below and at least 28 above are needed. The occurrence may be considered inside a bilateral smooth row by [extendability](complexity.md).

## 2. Removing repeated work at the starting periods

For an even \(P\) in the initial range enumerate all smooth words \(w\) of length \(P\) and take their maximum right extension in periodic order. Store the extension length \(N\) when (2) fails. The enumeration is the [prefix search](period_lengths.cpp) used for near-squares with a different output filter. [The result](data/third_roots.txt) has 1,192 rows starting with 1. Restore complements.

For such a word put \(v=w_{P-1}w[0:P-1]\). If its stored extension is at least \(N+1\), discard \(w\). Indeed the period pair of \(w\) is obtained by deleting the first site of the longer pair. The longer representative retains the same displacement. The deletion rule terminates because the extension increases strictly on following any such replacement. Only **152** roots remain.

Here is why discarding is safe even for the exact optima much later. When a pair is contained in a longer pair at a common offset, integration preserves that containment with a common new offset, since the omitted initial strings of the copies agree. A change of the starting parity can be absorbed by choosing the entering color. Period sums agree under a cyclic shift. Giving both guards to the longer pair still covers the images with either trim of the shorter one. Strict enlargement stays strict if both pairs are given both guards. These assertions iterate, since any further step needs only the same even displacement. The supplied larger pair may come from a different smooth row, which is allowed in this language. Thus every attainable match above a stopping bound is contained in a generated pair at the requested displacement. A maximum must have the full generated length and hence occurs among the generated words themselves.

## 3. Keeping only two moving cuts

At a root store \(P,\ A=P,\ B=N\). Keep the period word in the original orientation, including after expansion, with its boundary fixed at the image of the original cut. The retained match begins at the cut \(A\) at the right of one period and ends at \(B\) in the next period, so
\[
                       N=P-A+B .
\]
At a lift let \(S(t)\) denote the sum of the first \(t\) digits of the current unshifted period. When \(P\) is even, either entering color gives
\[
                  (P',A',B')=(S(P),S(A)-1,S(B)+1).                  \tag{4}
\]
The subtractions and additions take the two guards. The period word for the new pair is the cyclic shift beginning at \(A'\) in the unshifted expansion. The full period, both copies and both guards are realized by integrating the actual smooth occurrence. In particular the extra left digit is the last digit of the integrated period, since the period has even length. The [square exclusion](smooth_squares.md) for these large periods gives \(B'<A'\). A state with odd period is counted but cannot lift again. Retain both colors whenever the state can continue and (2) fails.

The [program](guarded.cpp) computes \(S(A),S(B),S(P)\) by reading the initial root with the recorded entering colors. At the chosen table depth it knows the length, digit sum and outgoing colors for an entire tile. Only a cut inside such a tile requires splitting it. Above the table it streams the one or two children. Every previous period expanded from this root was even on a surviving path, so all entering colors return to their original values after traversing it. This is checked at every extension. The word of billions of digits need never be stored.

Some rows of [the level counts](data/third_levels.csv) illustrate the difference between the best ratio and the largest displacement still meeting the test. Counts include both color choices. A word reached twice is counted only once in the final list of optima.

| Steps | States | Best ratio at this step | Last lag reaching a third |
|---:|---:|---:|---:|
| 0 | 152 | 93/180 | 180 |
| 8 | 400 | 2,510/4,619 | 4,681 |
| 10 | 336 | 5,070/10,389 | 10,529 |
| 19 | 256 | 135,102/394,987 | 395,096 |
| 20 | 256 | 202,676/592,645 | 592,669 |
| 21 | 240 | 297,424/896,724 | none |
| 32 | 400 | 25,720,104/77,564,358 | none |
| 45 | 208 | 5,006,211,755/15,099,130,811 | none |
| 50 | 240 | 38,001,494,307/114,645,883,639 | none |

The search to depth 50 has 16,912 states. For every generated state with \(p>592\,669\), the ratio \(n/p\) is strictly below \(1327/4000=0.33175\). It remains to control all future lifts and the earlier stopped branches.

## 4. A sharper estimate for long starting segments

For **any** smooth interval of length \(m\) and any sequence of integrations write \(L_j\) for the length of its full image. Then
\[
   .9999(m-190990)\,l^j\ \le L_j\le\
                1.0001(m+190990)\,u^j .                            \tag{5}
\]
To verify this, use [the height-35 interval estimate](fixed_cost.md#height-35-for-arbitrary-smooth-intervals) on every step, starting at zero. Put
\[
 a=\frac32-\frac1{56000},\quad b=\frac32+\frac1{56000},
 \quad c=\frac{4601590283}{56000}+13154 .
\]
Thus \(aL_i-c\le L_{i+1}\le bL_i+c\). The earlier [linear-form proof](growth.md#comparing-the-linear-forms-to-lengths) using the height-33 stack test applies to these same lengths, since each successive full image is again smooth. Use \(h=33\) and write \(K\) for the error term in that proof. For \(z=l,u\), define \(d_0=2,\ d_k=z d_{k-1}-1\) and
\[
 \begin{split}
 A_z&=\sum_{k=0}^{33}d_k/(b\text{ if }d_k\ge0\text{ else }a)^k,\\
 B_z&=\sum_{k=0}^{33}d_k/(a\text{ if }d_k\ge0\text{ else }b)^k,\\
 T_z&=\frac{2c}{a-1}\sum_{k=0}^{33}|d_k|+\frac{K}{z-1}.
 \end{split}
\]
All \(A_z,B_z\) are positive. For \(j\le33\) iterate the one-step bounds. For \(j\ge33\), comparison of the linear forms at the first and last stack, with the geometric sum of the stack errors, gives
\[
 \frac{L_j}{l^j}\ge\frac{A_l}{B_l}(a/l)^{33}
        \left(m-\frac c{a-1}-\frac{T_l}{A_l a^{33}}\right),
 \qquad
 \frac{L_j}{u^j}\le\frac{B_u}{A_u}(b/u)^{33}
        \left(m+\frac c{b-1}+\frac{T_u}{B_u b^{33}}\right).
\]
The left multiplier exceeds .9999 and the right is below 1.0001. Both additive costs inside parentheses are less than 190990. This proves (5), including the short initial range since \(a<l<u<b\). All these comparisons use rational arithmetic in [the verifier](verify_thirds.py).

## 5. Bounding the entire remaining search

From any continuing state at step 50 take the enclosing and inside segments of §1 with lengths \(N+6\) and \(P-N-6\), respectively. By (5), (3) holds with
\[
           X=.9999(P-N-191000),\qquad Y=1.0001(N+191000).
\]
On the 120 continuing states \(X>76\,636\,448\,813\) and \(Y/X<0.4959186340\). Put \(d=19486\) and \(R=.49528121\). Exact comparisons give \(u^d<l^{d+1}\) and
\[
                         (Y/X)^d<R^d X .
\]
For an earlier exit (2) the same inequality follows from \(X>1\) and \(Y/X\le7\cdot1114/(18\cdot900)<R\). Therefore every descendant of either stopping rule satisfies
\[
                 \frac ng<R g^{1/d}.                              \tag{6}
\]
Indeed (3) gives \(n/g\le(Y/X)(u/l)^j\) and \(g\ge Xl^j\).

If \(n/p\ge v\) for \(0<v<1\), then \(n/g\ge v/(1-v)\) and \(p\ge g/(1-v)\). Thus on all these branches
\[
       p>\frac1{1-v}\left(\frac v{(1-v)R}\right)^d .                 \tag{7}
\]
Taking the largest integral power of ten no greater than this lower bound gives the cutoff table. In particular the bound at \(v=1/3\) exceeds \(10^{80}\). The finite list combines the generated states with the [direct maxima through 256](data/period_lengths.csv). At each qualifying period take the longest match and deduplicate the attaining words. Equations (6) and (7) also rule out any omitted word tying such an optimum in the stated range.

Finally \(p<(1+R)g^{1+1/d}\) by (6), since \(g\ge1\). As \(1/(1+R)>.6687\), (1) follows on those branches. At the explicitly inspected states with \(p>592\,669\) use \(g>.66825p\) and \(.66825^{19487}\cdot592670>.6687^{19487}\). This proves (1) without a cutoff.

## Replaying the finite inputs

Each row in [the state file](data/third_states.csv) records the reduced root index starting at zero, the entering colors with the first choice in the low bit, \(P,A,B\) and \(N\). The recorded run with table depth 21 agreed with the preliminary search on all 16,912 states. The [verifier](verify_thirds.py) checks the reduction, every continuation decision, the two possible entering colors and the final bounds. The extended test also integrates the words literally through step 20 and recovers the derivative cut of every listed optimum directly from its digits. Recomputing the longer paths requires the native program. The independent short enumeration through 1,024 agrees on all periods, lengths and attaining words reaching one third. See [the reproduction guide](REPRODUCE.md) for the larger slope and stack inputs on which the cutoffs depend.
