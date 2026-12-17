# Typical balance at a fixed derivative height

17 December 2026 · Proposed proof for review

For every \(h\ge1\), take a uniform word \(w\) among **all** \(A_h\) smooth words of trimmed derivative height \(h\). Its length is random. For a word \(v\), let \(D(v)=\#_2(v)-\#_1(v)\) and put
\[
     F(v)=\max_{I\ \mathrm{interval\ in}\ v}|D(I)|.
\]
Normalize **both** \(D(w)\) and \(F(w)\) by the full length \(|w|\). Denote the two tail probabilities at height \(h\) by
\[
 p_h(\epsilon)=\Pr\{|D(w)|>\epsilon |w|\},\qquad
 f_h(\epsilon)=\Pr\{F(w)>\epsilon |w|\}.
\]

Let \(q=3/2\). Integrate a fair seed with independent fair colors as **ordinary** alternating runs. Write \(B_h=E(|T_h|/q^h)^2\) for the second moment of the normalized length of this tile. Use the [moment exponent](complexity.md) \(\Psi(2)\), defined with seed 2.

**Theorem.** There are two versions of the test.

* At individual heights, \(p_h(\epsilon)\to0\) for every \(\epsilon>0\) if and only if \(B_{h+1}/B_h\to1\). Equivalently \(f_h(\epsilon)\to0\) for every \(\epsilon>0\).
* If the height is first chosen uniformly from \(1,\ldots,H\), the corresponding condition is exactly the **minimal second moment exponent**,
\[
 \boxed{\quad
 \forall\epsilon>0,\quad
 \frac1H\sum_{h\le H}p_h(\epsilon)\to0
 \quad\Longleftrightarrow\quad\Psi(2)=2\log q
 \quad\Longleftrightarrow\quad
 \forall\epsilon>0,\quad\frac1H\sum_{h\le H}f_h(\epsilon)\to0 .
 \quad}                                                          \tag{1}
\]
* If \(B_h\) stays bounded, even \(\sum_h f_h(\epsilon)<\infty\) at each positive threshold. In this case a sequence of such random words, with any dependence between heights, has \(F(w)/|w|\to0\) almost surely.

Thus the [two end digits](endpoint_test.md) can test balance in the bulk in the second experiment. The conditions on the moments are open. These samples concern the full smooth language. We do not take a fixed prefix of the classical sequence.

## 1. From ordinary tiles to every interval

Set \(a_h=A_h/(2q^2)^h\). By the [height moment estimate](height_moments.md) we have \(a_h\asymp B_h\), since changing the seed from 2 to a fair seed changes the second moment by a factor between \(1/2\) and 1. Define
\[
      b_i=B_{i+1}-B_i,\qquad u_i=b_i/B_i .
\]
Using the fair final orientation to expand the square gives
\[
 E D(T_i)^2=9q^{2i}b_i,\qquad 0\le u_i\le1/9 .                    \tag{2}
\]

We claim
\[
           f_h(\epsilon)\le
              C\epsilon^{-2}\sum_{i=0}^h q^{-(h-i)/2}u_i           \tag{3}
\]
for an absolute constant \(C\). First consider a single ordinary tile \(T_h\). At depth \(i\) it splits into tiles from the letters of its row after \(h-i\) integrations. A given subinterval is a disjoint union of at most two complete tiles of each depth by taking the maximal tiles it contains. At each step only two partial pieces can remain, and each parent has at most two children. If the interval is the whole tile use the tile itself.

The expected sum of \(D^2\) over the tiles at depth \(i\) is exactly
\[
                         q^{h-i}\,E D(T_i)^2 .
\]
Indeed the length of the row has mean \(q^{h-i}\). For each offset there, the final orientation of that row is still fair given its length and previous bits. The next \(i\) colors at that offset have the fair law, since transport past the preceding letters permutes color lists. This works also for the seed at \(i=h\). No independence among tiles at one depth is needed.

Take the square root of the sum of squares at each depth, multiplied by \(\sqrt2\), as a uniform bound on the two pieces. Applying the triangle inequality in \(L^2\) and then (2) gives
\[
 \frac{(E F(T_h)^2)^{1/2}}{q^h}
          \le 3\sqrt2 \sum_{i=0}^h q^{-(h-i)/2}\sqrt{b_i}.
\]
Cauchy–Schwarz with geometric weights bounds the square by \(C_1\sum_i q^{-(h-i)/2} b_i\).

Now use the [rectangles of words](coverage.md). There are \(3\cdot 2^h\) codes of height \(h\). The longest realization \(V\) of a code contains every word in its rectangle, formed by the two allowed end deletions. If some such word is counted in \(f_h(\epsilon)\), its length is less than \(F(V)/\epsilon\). At length \(l\) there are at most \(l\) words in the rectangle, by the sum of the two nonnegative offsets from its shortest interval. Summing over \(l<F(V)/\epsilon\) gives at most \(F(V)^2/\epsilon^2\) such words.

Use a fixed smooth driver context for each terminal with three extra letters on both sides. The whole \(V\) lies inside at most seven ordinary tiles of depth \(h\). This is the three-letter margin rule in the rectangle proof. At each of those letters the entering color list is uniform as the phase runs over all choices. Fixing its seed costs a factor of at most two in the expectation of a nonnegative statistic. Since \(F\) is subadditive for concatenation, the average of \(F(V)^2\) over codes is at most \(98 E F(T_h)^2\). Divide the bound on the number of words by \(A_h\), use \(B_i\le B_h\) and \(a_h\asymp B_h\), and obtain (3).

## 2. Why a biased large tile supplies many different words

There is a reverse bound for every \(k\ge1,\ h\ge k\) and \(0<\delta\le1\),
\[
 9u_h \le \delta^2+32^2 q^{-k}
             +C_k\delta^{-2}\sum_{j=h-k+1}^h p_j(\delta/2).         \tag{4}
\]
Here \(C_k\) is finite and independent of \(h,\delta\).

Write \(L=|T_h|\). A tile with \(|D(T_h)|\le\delta L\) can be charged \(\delta^2 L^2\). Split the others into their depth-\((h-k)\) tiles. If some such piece has length greater than \(L/32\), charge \(L^2\) to \(32^2\) times the sum of the squared piece lengths. By the same conditioning as in §1 the expected sum of those squares is \(q^k q^{2(h-k)}B_{h-k}\). Dividing by \(q^{2h}B_h\) proves the second cost in (4).

In the remaining tiles delete any \(0,\ldots,\lfloor\delta L/8\rfloor\) letters at each end. This gives at least \(\delta^2 L^2/64\) choices in each. Every resulting word \(w\) has \(|D(w)|>\delta |w|/2\). Also
\[
                            h-k+1\le H(w)\le h .
\]
The upper bound holds for every factor of a depth-\(h\) ordinary tile by applying trimmed derivatives. For the lower bound, the retained length is at least \(3L/4\). Even after ignoring two partial pieces it contains more than eight consecutive complete pieces of depth \(h-k\), each of length at most \(L/32\). In undoing these integrations we can lose at most three letters at either edge of the corresponding driver interval. Indeed, under one integration the first three driver letters have at least four sites. Removing up to three output sites leaves the fourth driver letter and enough preceding context that its run is retained. The reversed argument applies at the right. Induction therefore leaves at least two letters after \(h-k\) derivatives. This includes the case \(h=k\).

One resulting word can arise from at most \(4\cdot3^k\) of the choices **over all the abstract tiles**. Its shortest prefix of height \(h-k+1\) gives at most four ordinary slots at depth \(h-k\) by the [address bound](height_address.md). Each has exactly \(3^k\) lifts. The resulting \(h\)-slot fixes the abstract tile and the left deletion. The length fixes the right deletion. We can use the address bound here because a formal tile with either seed and arbitrary entering colors extends to a smooth row by integrating a smooth context.

Sum over the \(2^{h+1}\) choices of seed and colors. The sum of \(L^2\) in this last case is bounded by
\[
          64\delta^{-2}\cdot4\cdot3^k
                  \sum_{j=h-k+1}^h A_j p_j(\delta/2).
\]
Divide by \(2^{h+1}q^{2h} B_h\). Since \(A_j\le C_2(2q^2)^j B_j\) and \(B_j\le B_h\), (2) now gives (4).

## 3. The limits

If \(u_h\to0\), the geometric sum in (3) tends to zero. Conversely if the \(p_h\) tend to zero at all positive thresholds, take the upper limit in (4) with \(\delta,k\) fixed. Let \(k\) tend to infinity and then let \(\delta\) tend to zero. This proves the individual-height equivalence because \(p_h\le f_h\) and \(1+u_h=B_{h+1}/B_h\).

The same two estimates work after taking averages up to \(H\). Every fixed shift preserves a zero limiting average for bounded nonnegative sequences, and the weights in (3) are summable. Moreover
\[
 \frac9{10}\sum_{i<H}u_i\le\log B_H
                    =\sum_{i<H}\log(1+u_i)\le\sum_{i<H}u_i.
\]
Dividing by \(H\) identifies the limit of the middle expression with \(\Psi(2)-2\log q\). This proves (1). Bounded \(B_H\) gives \(\sum_i u_i<\infty\), so summing (3) proves the last assertion by the first Borel–Cantelli lemma, using countably many thresholds.

For a finite check, the [table](data/height_intervals.csv) takes \(\epsilon=1/8\). Of the 22,112 words at height six, twelve fail the test for the entire word and 780 fail for some interval with the same normalization. The [program](verify_height_intervals.py) counts all 28,426 words from heights one through six. It also tests (2), the inner sums and a weighted interval bound on 8,190 ordinary tile types through depth 11. It checks 13,712 retained intervals for the height and discrepancy bounds, using a smaller threshold of sixteen for the number of pieces. These computations give no conclusion about the limits.
