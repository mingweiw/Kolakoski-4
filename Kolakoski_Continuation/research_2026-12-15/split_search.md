# Exhaustive comparisons of moving cuts

16 December 2026 · Exact finite calculations and proposed distribution formulas

In the classical word \(W=221121\ldots\) write \(S(n)=\sum_{i<n}W_i\). Use the [two moving cuts](split_maps.md) \(F(p)=S(p)+1\) and \(G(q)=S(q)-1\), and their limiting positions \(f(p),g(q)\) on the original scale. Positions in \(W\) start at zero.

**Finite result.** For each \(0\le p<2^{24}\) and **every** \(q\ge1\), the two moving cuts eventually cross or move arbitrarily far apart. Thus \(f(p)\ne g(q)\). In the lists \(f(0),\ldots,f(2^{24}-1)\) and \(g(1),\ldots,g(2^{24}-1)\) there are no repeats and the only integer is \(g(1)=0\). This leaves the existence of coincidences farther out unresolved.

## 1. Six initial distances

Set \(p_0=p,\ q_0=p+d,\ p_{j+1}=F(p_j),\ q_{j+1}=G(q_j)\). Report the first time \(T\ge1\) at which \(q_T-p_T\) is outside 1 through 6. A low exit gives \(g(p+d)<f(p)\), a high exit \(g(p+d)>f(p)\). A distance at least 7 grows to infinity, and a nonpositive distance tends to minus infinity. We keep the full six distances to test both ends of the calculation, although the comparison theorem gives the order earlier in some cases.

| \(d\) | Low | High | Last step | Cases needing over 30 steps |
|---:|---:|---:|---:|---:|
|1|16,777,216|0|1|0|
|2|16,777,216|0|3|0|
|3|16,777,216|0|30|0|
|4|8,390,504|8,386,712|51|1,830|
|5|466,209|16,311,007|46|292|
|6|0|16,777,216|2|0|

These [100,663,296 comparisons](data/split_exits.csv) suffice. For \(q\le p\) the low order already holds and for \(q\ge p+7\) the high order already holds. By monotonicity the greatest \(q\) for which \(g(q)<f(p)\) is \(p+3,p+4,p+5\) respectively for **8,386,712**, **7,924,295**, **466,209** of the starts.

Only \(p=9{,}377{,}242,\ d=4\) takes 51 steps. The distance is four at steps 0 through 48, then five, six and seven. At step 50 the left position is \(5{,}978{,}821{,}265{,}069{,}286\). The last complete word between the cuts is 221121. Indeed it has length six and sum nine, so the two end corrections give the final seven. The [long cases](data/split_details.csv) record the last left position and this word for every \(T>30\). For a word of length \(b\), its code is \(2^b+\sum_{i=0}^{b-1}(w_i-1)2^i\).

## 2. Paired colors and integers

There are 2,796,057 starts of 1221 in the same range. Test the colors \(c(p_j)=2-(p_j\bmod 2)\) for equality in successive disjoint pairs. The [paired-color test](two_tails.md) gives one application. The digit sum identity \(S(x)=x+\#_2(W[0:x])\) shows why a pair passes exactly when this count of twos at its first cut is odd.

| Successful pairs required | Starts remaining | Earliest start |
|---:|---:|---:|
|1|1,398,178|5|
|5|88,133|80|
|10|2,778|6,932|
|15|68|153,812|
|18|12|153,812|
|20|3|3,938,684|
|22|1|9,377,242|
|23|0|—|

At the longest start the first color of each successful pair reads **2221121111121221112212**. The next two positions are \(524{,}889{,}661{,}057{,}226\) and \(787{,}334{,}489{,}649{,}745\), of opposite parity. Pair failure need not mean immediate exit of the two cuts. The word between them can still have length four. The [counts](data/split_pairs.csv) and [cases lasting at least 15 pairs](data/split_starts.csv) give the details. In the color code a bit one means 2 and the earliest pair occupies the low bit.

For integers use \(S^j(p+d)-F^j(p)\) and \(G^j(q)-S^j(q-d)\), with \(1\le d\le3\). Keep positive distances up to three. Zero gives a strict low order on the following step, and four or more is strictly high. Use \(0\le p<2^{24}\) and \(d\le q<2^{24}\) with \(q=d=1\) handled exactly by \(G(1)=1\). The latest exit is at step 29 in the first test and 28 in the second. Distance zero in the [integer table](data/split_integers.csv) denotes the separate duplicate test (3) in the [proof](split_maps.md). A starting digit 2 fails at step zero, and otherwise failure is recorded at the first update that gives a 2. Its latest steps are 29 and 24.

## 3. An exact probability comparison

Take the initial intervening word from the stationary canonical law on smooth rows. Integrate with independent fair colors. Equivalently at the moving left endpoint use successive independent fair colors. The change between these prescriptions is triangular and invertible. After the first color \(i\) has been used, the remaining list is advanced through one letter \(i\), a permutation of lists of each fixed length. For a moving right endpoint use reflection. None of this asserts statistical independence along the classical word.

Let \(x=z/2\), \(D=(1-x)(1-2x^2)\). Write \(H_d(z)=\sum_{j\ge0}\Pr(T>j)z^j\) and \(L_d(z)=E[z^T{\bf1}_{\rm low}]\). The law of the time alone has generating function \(1-(1-z)H_d(z)\). Here are the survival series for the six distances.
\[
\begin{aligned}
 H_1&=1,& H_2&=1+(5x+2x^2)/3,\\
 H_3&=\frac{3+3x+5x^2+2x^3}{3(1-x)},&
 H_6&=1+x/3,\\
 H_4&=\frac{9+9x+10x^3+4x^4-6x^5}{9D},\\
 H_5&=\frac{9+8x-15x^2-12x^3-4x^4+2x^5+6x^6}{9D}.
\end{aligned}
\]
For 1 through 3 every exit is low and for 6 every exit is high. For the other two,
\[
             L_4=\frac{16x^4+8x^5-8x^6}{9D},\qquad
             L_5=\frac{8x^7}{9D}.
\]
In particular at distance five the chance of a low exit is \(1/36\). Conditional on that event, the time has the law of \(7+U+2V\) with \(U,V\) independent and \(\Pr(U=j)=2^{-j-1}\) for \(j\ge0\). This follows by dividing \(L_5\) by its value at 1. All the survival probabilities tend to zero. At distances four and five the decay is of order \(2^{-j/2}\), while at distance three it is of order \(2^{-j}\).

For the one-end comparisons with integers the analogous survival series for distances 1 and 3 are both \(1/(1-x)\), with exits always low and always high respectively. At distance 2 the survival series is \((3+x^2)/(3(1-x)^2)\), and the low and high series both equal \((x^2+x^3)/(3(1-x)^2)\).

**Proof of the formulas.** The calculation uses only small integers. List all 64 nonempty words without triples through length six. Put the initial canonical masses on the words of length \(d\), using the [trimmed derivative rule](returns.md#two-probability-spaces). For each active word \(w\) try both colors in \(I_i(w)[1:-1]\), retaining its mass on each resulting word or recording a low or high exit. The factor \(1/2\) per step has already been included in \(x\). The total active masses give the coefficients in \(x\) of \(H\), and the numbers exiting low give those of \(L\). For the one-end test use \(I_i(w)[1:]\) and the 12 words through length three. Reversal preserves the initial masses.

To verify the rational identities finitely, let \(M\) be the matrix of the retained transitions, counting choices. A coefficient of the survival series is a scalar entry of a row times \(M^j\) times a column. The same holds at \(j-1\) for an exit coefficient at \(j\ge1\). After multiplication by the claimed denominator, beyond its degree and that of the numerator every residual sequence still has this form up to a fixed shift. By Cayley–Hamilton a consecutive block of \(\dim M\) zeros there proves the identity. The [exact check](split_law.py) uses through degree 74 for two ends and 70 for one. This verifies the tails as well as the initial terms.

| Two moving ends | Mean under the law | Measured mean | Probability of high exit |
|---:|---:|---:|---:|
|1|1|1.000000|0|
|2|2|1.999985|0|
|3|4|4.000005|0|
|4|79/12|6.584398|1/2|
|5|245/72|3.403129|35/36|
|6|7/6|1.166691|1|

For each of the twelve comparisons, including the six with integers, the total variation distance of the **joint** distributions of time and exit direction is less than 0.000332. The [table](data/split_law.csv) gives upper bounds rounded up in units of \(10^{-12}\). The full unobserved tail is included by computing one minus the common mass. At distance four the model gives 1,848.84375 expected survivals beyond step 30 for the measured number of starts. At five it gives about 284.45. These expectations require no independence between starts.

If \(W\) has all the canonical ordinary word frequencies, these joint empirical distributions must converge in total variation to the displayed laws. Indeed the count of a fixed initial word jointly with a fixed number of entering colors is a local count at the corresponding marked run starts after that many integrations. Their location and the top word are recognized in a bounded raw neighborhood. Under canonical sampling at such a start the parent has the canonical law and the colors are independent fair choices, as in the [cut argument](returns.md#two-probability-spaces). Under the frequency hypothesis the same conditional frequencies hold in the limit in \(W\), by counting up to the image of the given prefix. Thus each finite exit event has the indicated limiting probability. Since the probabilities sum to one, a finite truncation proves total variation convergence, even allowing a separate outcome for nonexit. This does not by itself give convergence of the mean time, nor do the measurements prove the frequency hypothesis.

## 4. Computation and checks

The [split scan](split_search.cpp) maintains \(S^h(p)\) and the list of entering colors for a block of \(h=30\) integrations. For the moving left cut, use its first color, advance the remaining list by that letter, and repeat. To obtain the final displaced position exactly, add to \(S^h(p)\) the lengths of the inserted letters expanded through the respective remaining depths. This follows by partitioning the prefix after each integration into the earlier prefix image and one added site. The right-moving correction in the [integer scan](split_integers.cpp) uses the same operation in reverse reading direction, with all initial colors complemented and lengths subtracted. The [paired scan](pair_starts.cpp) tests two colors at a time. All three carry open cases forward in order of the current position using sparse prefix sums.

A separate literal calculation advances **both endpoints** directly using \(S\) on the first 2,048 starts. The C++ tests agree across multiple choices of the changeover depth and table size. On the full range the six separation histograms and all 2,122 rare exit records agree using 30 and 26 initial levels. The integer histograms agree using 25 and 22 initial levels, and the paired counts using 15 and 13 initial pairs. Replaying the 7,554 required sums at two decomposition depths gave identical results. For the longest cases, [the sum table](data/split_sums.csv) permits the two endpoints to be followed separately without using the intervening-word rule. The [checker](verify_split.py) tests the histograms, these traces, the relation between paired and general exits, and the marked finite graphs. Different large runs reuse the underlying integration directory. They are checks of the traversal with shared input data.
