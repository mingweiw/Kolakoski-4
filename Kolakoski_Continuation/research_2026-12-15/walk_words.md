# Detecting a boundary walk from the digits ahead

17 December 2026 · Proposed proofs for review

Consider the [fair walk](cut_walk.md) through the run boundaries of \(W=22112122\ldots\). At each step from \(i\ge1\) choose one of \(S(i)-1,S(i)\) with equal probabilities, where \(S(i)=\sum_{j<i}W_j\). Along the walk each new digit is a fair and independent observation. We ask a different question.

**Can we tell from just the string starting at a site whether a walk brought us there?** We do not know the index, any digits to its left or where the walk began.

Already the first two digits give information. They agree exactly when the last move was to \(S(i)\) and \(W_i=2\). At time \(n\ge2\) this has probability \(1/4\). In any long interval the fraction of sites starting an equal pair is at least \(483/1483-o(1)\). Indeed such sites are in bijection with complete double runs up to end effects, and the mean run length is at least \(1.483-o(1)\) by the uniform estimate in §1 of the walk proof.

Longer observations give near-perfect separation. In the following result the comparison includes **any** horizontal interval in **any** bilateral smooth row. Such a row has run lengths 1 or 2 at every derivative level. The constants are independent of the interval, row and starting distribution.

**Theorem 1.** There is a test \(A_h\) on at most \(2^{h+1}-1\) successive digits, starting at the marked site. Put \(r=1.481,\ l=1.483\).

* At the endpoint of \(n\ge h\) fair steps the probability of **failing** the test is at most \(C(1.480/r)^{h/13}\).
* At a uniformly chosen site of an interval of \(M\) sites the probability of **passing** is at most
\[
                    C(r/l)^h+C r^h/M .                          \tag{1}
\]

Consequently the total variation distance between distributions of forward words tends to one whenever the walk time, observation length and comparison interval length all tend to infinity, at **arbitrary relative rates**. For example, take the largest \(h\le n\) with \(2^{h+1}-1\) at most the smaller of the last two lengths. One may read beyond the end of the comparison interval.

An even sharper distinction holds for weak limits of laws on infinite forward strings. Under any subsequential limit of endpoint sampling as \(n\) grows, the tests eventually pass at almost every string. Under any horizontal shift-invariant probability on smooth rows they eventually fail at almost every string. Thus the limits are **mutually singular**, even after forgetting everything left of the mark. For each fixed \(h\) the test is a finite union of cylinders. Pass to the limit for that test, or average (1) by invariance and let \(M\) grow. Both resulting error bounds are summable in \(h\), proving the assertion by the first Borel–Cantelli lemma. The same conclusion holds for limits of uniform sampling on growing intervals.

## 1. Reading the test

Number runs from zero in \(W\). In a general smooth hierarchy use the appropriate map at each step, with \(S(i)\) the first site of run \(i\), and put \(P(i)=S(i)-1\). An index \(y\) has at most two possible parents. Use the **largest** one, the unique \(p\) with \(P(p)\le y<P(p+1)\).

* If the first two digits at \(y\) agree, \(y=S(p)\) and run \(p\) is double. Record \(b=0\).
* Otherwise \(y=P(p)\). Record \(b=1\).

In both cases record also the second digit \(c\), the color of run \(p\). Replace the observed string by its list of run lengths after dropping any exposed length-one runs at the ends. Its first retained run is the chosen parent. Repeat \(h\) times. To see \(k\) parent digits it suffices to see \(2k+1\) digits. Allow one initial guard and two positions per run, reserving a following digit for a final singleton. Starting with one required top digit gives \(2^{h+1}-1\). Stopping as soon as the top digit exists gives the shorter [forward word](stopping_test.md) \(C_h\).

Read the recorded instructions \((c,b)\) **backwards**, from the top to the observed site. They specify a path to it by \(p\mapsto S(p)-b\). Keep four versions of the following calculation, one for each possible ordered pair \((u,v)\) of digits immediately preceding the top site, **nearest first**. Initialize a triple of weights \((x,y,z)=(1,1,1)\) in each version.

1. Put \(s_0=0,\ s_1=u,\ s_2=u+v\). Initialize three new weights at distances \(0,1,2\) to zero.
2. From distance \(d=0,1,2\) add its old weight at **both** distances
\[
                      s_d-b,\qquad s_d+1-b
\]
in the new triple. Discard any contribution outside \(0,1,2\).
3. Form the three preceding digits before run \(p\) by reading backwards. Take \(u\) copies of \(3-c\), then \(v\) copies of \(c\), then one further \(3-c\). Skip \(b\) digits of this list and take the next two as the new \(u,v\).

The **score** \(Z_h\) is the largest of the four final weights at distance zero. Pass when
\[
                   Z_h\,1481^h\ \ge\ 2000^h .                   \tag{2}
\]
One may keep all four versions even when the top digit would rule out one of the initial pairs. For an executable example give the [reader](verify_walk_words.py) the options `--height 2 --word 2211`. The word trims to \(22\) and then \(2\). Its score is one, so it fails the threshold two.

## 2. What the test counts

Every route to the marked site stays at or to the left of the chosen path at every layer. This follows by induction backwards since the largest-parent map is increasing in the weak sense. Moreover two sites at distance at least three stay at least three apart after any choices. Indeed every triple has a 2 and \(P(i+3)\ge S(i)+3\). So a competing route can be behind by only zero, one or two sites at any stage. The triple update is exactly the recursion on those distances.

With the true preceding pair, \(x\) at the final step counts all paths to the mark from the three possible top sites. In particular \(Z_h\) dominates the number \(a_h\) of paths from **any one** start. This applies at the left end of \(W\) too. One can supply arbitrary extra sites at the left of the top row and integrate with colors fixed on the right. The actual paths remain among the counted ones. For a positive starting site in \(W\) its chosen top ancestor is positive, and all the required shifted cuts on the right are positive.

For a fixed start the endpoint probability is \(p=a_h/2^h\). On failure \(p<r^{-h}\). By the power estimate (5) in the [walk proof](cut_walk.md), the mass of these sites is bounded by
\[
           r^{-h/13}\sum p^{12/13}
                         \le C(1.480/r)^{h/13}.
\]
Condition on the start of the last \(h\) steps to obtain the first assertion, with no restriction on the earlier law.

For the opposite assertion, fix a top position \(p\). The sites with this chosen ancestor form its **shifted tile**
\[
                     J_p=[P^h(p),P^h(p+1)).
\]
There is a uniform budget for scores inside that tile,
\[
                         \sum_{i\in J_p} Z_h(i)\le 12\cdot2^h.    \tag{3}
\]
To see why, fix one of the four candidate preceding pairs **for the entire tile**. Replace the two preceding letters of the driver by that pair. At each integration choose the color at the current shifted cut to agree with the original column. The ray from the new shifted cut is then unchanged. Its first digit is the opposite of that color, followed by the ordinary integration of the old ray. In particular the tile, its internal cuts at each level and all the recorded instructions survive. This construction works as a formal column even if the replacement gives a forbidden triple at the top.

With that pair fixed, the score contributions at distance zero count a subset of the paths issuing from \(p,p-1,p-2\) in this *one* column. Dropping contributions outside the three allowed distances cannot increase the count. There are just \(3\cdot 2^h\) paths, whatever the tile width. Summing over the four pairs proves (3). Thus at most \(12r^h\) sites in the tile pass (2).

A single tile might be short. **Group consecutive tiles in threes.** Each group has length at least \(c_0 l^h\) with \(c_0>0\). Start with three letters. The next width is the digit sum on the present interval because the shifts at the two ends cancel. It is at least the old width plus one, and at least \(l\) times the old width minus an absolute constant by the twelve-integration bound of the walk proof. The latter applies to every layer of a smooth hierarchy. The first bound takes the width above the fixed point of the second in a uniformly bounded number of steps. An interval of length \(M\) meets at most \(2+M/(c_0 l^h)\) groups. This gives (1). In \(W\) group from the first positive site, since \(P(1)=1\), and count site zero separately if present.

One can also count the full language. Each top seed and list of \(h\) entering colors specifies one shifted tile. Its offsets correspond exactly to the shortest forward words \(C_h\) with that key, by the [two-cut description](height_address.md) and the [single-letter version](stopping_test.md). There are \(2\cdot3^h\) different words in all. By (3) the proportion passing is at most \(12(r/1.5)^h\).

## 3. Sharp Fibonacci bounds

Let \(F_1=F_2=1\), with \(F_{j+2}=F_{j+1}+F_j\).

**Theorem 2.** For every \(h\ge1\), the number of paths from any *one* starting site to any single endpoint is at most \(F_{h+1}\). Even counting paths from *all* possible starting sites gives at most \(2F_{h+1}\), and the score \(Z_h\) has this same upper bound. All these bounds are attained over columns with arbitrary entering colors. No claim of attainment at all heights is made for the fixed classical word.

Here is a short induction. Use \((u,v,d)\) for the two preceding digits in the order used above and the current digit. An instruction \(b=0\) requires \(d=2\). For one starting site initialize the weights by any one of the three unit vectors. For the score use three ones. Let \(m\) be 1 in the first calculation, 2 in the second. After \(j\ge1\) steps put
\[
                      M=mF_{j+1},\qquad L=mF_j .
\]
The following bounds hold on \((x,y,z)\). The letters in the left column give \(u,v,d\) **in that order**.
\[
\begin{array}{c|l}
 A:\ 112,221 & x\le M,\quad y+z\le M,\quad y,z\le L\\
 B:\ 121,212 & x,y\le L,\quad z\le M\\
 C:\ 122,211 & x,y\le M,\quad x+y\le M+L,\quad z\le L
\end{array}
\]
To verify this, the entire transition table after the first step is
\[
\begin{array}{cc|cl}
 uvd & b &\text{new class}&\text{new weights}\\\hline
 112&0&C&(x,x+y,y+z)\\
 112&1&C&(x+y,y+z,z)\\
 121&1&A&(x+y,y,z)\\
 122&0&C&(x,x+y,y)\\
 122&1&A&(x+y,y,z)\\
 211&1&B&(x,y,y+z)\\
 212&0&A&(x,x,y)\\
 212&1&B&(x,y,y+z)\\
 221&1&B&(x,y,y)
\end{array}
\]
The chosen color interchanges the two representatives of a class. In each row substitute the bounds of the old class and use \(M\ge L\). The result is exactly within the new bounds with \(M'=M+L,\ L'=M\). For instance the first row has \(x+y\le M+L,\ y+z\le M\) and \(2x+y\le 2M+L\). The initial step uses this table with the specified initial triples and output bounds \(M=L=m\). There are also two possible formal triples at the first step. \(111\) gives \((x+y,y+z,z)\) in \(C\). For \(222\) with \(b=0\) one gets \((x,x,y)\) in \(A\) and with \(b=1\) one gets \((x,y,y)\) in \(B\). This checks the base for all candidates. After one integration the last three physical digits cannot be equal.

For sharpness, with initial ones start in \(112\) and take \(c=1,b=1\). With a single initial path use \(122\) and weights \((1,0,0)\), then take \(c=2,b=0\). Both starting triples occur in the driver \(W\). The resulting state is \(122\) with first two weights \(m,m\). Use \(c=1,b=1\) to reach \(112\) with first two weights \(2m,m\). From any such state \(112\) with first two weights \(M,L\),

* choosing \(c=1,b=1\) attains \(M+L\) at the next endpoint,
* choosing \(c=2,b=0\) gives \(122\) with first two weights \(M,M+L\). Then \(c=1,b=1\) gives \(112\) with first two weights \(2M+L,M+L\).

This supplies the odd and even heights. Every prescribed orientation at the current site is obtained by choosing the entering color of the integration. The weights count genuine routes in these examples, since the initial pairs are the actual preceding digits.

## 4. Finite tests

The [program](walk_words.cpp) follows the shifted tiles downwards. Each parent emits a site of color \(3-c\), followed by a site of color \(c\) only for a double. This visits every possible offset exactly once. For the run starting at 1 it suffices to visit the first three positive top sites. Prefix sums at each layer can be accumulated in the visit order. Only a stack proportional to the height is needed.

At height 42 the [classical calculation](data/walk_words.csv) uses the threshold \(301\,959\). In the reachable interval \(9\,983\,349\) out of \(48\,864\,152\) sites pass, or \(20.43\%\). Among paths \(3\,436\,313\,793\,084\) out of \(4\,398\,046\,511\,104\) pass, or \(78.13\%\). The test is independent of the starting index. If the start is known one can instead use the exact endpoint multiplicity, which the table also compares at the same threshold.

The [full-language calculation](data/walk_all.csv) branches over both integration colors. At height 17 it checks \(258\,280\,326\) possible shortest strings. Exactly \(90\,706\,814\) pass the threshold 166. The maximum score is \(5\,168=2F_{18}\).

The Python verifier reconstructs all \(59\,048\) shortest strings through height nine, checking minimality and computing the score in two ways. One uses the observed digits only. The other propagates paths across three entire shifted tiles starting from each possible preceding pair. The verifier also reads \(1\,044\) classical sites through height twelve and checks every row against the Fibonacci bounds. There are 840 local checks of the induction, including the initial cases. For the inductive checks it suffices by linearity to use \(M=2\) and integer values \(L,x,y,z\). Indeed at \(M=1\) the vertices are half-integral. In class \(A\) the square \(0\le y,z\le L\) is clipped by \(y+z\le1\), changing form only at \(L=1/2\) in the interior. In class \(B\) the slices are boxes. In class \(C\) the square for \(x,y\) is clipped by \(x+y\le1+L\), with moving vertices \((1,L),(L,1)\). All slice vertices vary affinely between those breakpoints and the endpoints.

These results distinguish two ways of choosing a marked site. The ordinary half-density problem for \(K=1W\) remains open.
