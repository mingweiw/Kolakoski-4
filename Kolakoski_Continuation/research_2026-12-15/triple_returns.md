# How close can three equal blocks start?

17 December 2026 · Proposed proof with finite inputs

Write \(K=122112\ldots,\ W=221121\ldots\), so \(K=1W\). Three copies of a length-\(n\) word begin at \(x,x+a,x+p\), with \(0<a<p\). The **span** \(p\) is measured between the outer starts. The enclosing string has length \(p+n\).

**Result.** Subject to the finite checks below, the largest \(n\le 10^{9361}\) for which three copies can have span at most \(50n\) is **105,228**. This holds separately for \(K\), for \(W\), and for the full smooth language. For \(W\), one example has
\[
   x=3\,234\,507\,896\,193\,233,\qquad a=4\,171\,563,\qquad p=4\,919\,783.
\]
Add one to \(x\) for \(K\). Indexing starts at zero. This example also attains the minimum span for its length. The [finite analysis](triple_spans.md) gives the other cutoffs, including 371,402 for span at most \(100n\) through \(10^{3495}\) in the full smooth language.

## 1. A finite description of a match

A smooth word on \(1,2\) has no run of three equal letters in it or in any trimmed derivative. The derivative reads the run lengths, omitting exposed singleton runs. Every smooth word has a two-sided smooth extension by the [endpoint argument](smooth_squares.md), and every factor of the two classical words is smooth.

Differentiate the common word as long as the next derivative is nonempty, stopping at a singleton or the unequal pair \(12\) or \(21\). These are the only possibilities. Let \(j\) be the number of steps. View the three copies in one smooth row, with its sequence of run rows. At each step the retained runs of each copy are complete runs of the row. Their starting indices are distinct, in the original order, because the original starts are the images of the retained starts shifted left by one common flag in \(\{0,1\}\).

Measure the final three starts in the top row relative to the first, writing them \(0,f,d\). Write \(v\) for the \(d+1\) digits from the first through the last start. In particular \(v_0=v_f=v_d\). At a cut in this row record \(j\) colors, one per integration down to the original row, by always tracking the ordinary image of the cut. Integration \(E_c(z)\) outputs \(z_i\) copies of the color starting at \(c\) and alternating thereafter. A color is stored as 0 for 1 and 1 for 2, low bit first.

**The three color lists are equal.** Begin at the cut before the common top word. If the tracked cut has offset \(r\) in the current common word \(z\), its image has offset
\[
                   l+\sum_{i<r}z_i
\]
in the child, where \(l\) is its discarded left singleton flag. Thus all three offsets stay equal and are inside the copies. The next run colors at the tracked cuts agree. In particular after all \(j\) integrations the two gaps \(a,p-a\) are the lengths of the ordinary images of \(v[0:f]\) and \(v[f:d]\) using the common list. Every intermediate gap **before** an integration is even. This follows from alternation of run colors. Conversely that parity condition on the two gaps at each step gives equal entering lists.

Here is a construction from such a driver and a color list. Use a singleton as the common seed. Also allow the unequal pair whenever
\[
       v_1=v_{f+1}=3-v_0,\qquad v\,(3-v_0)\text{ is smooth}.
\]
For the pair take the extended driver ending with this additional digit. At each lift integrate the whole current factor, with first color chosen to give the prescribed entering color at the tracked cut. Put one **opposite** letter before the first run and one opposite letter after the last. These two guards ensure that the trimmed derivative is exactly the preceding factor.

The three enlarged copies agree. At a step the three image cores agree by alternation and parity. Their immediate predecessors agree since they have the color opposite to the first run, and their immediate successors agree for the same reason at the right end. At an outer edge these letters are precisely the guards we added. Repeating this construction preserves the gaps between the tracked cuts as gaps between the starts of the enlarged copies.

**Why this gives an upper bound too.** Start in the actual run rows of the original match. Each child copy consists of the image of its retained word with at most one extra letter on either side. Enlarging by both guards therefore contains it. If an enlarged copy already contains the actual one at an offset, the offset is the same in all three, and the offset passes through equal initial strings at the next integration. Including both new guards still covers either trim. This proves containment by induction. The color and length of each enlarged string are determined by the original seed and tracked list alone. The pair option, when allowed, contains the singleton with the same left margin at every step. Consequently keeping only the longer option is exact. Shortening its three copies gives every smaller length with these gaps.

## 2. How many steps are necessary?

Let
\[
 \ell=1.499984389662743,\quad u=1.500015600271525,\quad
 Y=6.663905,\quad X=1007.191875 .
\]
All decimal constants in inequalities are exact rationals.

For the two seed options, varying the color lists at the tracked cut is equivalent to varying the successive first colors at the outer left end. At each stage the offset is already known and the conversion just flips one bit when the offset is odd. Use the guarded [pair](data/strong_hist.csv.gz) and [singleton](data/single_hist.csv.gz) length histograms. The [checker](verify_triples.py) confirms \(2^{j+1}\) words for each type through \(j=30\), and verifies
\[
  n\le Yu^j,\qquad \max_{j\le23}n\le 74\,437,\qquad
  \max_{j\le30}n\le 1\,272\,567
\]
over these levels. The second and third maxima here are over the guarded words without imposing any return constraint.

For the remaining steps, surround the first copy at level 30 by a segment of length \(1\,272\,573\) containing at least three spare sites at either end. In a smooth row three sites expand to at least four. Thus, even after paying for a guard, these spare sites persist in the complete images. For this starting length the all-depth [interval calculation](interval_bounds.py) gives an upper bound
\[
         (1\,278\,209\,429\,659/10^6)\,u^r
\]
after \(r\) further integrations. Its prefactor is below \(Yu^{30}\). Hence \(n\le Yu^j\) at every depth. In particular \(n\ge74\,438\) requires \(j\ge24\).

## 3. Excluding long drivers

For \(d>1024\) and \(j\ge24\), the even number \(d\) is at least 1026. It is enough to bound the image of the first 1026 letters. Denote by \(L_i(z)\) the length of the complete \(i\)-fold image of \(z\), with arbitrary specified colors.

**Finite input.** For every smooth driver \(z\),
\[
      990\cdot3^{17}|z|-1000\cdot2^{17}L_{17}(z)
           \ \le\ 532\,729\,814\,330 .                              \tag{1}
\]
Here is how to verify the finite implication. Charge a letter by its contribution to the left side using the current colors. These charges add exactly since the decoder passes the outgoing colors to the next digit. Remove a shortest nonempty prefix with nonpositive charge whenever there is one, updating the colors. What remains is empty or has strictly positive charge at every nonempty prefix. Deletion can only increase the score. The [search](image_charge.cpp) takes all \(2^{16}\) entering lists up to a final complement and both possible starting digits. It retains positive paths, checking the first eleven no-triple tests with [the finite recognizer](positive.hpp). This can include extra words and contains all smooth paths. The final complement does not affect any prefix length. The [completed row](data/image_charge.csv) has 781,031,961 visits, 763,891,510 positive prefixes, maximum positive length 1,015 and the maximum charge in (1). No length cutoff is accepted as a proof. The frontier must become empty.

It follows that \(L_{17}\ge996\,705\) for length 1026. Apply the [all-depth interval bound](interval_bounds.md) starting at this height. For both this and the upper calculation in §2, the first steps use the height-28 **arbitrary interval** estimate
\[
 \left|2L_{i+1}-3L_i\right|
     \le (L_i+25\,151\,710)/8192 \qquad (i<28).
\]
From \(i=28\) use \(10\,356\,958\) in place of the additive numerator, since the intervals consist of complete height-28 tiles. Round each length bound out to the appropriate integer. From \(i=61\) use the two linear forms of the [growth proof](growth.md) as in the interval calculation. The worst lower bound across \(17\le i\le61\) and the infinite tail gives \(L_i\ge X\ell^i\) for all \(i\ge17\).

By rational bounds on the logarithms,
\[
 \ell^{19487}>u^{19486},\qquad X/Y>151.14 .
\]
For \(\rho=19486/19487\) we consequently have
\[
              p\ge X\ell^j\ge X(n/Y)^\rho>151.14\,n^\rho .          \tag{2}
\]
Thus a triple with \(n\ge74\,438\) and \(p\le kn\) must have \(d\le1024\) whenever \(n\le (151.14/k)^{19487}\). In particular \(k=50\) works through \(10^{9361}\). [The next paper](triple_spans.md) deals with every remaining case. The power in (2) is below one, so it does not by itself give an eventual linear lower bound.
