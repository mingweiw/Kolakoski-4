# An iterated-logarithm lower bound for the entropy of digit imbalance

17 December 2026 · Proposed proof for review

Let \(D(n)\) be the excess of twos over ones in the first \(n\) digits of either \(K=122112\ldots\) or \(W=221121\ldots\). Use the probability \(\nu(n)\) proportional to \(1/n\) on \(m\le n\le N\) and put \(Y=\log_2(N/m)\). In this note all logarithms use base two. Let \(J(n)\) denote the dyadic shell \((2^p,2^{p+1}]\) containing \(n\), with 1 in its own singleton, intersected with the sample. Write \(\log^* y\) for the number of successive logarithms needed to reach a value at most 1.

**Theorem.** For some absolute \(c>0\) and all sufficiently large \(Y\), the conditional Shannon entropy in bits satisfies
\[
                         H_\nu(D(n)\mid J(n))\ \ge\ c\log^* Y.       \tag{1}
\]
Thus even when the shell is known, the information needed to specify the imbalance grows. The same lower bound with a smaller constant applies to the unit-bin error for the count of twos with slope \(1/2\) and any intercept in each shell. Such a bin leaves at most two values of \(D\).

This is a very slow rate. The [qualitative result](entropy_lines.md) allows a free common slope. The rate here uses the exact factor \(3/2\) and its denominator.

## 1. A stronger statement by cost ranges

Assign arbitrary weights \(P_J(k)\ge0\) to the possible integer values \(k\) of \(D\) on each shell, of sum at most one on that shell. The information cost is \(I(n)=-\log P_{J(n)}(D(n))\), allowing infinity. For an integer \(T\) put \(R=2^{2^{16T}}\).

**Claim.** There are absolute \(T_0,\epsilon>0\) such that for all \(T\ge T_0\) and \(Y\ge R^8\),
\[
               E_\nu\big[\min(I,R)\mathbf1_{\{I>T\}}\big]
                                                        \ge\epsilon.       \tag{2}
\]
For example it is impossible for any choice of \(2^T\) favored imbalance values in each shell to cover more than \(1-\epsilon/R\) of all the mass. Apply (2) to uniform weights on those values.

To deduce (1), use the actual conditional bin probabilities. Start at \(T_0\) and put \(T_{j+1}=2^{2^{16T_j}}\). Sum (2) for all \(j\) with \(T_{j+1}^8\le Y\). At fixed \(I\) the sum of the integrands is at most \(3I\), by geometric growth up to \(I\) and at most one remaining contribution. The number of terms is at least a positive constant times \(\log^* Y\) eventually. Indeed \(\log^* T_{j+1}\le\log^* T_j+3\) at large \(T_j\), and taking the eighth power costs at most one further logarithm. Taking expectations proves the theorem.

## 2. Good intervals on many scales

Suppose (2) fails along a sequence \(T\to\infty\), \(Y\ge R^8\), in the sense that its left side is \(o(1)\). In particular
\[
          \nu\{I>a\}=o(1)/a\qquad(T\le a\le R)                    \tag{3}
\]
with a common numerator. Use the prefix sum \(S(n)=(3n+D(n))/2\) and \(q=3/2\). Both words integrate to themselves with their own initial color. Let \(\ell\) run over powers of two in \([R^{1/8},R^{1/4}]\), and set
\[
            L=2^\ell,\qquad h=32\ell,\qquad B=2^h.
\]
All small errors below are uniform over these scales unless we explicitly average them.

Select a shell uniformly among the complete shells with index
\[
             \log m+Y/4\le p\le\log m+Y/2 ,
\]
then a uniform integer start \(n\) in it. The site probabilities are comparable to \(1/(Yn)\). We will discard a proportion \(o(1)\) of starts. We record details of how physical sites are sampled because the iterated cuts are sparse.

### Removing large relative errors

Call a shell bad if somewhere on it \(|D(x)|>xR^{-1/3}\). We need this test on the sampled shells and the next \(h+2\) shells. If one of these shells with index \(p'\) is bad, there is a walk from 0 to an imbalance of absolute size at least \(M=2^{p'}R^{-1/3}\) by time \(2^{p'+1}\). As the steps are \(\pm1\), it visits at least \(M/2-O(1)\) distinct values of absolute size between \(M/2\) and \(M\). Their visit times are in \([M/2,2^{p'+1}]\), inside the original sample. In each of the \(O(1+\log R)\) shells met here at most \(2^R\) distinct values cost at most \(R\). Since \(p'\ge Y/4\), these account for \(o(M)\) of the visits. Thus sites of cost greater than \(R\) in this enlarged interval have total probability at least \(c_1 R^{-1/3}/Y\).

Any one physical site is in at most \(O(1+\log R)\) of these enlarged intervals as \(p'\) varies. It follows from (3) that the fraction of sampled shells that are bad or have a bad shell within the next \(h+2\) is
\[
                 O\big((h+3)R^{1/3}(1+\log R)\nu\{I>R\}\big)=o(1).
\]
Drop these shells. In every remaining one, for all its positions \(u\) and \(0\le i\le h\),
\[
                    S^i(u)=(1+o(1))q^i u .                        \tag{4}
\]
Indeed each step stays between its input and twice its input, with relative error \(O(R^{-1/3})\) from multiplication by \(q\). The product error is \(o(1)\) since \(h=O(R^{1/4})\).

### Controlling the lengths

Partition each sampled shell into consecutive groups of \(B\) starts. This fits exactly since \(p\gg h\). Drop the final group of each, so that also \(n+L\) is in the shell. Define
\[
   J_i(n)=[S^i(n),S^i(n+L)),\quad l_i(n)=|J_i(n)|,\quad
   e_i(n)=l_{i+1}(n)-q l_i(n).
\]
For every nonnegative site function \(f\) we have
\[
 E\left[\frac{1}{q^iL}\sum_{x\in J_i(n)}f(x)\right]\le C E_\nu f .       \tag{5}
\]
Here and below the expectation on the left can be restricted to any subset of the starts remaining so far, without renormalization. Each \(x\) is counted from at most \(L\) starts because \(S^i\) is strictly increasing. By (4) it is comparable to \(q^i n\), and all the images lie in the sample. This proves (5).

The discrepancy difference across \(J_i(n)\) is \(2e_i(n)\). As \(S^i(n+L)\le 2 S^i(n)\) by (4) and \(L/n=o(1)\), the interval meets at most two shells. On each there are at most \(2^{\ell/2}\) values costing at most \(\ell/2\). Between its endpoints the walk visits all intervening integers. Consequently
\[
          2|e_i(n)|\le 2\cdot 2^{\ell/2}+1+
                     \sum_{x\in J_i(n)}\mathbf1_{\{I(x)>\ell/2\}} .
\]
Use (5) and sum. The expectation of \(\sum_{i<h}|e_i(n)|/(q^iL)\) is
\(O(2^{-\ell/2}+h\nu\{I>\ell/2\})=o(1)\). Discard starts where the sum exceeds \(1/4\). Telescoping the lengths gives
\[
                     q^iL/2\le l_i(n)\le 2q^iL
                                       \qquad(0\le i\le h).         \tag{6}
\]

### Windows with a common reference

Use aligned cells of length \(2^{3h}\) of the form \((a2^{3h},(a+1)2^{3h}]\) on the integers. A group of \(B\) starts and their length-\(L\) intervals have image span at most \(2^i(B+L)\le 2^{2h+1}\) at step \(i\), since an integration at most doubles length. Discard groups if their images straddle a cell boundary at any step \(i<h\). For each such step, all sites of the corresponding intervals lie within \(2^{2h+1}\) of a boundary. In the physical shells under consideration the boundaries align with the shell endpoints since their exponents exceed \(3h\). Thus this neighborhood has harmonic probability \(O(2^{-h})\) there. By (5) and (6) the additional discarded fraction among the remaining starts is \(O(h2^{-h})\).

Finally discard any group retaining fewer than \(B/2\) starts. The total fraction lost is still \(o(1)\). Condition on retention. Within a group the selected start is uniform among the retained starts. Each \(J_i(n)\) is inside a known large cell \(V\) depending only on the group and \(i\), and this cell lies in a single shell.

Set \(s_i=\lfloor\log(q^i L)\rfloor-2\). Choose uniformly a starting point \(x\) for a window \(U=[x,x+2^{s_i})\) inside \(J_i(n)\), and choose \(y\) uniformly in \(U\). Each of \(x,y\) separately has law bounded by \(C'\nu\), by (5) and (6). Indeed each possible site has probability \(O(1/(Lq^i))\) for either choice at fixed \(n\). Conditioning on retention changes the bound by only a bounded factor.

## 3. Comparing entire histograms

Let \(p_U,p_V\) be the ordinary empirical distributions of \(D\) on the two windows. Regard them as vectors in \(\ell^2(\mathbb Z)\). Then
\[
                 \sum_\ell\frac1h\sum_{i<h} E\|p_U-p_V\|_2^2
                                                      \le C_2 .       \tag{7}
\]
Indeed take the function \(F(x)\) equal to the unit vector at \(D(x)\), on the union of complete physical shells met by the windows. We can use all shells of indices between \(\log m+Y/4-2\) and \(\log m+3Y/4\). Give each shell weight \(1/Y\) distributed uniformly, comparable to \(\nu\). Then \(\|F\|_{L^2}^2=O(1)\). Write \(P_s F\) for the aligned average in the length-\(2^s\) cell containing the site and \(B_s F\) for the forward average of the same length, wrapping inside each shell. No wrap is used on the selected windows. The left side of (7) is bounded by a constant times
\[
              \sum_\ell\frac1h\sum_{i<h}
                               \|(B_{s_i}-P_{3h})F\|_{L^2}^2 .
\]

For \(P_{s_i}-P_{3h}\) the squared norm sums orthogonal differences at levels from \(s_i+1\) to \(3h\), a subset of \([\ell-2,96\ell]\). These ranges overlap a bounded number of times since \(\ell\) runs over powers of two. For \(B_{s_i}-P_{s_i}\) use
\[
              \sum_s\|(B_s-P_s)F\|_{L^2}^2\le C_3\|F\|_{L^2}^2
\]
on each shell, the [sliding average inequality](log_spread.md#4-an-estimate-for-sliding-and-dyadic-averages) applied coordinate by coordinate. At a fixed \(\ell\) each \(s_i\) occurs at most twice and \(\sum_\ell 1/h\) is bounded. This proves (7).

There are at least \(c_2 2^{16T}\) choices of \(\ell\). Choose one with mean square in (7) at most \(C_4 2^{-16T}\), averaging uniformly over its \(h\) steps. Except with probability \(O(2^{-8T})\) we have
\[
                          \|p_U-p_V\|_2<2^{-4T}/20 .                \tag{8}
\]
Also, except with probability \(o(1/T)\), \(p_U\) has an atom at least \(2^{-2T}\). To see this, the probability of \(I(y)>T\) is \(o(1/T)\) by (3) and the sampling bound. In a window with all atoms smaller than \(2^{-2T}\), the probability at a random site of any of the at most \(2^T\) low-cost values in its shell is at most \(2^{-T}\).

An integer translate of a probability vector having an atom of size \(a\) differs from it in supremum norm by at least \(a^2/6\) whenever the translation is nonzero. Along successive multiples of that translation from the atom, a mass at most \(a/2\) occurs within \(\lceil2/a\rceil\) steps by total mass one. Telescope. Consequently (8) and the atom bound distinguish the correct translate of the smaller histogram from every other translate by least \(\ell^2\) distance to the larger one.

## 4. The integer record

In a fixed retained group read the length-\(L\) digit word at \(n\), then the \(h\) successive integers \(D(S^i(n))\), \(0\le i<h\). This record identifies \(n\). If the integers agree at two starts, their successive separations multiply by \(3/2\), forcing their original separation to be divisible by \(2^h=B\). The initial word takes at most \(9\ell+9\) bits of entropy by the [smooth-word count](log_spread.md#3-integer-information-forces-a-cost-on-the-physical-line). Before reading integer \(i\), all the digits in \(J_i(n)\) are known from the preceding entries. Each preceding integer gives the parity of its position, hence the color to start the next integration, for either convention. The values of \(D\) along the interval relative to its start are therefore known.

The random offset of \(U\) from the start of \(J_i(n)\) is uniform on a known set, independently of the next integer given the preceding entries and the group. The same holds for the offset of \(y\) inside \(U\). Use them as auxiliary randomness in bounding conditional entropy. The reference histogram \(p_V\) is known to the predictor since it is fixed by the group and \(i\). Predict the next integer by translating the relative histogram on \(U\) to minimize distance to \(p_V\), breaking ties deterministically. The preceding section shows that the mistake probability \(p\), averaged over steps and all selections, is \(o(1/T)\).

On a mistake it suffices to tell the value \(D(y)\), because its difference from the unknown integer is known. If \(I(y)\le3h+2\), charge the information cost \(I(y)\) using the weights for the known shell. Otherwise \(3h+2\) bits suffice, since \(D\) changes by one per site in the known cell of length \(2^{3h}\). Specify the choice with a binary flag. By the entropy inequality with these weights, or the chain rule with the flag, the conditional entropy per step averaged over the experiment is at most
\[
       H_b(p)+p+Tp+C'E_\nu[\min(I,R)\mathbf1_{\{I>T\}}]=o(1),
\]
where \(H_b\) is binary entropy in bits. We used \(3h+2\le R\) and the sampling bound on \(y\). The auxiliary randomness is independent given the past, so it has not reduced the conditional entropy being bounded.

In each retained group there are at least \(B/2\) equiprobable choices. The entropy chain rule gives
\[
                        h-1\le9\ell+9+h\,o(1),
\]
impossible for \(h=32\ell\). This proves (2) and hence (1).

## 5. Finite checks

The [histogram check](verify_error_bins.py) includes elementary tests of the bin-crossing argument. The [averaging check](verify_spread.py) tests the top word encoding. For the vector norm identities, uniqueness of translations under small perturbations and prediction with corrections on both words, run

~~~sh
python3 -B verify_entropy_rate.py --extended
~~~

The check uses shorter records and smaller reference intervals than the asymptotic argument. The scale selection and the vanishing of the mistake cost are analytic.
