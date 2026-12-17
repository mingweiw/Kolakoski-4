# What distinct phases alone imply about recurrence

15 December 2026

Write \(W=221121\ldots\), \(S(p)=\sum_{i<p}W_i\) and let \(\theta_h(p)\) be the \(h\) colors at the successive input cuts \(S^j(p)\), with \(0\le j<h\). Define
\[
       F(T,h)=|\{\theta_h(p):3\le p<T\}|.
\]
The seed digit is ignored. Unlike a mean collision count, this statistic charges each list just once. Let \(N_z(M)\) count occurrences of \(z\) wholly inside \(W[0:M)\), allowing overlaps.

## A finite inequality

Given a smooth word \(z\), let \(m=1+H(z)\), using the height in [the cut lemma](coverage.md). For every \(r\ge1\) with \(rm\le h\) and \(T\ge4\),
\[
  \boxed{\displaystyle
   r\,N_z\big(S^{rm}(T+3)\big)
             \ge F(T,h)-2^h(1-2^{-m})^r .}                     \tag{1}
\]
This holds simultaneously for every smooth word of that height. It does not assert that every occurring list has the same multiplicity.

Indeed write the required terminal digit followed by the \(m-1\) entering colors of \(z\), choosing either digit in the empty case. If this block occurs at index \(j\) of \(\theta_h(p)\) then \(q=S^{j+1}(p)\) has precisely that terminal digit and the required colors. This follows from \(W[S(p)]=\theta_1(p)_0\) and the deletion of the first color on passing to \(S(p)\). Use the block positions \(0,m,\ldots,(r-1)m\). At most \(2^h(1-2^{-m})^r\) possible lists miss the block at every one of these disjoint positions.

Choose one driver for each remaining list and one successful block position for that driver. Three letters fit on either side of the forced terminal interval before the driver endpoint \(S^{j+1}(T+3)\), since \(q\ge3\) and \(S\) increases by at least one per step. Thus the word occurs by \(S^{j+m}(T+3)\). For a fixed \(j\), different drivers give different terminal cuts and hence distinct occurrences. Summing over the \(r\) positions proves (1).

## Consequences with different quantifiers

1. If along any unbounded sequence of heights, at any finite driver lengths \(T_h\),
   \(\log F(T_h,h)=h\log2-o(h)\), then **every smooth word occurs infinitely often**. Take \(r=\lfloor h/m\rfloor\) in (1).
2. If \(F(2^h,h)\ge\delta\,2^h\) for all sufficiently large \(h\), with \(\delta>0\), then **every smooth word has strictly positive lower ordinary frequency**. Fix \(r\) large enough for \((1-2^{-m})^r\le\delta/2\). Since \(S^{rm}(2^h+3)\le 2^{rm}(2^h+3)\), the resulting bound on the count holds by a fixed multiple of \(2^h\). Consecutive dyadic scales have bounded ratio, so monotonicity gives the assertion for all endpoints. If the hypothesis only holds infinitely often, we get positive upper frequency for each word.
3. If \(\log F(2^h,h)=h\log2-o(h)\) for **all** sufficiently large heights, then \(N_z(M)=M^{1-o(1)}\) for each fixed \(z\). Use \(r=\lfloor\epsilon h/m\rfloor\) for any fixed \(0<\epsilon<1\). The right side of (1) is \(2^{h-o(h)}\), while the tested endpoint is at most \(2^{(1+\epsilon)h+1}\). Taking \(h=\lfloor(\log_2 M-1)/(1+\epsilon)\rfloor\) and then letting \(\epsilon\downarrow0\) gives the claimed rate.

All of these occurrence conclusions transfer to \(K=1W\). For convergence to the specified canonical frequencies, see the separate [phase distribution equivalences](phase_frequencies.md). A positive lower bound on the number of distinct lists does not establish equidistribution.

There is an exact whole-orbit interpretation of the first criterion. The exponential growth rate of \(\sup_T F(T,h)\) exists and equals \(b(0)\) in [the restricted pressure formula](classical_complexity.md). Indeed deleting three initial positions and ignoring the seed change counts by at most an additive three and a factor two. The total number of keys lies between \(|\mathcal B_h|\) and \(1+\sum_{j\le h}|\mathcal B_j|\) by the first visit to 2. Hence full occurrence is equivalent to this rate being \(\log2\).

## A second bound for a fixed prefix

If \(L=2^h-F(T,h)\), taking just \(j=0\) gives
\[
               N_z(S^m(T+3))\ge 2^{h-m}-L\quad (m\le h).       \tag{2}
\]
For an empty terminal we may use both choices of first color, gaining a factor two in the first term. An alternative bound uses the actual digits at the driver cuts. If \(L'\) is the number of missing digit-and-color keys, for \(k=H(z)\le h\) there are at least
\[
                   2^{h-k}-L'
\]
occurrences by \(S^k(T+3)\), since there are \(2^{h-k}\) choices of the unused suffix of the key for each prescribed digit. Either missing count is available from [the finite search](data/coverage_scans.csv), with \(T=\text{driver}-8\) in the first row for each \(N\). In the special prefixes of that search the more precise [multiplicity projection](prefix_law.md) can use all repetitions and all the lower-level children.

[The accompanying checks](phase_coverage.py) evaluate these bounds against ordinary finite prefixes, and verify the two permutation actions and the endpoint identities used in the phase reconstruction.
