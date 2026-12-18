# Endpoint information when every color is prescribed

18 December 2026 · Proposed proof with integer certificates for review

Start at a marked site of a smooth row. At each integration take either the first site \(S(i)\) of the run made from the current digit, or the site \(P(i)=S(i)-1\) immediately to its left. The choices are independent and fair. **Fix the entire integration column before walking.** This includes the classical word \(W=22112122\ldots\) from any positive site, with \(S(i)\) the sum of its first \(i\) digits.

Use bits throughout. Write \(\pi_N^f\) for the law of the site \(X_N\) after \(N\) steps, specified relative to the ordinary cut \(S^N(i)\). The parameter \(f\) is the list of colors of the successive runs along the ordinary cuts \(i,S(i),S^2(i),\ldots\). Put \(H_N(f)=H(\pi_N^f)\). An outcome has information
\[
           I_N=-\log_2\pi_N^f(X_N)=N-\log_2 m_N^f(X_N),
\]
where \(m_N^f(x)\) counts paths to \(x\).

**Theorem 1.** Use
\[
       L=\frac{143425262}{2^{28}},\qquad U=\frac{143657439}{2^{28}} .
\]
For every column and every \(N\ge18\),
\[
 \begin{aligned}
    L(N-18)-0.21 &\le H_N(f)-H_{18}(f)
                       \le U(N-18)+0.21,\\
    10.02599 &\le H_{18}(f)\le 11.05282 .
 \end{aligned}                                                     \tag{1}
\]
For each \(\epsilon>0\) there are positive \(C,c\), independent of the column and starting row, such that
\[
       \Pr_f\{ I_N/N\notin[L-\epsilon,U+\epsilon]\}\le C e^{-cN}.
                                                                    \tag{2}
\]
In particular, for every fixed column the almost sure lower and upper information rates lie between **0.53430 and 0.53517 bits**. The log path counts divided by \(N\) have rates in \([1-U,1-L]\). The result applies to columns that depend on \(N\) in (1)–(2), including arbitrary deterministic choices. We do not prove existence of a rate for the particular list in \(W\).

The [random column](walk_information.md) has a single typical rate near \(0.53474\) bits. That fact on its own gives no bounds on the exceptional columns. The [horizontal consequence](walk_offsets.md) of (2) concerns every possible limiting law of endpoint rays.

## 1. The loss of information about the first choice

Let \(Y_t\) be the remaining ordinary color list at the site actually visited at time \(t\). It starts at \(Y_0=f\) and has transition
\[
        Q u(c v)=\tfrac12\{u(v)+u(g_{3-c}^{-1}v)\},\qquad
        g_a(c v)=(3-c)g_c^a v .
\]
Indeed \(g_a\) advances the mark through digit \(a\), and the move to \(P\) undoes the digit \(3-c\). The [gap recursion](walk_information.md#1-two-descriptions-of-the-outcome) shows that the endpoint law depends only on \(f\), even if the starting row is given. Its dependence for \(N\ge1\) uses just \(N-1\) colors.

Write \(H_0=0\), and define
\[
    \gamma_n=H_n-H_{n-1},\qquad
    \psi_n=H_n-QH_{n-1}=I(\text{first side}\,;\,X_n).
\]
Here mutual information is for fixed \(f\), and conditioning on a first step allows translation of the new coordinate origin. The Markov property of the positions in the fixed column gives \(1=\psi_1\ge\psi_2\ge\cdots\ge0\). Write \(\psi\) for the limit.

We need an effective estimate for the whole drop still to come. At depth \(n\) label each site \(i\) in the reachable interval by the pair \(a_i=(x_i,y_i)\) of counts according as the first move was left or right. Put \(M_i=x_i+y_i\), \(p_i=x_i/M_i\), and
\[
 \begin{aligned}
  F(x,y)&=(x+y)\log_2(x+y)-x\log_2 x-y\log_2 y ,\\
  J(a,b)&=F(a+b)-F(a)-F(b),\\
  D_n(f)&=2^{-n}\!\!\sum_{i<j\le i+2} J(a_i,a_j) .
 \end{aligned}
\]
Use zero for \(0\log_2 0\). In the expression for \(J\), \(F\) acts on a vector of two counts. With Fibonacci numbers \(F_1=F_2=1\) we claim
\[
           0\le\psi_n-\psi\le D_n\le 6 F_{n+1}/2^n .                \tag{3}
\]

For the middle inequality, run any number of additional steps. Each output mixes contributions from at most three consecutive sites. Sites at distance at least three remain separated by at least three, since every three consecutive digits have sum at least four. Given source site \(i\), any output takes a proportion of its mass with **unchanged** posterior \(p_i\) of the first side. The entropy increase on mixing is the Jensen gap for the convex function equal to minus the binary entropy. Here a gap is the weighted sum of function values minus the total weight times the function at the weighted mean.

The gap for each output is bounded by the sum of the two-source gaps at that output. Moreover the gaps of a particular pair summed over outputs are at most the gap for mixing their full masses. To see both assertions, approximate the convex function uniformly on \([0,1]\) by piecewise linear interpolation. It suffices to check an affine function and a hinge \((p-s)_+\), since the hinge coefficients are nonnegative. For masses \(w_i\) the hinge gap is
\[
        \min\left(\sum_i w_i(p_i-s)_+,\ \sum_i w_i(s-p_i)_+\right).
\]
The minimum of the two sums is at most the sum of the pairwise minima across opposite sides of \(s\). Conversely for a given pair, summing its minima over outputs is bounded by the minimum of the two totals. Taking limits and using \(w_i=M_i/2^n\) before splitting proves the claim for any number of further steps.

Finally \(p_i\) decreases weakly with the site index. Initially the posteriors are \(1,0\), and each subsequent site averages ordered predecessor sets, which can share an endpoint. The information gained about a binary label by distinguishing two sites of posteriors \(p_i,p_j\) is at most \(|p_i-p_j|\) bits. Generate the label by comparing an independent uniform number in \([0,1]\) with the appropriate posterior. Revealing the number too gives information only between the two thresholds, at most one bit there. Thus \(J(a_i,a_j)\le(M_i+M_j)|p_i-p_j|\). At distances one and two the absolute differences sum to at most \(1+2\) by telescoping. The [sharp multiplicity bound](walk_words.md) gives \(M_i\le F_{n+1}\), proving (3). In particular \(\psi\) is continuous with exponentially decreasing variation.

## 2. Turning finite estimates into bounds for all durations

Two useful identities hold before imposing any stationarity. For \(N\ge1\),
\[
       0\le H_N-\sum_{i=0}^{N-1}Q^i\psi\le\log_2 3 .                 \tag{4}
\]
In fact \(H_{N+j}-Q^N H_j=\sum_{i<N}Q^i\psi_{N+j-i}\) by cancellation. Subtract this from \(H_N\) to get \(H(X_N\mid X_{N+j})\), bounded by separation. Now let \(j\) tend to infinity.

There is a sharper comparison for the increase after time \(m\). Write
\[
                r^-=\gamma_{m+1}-D_{m+1},\qquad
                r^+=\gamma_{m+1}.
\]
Then
\[
       \sum_{i=0}^{k-1}Q^i r^-\le H_{m+k}-H_m
                              \le\sum_{i=0}^{k-1}Q^i r^+ .          \tag{5}
\]
For a direct proof put \(\delta_j=\psi_j-\psi_{j+1}=Q\gamma_j-\gamma_{j+1}\ge0\). The difference between the right side and the middle of (5) is
\[
          \sum_{i=0}^{k-2} Q^i\!
                    \sum_{j=m+1}^{m+k-1-i}\delta_j .
\]
Each inner sum is at most \(D_{m+1}\) by (3).

Both rewards in (5) use just \(m\) colors. For any real functions \(V^\pm\) on the first \(h\ge m\) colors, it suffices to check
\[
   r^-+QV^--V^-\ge L,\qquad r^++QV^+-V^+\le U                       \tag{6}
\]
on every list of length \(h+1\). Applying \(Q^i\) and summing gives a lower bound \(kL-\operatorname{osc}V^-\) and upper bound \(kU+\operatorname{osc}V^+\) in (5). Here oscillation means maximum minus minimum.

## 3. Integer certificates

The [enumerator](walk_limits.cpp) encodes the colors minus one with earliest bit least significant. Start with the two first-side populations on the two sites of the first step. Store the letters on the reachable interval excluding its rightmost endpoint. For the next step every population sends one copy to each of two consecutive positions. The stored letters are the successive spacings between the starts of the pairs. To replace the letters, integrate them using the ordinary color at the **right** cut to fix the orientation and prepend one letter opposite the leftmost run. This is an exhaustive binary tree. Just before the last step let \(b_i\) be the total count at a site. Then
\[
       \gamma_{m+1}=1-2^{-m-1}\sum_{i:\,\text{spacing }1}F(b_i,b_{i+1}).
\]
Indeed every merged site loses exactly that conditional information about its two predecessors. For (3) one uses the two populations **after** that step.

The [logarithm routine](walk_bits.hpp) encloses \(\log_2 j\) at scale \(2^{40}\) by repeated squaring with outward rounding. Take the maximum interval width \(\Delta\) in real units through \(2F_{m+2}\). Using lower endpoints gives absolute error at most \((x+y)\Delta\) for \(F(x,y)\), since the positive and negative terms each have total coefficient \(x+y\). For \(J\) this doubles, and each site has at most four partners. Thus \(D_{m+1}\) costs at most \(8\Delta\). In the last-step formula each old count enters at most twice, so the cost for \(\gamma_{m+1}\) is at most \(\Delta\). Subtract \(9\Delta\) below and add \(\Delta\) above, rounding the results outwards at scale \(2^{28}\). Call these rewards \(R^\pm\).

For the [iteration table](data/walk_dual.csv), initialize two potentials \(v_0^\pm=0\). At state \(w\) of length \(h\) compute
\[
 \begin{aligned}
  v_{t+1}^-(w)&=R^-(w)+\min_{a=1,2}\lfloor Qv_t^-(w a)\rfloor_*,\\
  v_{t+1}^+(w)&=R^+(w)+\max_{a=1,2}\lceil Qv_t^+(w a)\rceil_* .
 \end{aligned}
\]
Round to the same grid. The two successor indices for each extension use the [inverse permutations](walk_inverse.hpp). In row \(t+1\), the minimum of \(v_{t+1}^--v_t^-\) and maximum of \(v_{t+1}^+-v_t^+\) certify (6) with potentials \(v_t^\pm\). Each row is valid on its own. The true unseen bit can be either value, even when it is correlated with the preceding colors. The code subtracts a constant from each potential to control the stored range, accounting for it in the differences.

If the row bounds are \(l_s,u_s\), both unnormalized potentials at time \(t\) lie in \([\sum_{s\le t}l_s,\sum_{s\le t}u_s]\) since \(v_t^-\le v_t^+\). At \(m=18,h=27\) the sum of the first 63 differences \(u_s-l_s\) is \(55570690/2^{28}<0.21\). Row 64, on \(134\,217\,728\) states with two extensions each, gives \(L,U\). This row uses lexicographic order. At height 26 the lexicographic and symmetry-based traversals agree on all 56 rounds, including the extremizers and sums. The [independent transport](walk_spread.cpp) bounds the initial term by evaluating \(n-2^{-n}\sum_i M_i\log_2 M_i\) over all lists through step 18. See the [extremal entropies](data/walk_spread.csv). This proves (1).

A second traversal stores lists in lexicographic order. It computes the inverse action on all lists ending in zero directly from the preceding level, using the fact that flipping the final bit commutes with both maps. It restores the original bit order for the reported witnesses. This provides a check on the lookup tables used for (6).

The [unoptimized averages](data/walk_limits.csv) simply apply successive powers of \(Q\) to the rewards. For comparison the [literal check](verify_walk_limits.py) builds the [eight-color profiles](data/walk_profiles.csv) using full entropies, decimal logarithms and vector merges. It fills inverse tables by advancing every list and reproduces all 48 rows at \((m,h)=(8,12)\) with unbounded integers. See the [reproduction guide](REPRODUCE.md) for the larger runs.

## 4. A pathwise comparison

Split \(N\) steps into \(b=\lceil N/d\rceil\) blocks of length \(d\), shortening the last as necessary. Let \(Z\) be the information of the entire chain of block endpoints, the sum of the conditional informations of successive endpoints. Each increment is between zero and the block length, since each path of that length has the same probability. Its conditional expectation given the past is the entropy for that length from the current list.

By conditioning on the final site and using separation backwards, the chain has at most \(3^{b-1}\) possibilities. Thus \(Z-I_N\ge0\) and
\[
          \Pr_f\{Z-I_N>(b-1)\log_2 3+t\}\le 2^{-t}.                 \tag{7}
\]
By (1) the sum of the conditional expectations lies between \(NL-O(b)\) and \(NU+O(b)\), including short blocks by the trivial entropy bounds. Apply the bounded martingale differences inequality to \(Z\) minus that sum. The sum of squared increment bounds is at most \(Nd\). First choose \(d\) large compared with \(1/\epsilon\), then take \(t=\epsilon N/4\) in (7). This proves (2), adjusting the constant at bounded \(N\).

More precisely, for \(t>0\),
\[
 \Pr_f\left\{\left|I_N-\sum_{j<N}\psi(Y_j)\right|>
                       b\log_2 3+2t\right\}
           \le 2\exp\left(-\frac{t^2}{2Nd}\right)+2^{-t}.            \tag{8}
\]
Subtract the actual sum of \(\psi\) on each block from that block's information. By (4) the conditional expectation of the difference is between zero and \(\log_2 3\). Its conditional range has length at most twice the block length, giving the displayed exponential by the conditional Hoeffding inequality. Finish with (7). This also proves an almost sure difference \(o(N)\) by taking fixed large \(d\) for each rational tolerance and applying Borel–Cantelli. The [stationary calculation](walk_stationary.md) identifies the possible limiting means of this observable.

In particular the typical sites for a prescribed column can be covered by \(2^{N(U+\epsilon)}\) sites with exponentially small exceptional probability. Conversely any set of at most \(2^{N(L-2\epsilon)}\) sites has exponentially small probability. These estimates concern the walk's sampling weights. They leave ordinary digit frequencies open.
