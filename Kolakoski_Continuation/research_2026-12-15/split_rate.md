# Separating two lists and testing a biased frequency

17 December 2026 · Proposed proof for review

Write \(W=221121\ldots,\ K=1W\), \(S(n)=\sum_{j<n}W_j\) and let
\[
         \Theta(p)=\big(S^j(p)\bmod2\big)_{j\ge0},\qquad
         \theta_h(p)=\Theta(p)[0:h].
\]
Use **positive** indices to define
\[
    p_h=\min\{p:\exists\,1\le t<p,\ 
              \theta_h(t)=\theta_h(p),\
              S^h(t)\not\equiv S^h(p)\pmod2\},\qquad
    \eta=\liminf_{h\to\infty}\frac{\log p_h}{h}.
\]
Use infinity for an empty minimum. The requirement of a difference on the **next** bit distinguishes \(p_h\) from the [first collision](height_returns.md) \(v_h\). A single exact infinite coincidence would bound \(v_h\) forever. It would never count toward \(p_h\).

Let \(C(N)\) be the greatest length of two complementary words contained in \(W[0:N]\). Put
\[
     \omega=\limsup_N \frac{\log(1+C(N))}{\log N}.
\]
Write \(u,v\) for uniform lower and upper growth bases for the length of a seed-2 expansion through \(h\) integrations, so that this length is between \(c u^h\) and \(C v^h\) with absolute \(c,C>0\) and \(1<u\le v\). The [finite growth calculation](growth.md) supplies
\[
                       u=1.499984389662743,\qquad v=1.500015600271525.
\]

**Theorem.** The exponent \(\omega\) is unchanged for equal words at an odd displacement. We have
\[
   \boxed{\quad
   \frac{\log u}{\log v+\eta}\ \le\ \omega\ \le\
                 \min\left(1,\frac{\log v}{\log u+\eta}\right).
          \quad}                                                     \tag{1}
\]
Infinite \(\eta\) gives zero. For every real \(r\ne3/2\), set
\[
             E_r(N)=\max_{0\le i\le N}|S(i)-ri|.
\]
Then, simultaneously for all such slopes,
\[
              E_r(N)\ \ge\ \tfrac12|r-3/2|\, C(N).                 \tag{2}
\]
The power exponent consequence applies also to \(K\).

Here are two specific implications.

* If \(\eta\le(\log2)/2\), then at every fixed noncentral slope
  \[
             \limsup_N\frac{\log(1+E_r(N))}{\log N}>0.53913 .
  \]
  Thus a frequency estimated with \(N^{1/2+o(1)}\) absolute counting error would have to be half. The same implication holds if the first collision \(v_h\) tends to infinity and \(\liminf h^{-1}\log v_h\le(\log2)/2\).
* Conversely if a noncentral mean has that square-root exponent or better, then every sufficiently late split requires
  \[
                       p_h>(1.49995317)^h .
  \]
  More precisely \(\liminf p_h^{1/h}\ge u^2/v\). This includes the situation in which some other pairs of lists agree forever.

No asymptotic bound of the first kind on \(p_h\) or \(v_h\) is assumed in the proof of (1)–(2). The exponent \((\log2)/2\) is a test value. A probabilistic model for the parity lists is unnecessary, and the finite data do not establish that test.

## 1. From a single split to long complementary words

Take \(1\le t<p=p_h\) as in the definition. Start with the empty word at each gap. Integrate \(h\) times. At each step include the one extra site on each side of the image. Starting from a gap at \(i\) the extra sites are the last digit of run \(i-1\) and the first of run \(i\). At later steps the new sites are of the opposite colors to the neighboring image runs. The two copies agree at each step. Indeed the parities at their internal reference cuts agree for each of the \(h\) integrations, and the common portion to the left of the cut then gives the same starting color. The reference cuts remain at \(S^j(t), S^j(p)\). The left index remains positive since \(S(a)-1\ge a\) for \(a\ge1\).

After the first step each word contains a 2. Consequently the common length is at least \(c u^{h-1}\) for \(h\ge1\). Its copies have **odd** displacement \(S^h(p)-S^h(t)\). Integrate once more, using complete runs, to give a complementary pair of at least the same length. The right endpoint of the later word before this last integration is at most \(S^h(p+3)\), since \(S(a+3)\ge S(a)+4\) keeps a margin of three under right padding. Thus the later endpoint after integration is at most \(C(p+3)v^{h+1}\). Along a subsequence attaining finite \(\eta\), this proves the lower bound in (1). For infinite \(\eta\) it is automatic.

For any complementary pair of length \(l\), the digit means add to 3. At least one differs from \(r\) by at least \(|r-3/2|\), and the discrepancy of that word is a difference of two prefix errors. This proves (2).

## 2. Recovering a split

An odd-displacement match of length \(l\) supplies complementary words of length at least \(l\) by one integration, inside a prefix of at most twice the length. A complementary pair of length \(l\ge5\) gives equal trimmed derivatives of length at least \((l-2)/2\) at positions of opposite parity in the parent row. The comparison is [exact at the endpoints](opposite_words.md). Thus the two exponents agree.

Take equal words at odd displacement inside the prefix of length \(N\), of length \(l\to\infty\) and height \(h\). At the singleton or gap left by the trimmed derivatives, the two terminal cuts \(t<p\) have identical lists through \(h\) colors. Their displacement in the original copies is \(S^h(p)-S^h(t)\). To see this directly, corresponding retained runs have the same colors at their starts and the same offsets from the beginnings of the two words. A discarded singleton on the left moves both cuts by one. At an empty last derivative the cut is between the unequal digits. Retracing the cuts gives equality at each of the \(h\) parities and the indicated displacement, as in [the collision argument](first_collisions.md). The later cut \(S^h(p)\) lies inside the later copy.

When \(t=0\) the terminal cannot be a gap since no word in \(W\) supplies a left flank at zero. The two terminal digits agree. Advance both cuts one site. Reading that same digit permutes the phase list, preserving both the shared initial \(h\) bits and disagreement at bit \(h+1\), by the triangular update in [the finite-key description](finite_keys.md). Thus in either case \(p_h\le p+1\).

By the [prefix and padded-word estimates](height_returns.md#consequences-for-ordinary-lengths) we have
\[
                 l\le C'v^h,\qquad
                 N\ge S^h(p)\ge c' p u^h .
\]
In particular \(h\to\infty\), and \(p\ge p_h/2\). These estimates give the upper bound in (1), also for infinite \(\eta\). If the lengths in question stay bounded the conclusion follows from §1.

If \(v_h\to\infty\) then no two positive lists agree forever. Each minimizing pair at \(v_h\) eventually splits, say at depth \(j\ge h\). Then \(p_j\le v_h\), giving \(\eta\le\liminf h^{-1}\log v_h\). The opposite inequality always holds since \(v_h\le p_h\). This proves the assertion involving the easier first-collision search.

## 3. Measuring separation in a finite prefix

For \(M\ge2\), let \(d(M)\) be the largest common initial length of two **distinct** infinite lists among positions \(1,\ldots,M\). Then
\[
             d(M)=\max\{h:p_h\le M\}.
\]
A finite-depth witness with a differing next bit certifies that the two infinite lists are distinct. To certify an upper bound on \(d(M)\) it suffices that at the next tested depth **all** \(M\) prefixes are different.

Let \(A(M)\) be the number of different infinite lists there and \(\tau=\limsup \log A(M)/\log M\). If \(\tau>0\) then
\[
              \eta\le \frac{\log2}{\tau},\qquad
              \omega\ge\frac{\tau\log u}{\log2+\tau\log v}.          \tag{3}
\]
Indeed \(A(M)\le 2^{d(M)+1}\), and along the subsequence witnessing \(\tau\), \(d(M)\to\infty\). Use \(p_{d(M)}\le M\) and (1). A [bound by counting ordinary words](prefix_types.md) gives a second inequality \(\omega\ge \min\{\log u/\log v,\tau/(1+d_W)\}\ge\tau/(1+d)\) with the numerical growth bases above. It avoids even the small numerical spread between \(u\) and \(v\) at \(\tau=1\).

The computed implications use \(\log u/(\log v+\tfrac12\log2)>0.53913\) and \(u^2/v>1.49995317\). The first is equivalently \(u^{200000}>v^{107826}2^{53913}\), an integer test after clearing denominators.
