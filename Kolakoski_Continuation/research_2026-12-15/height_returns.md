# The first repeat at a given derivative height

15–16 December 2026

This note connects the [initial non-repetitive complexity](first_collisions.md) to collisions of binary phase lists. Write \(W=221121\ldots\), \(S(x)=\sum_{i<x}W_i\), \(P(x)=\max(0,S(x)-1)\), \(R(x)=S(x)+1\), and \(\theta_h(x)=(S^j(x)\bmod 2)_{0\le j<h}\). Write \(\Theta(x)\) for the infinite list.

Let \(H(w)\) be the number of trimmed run derivatives up to the first singleton or empty word. For \(h\ge1\) define
\[
 \begin{aligned}
 v_h&=\min\{p:\exists\ 1\le t<p,\quad\theta_h(t)=\theta_h(p)\},\\
 B_h&=\min\{b:\exists\ a<b,\ n\ge1,\quad W[a:a+n]=W[b:b+n],\
                                    H(W[a:a+n])\ge h\}.
 \end{aligned}
\]
Thus \(v_h\) ignores the digit and begins at **positive** indices. It is nondecreasing and at most \(2^h+1\). In contrast \(B_h\) allows either occurrence to touch the origin.

## The one-site correction

Put \(\varepsilon_h=1\) when \(W_{v_h-1}=2\) and \(\theta_h(v_h-1)=\theta_h(0)\), and zero otherwise. Then
\[
                       \boxed{B_h=P^h(v_h)-\varepsilon_h.}            \tag{1}
\]
The minimum can always be attained at height exactly \(h\).

Take first a repetition with positive left terminal cut \(t\) and later cut \(p\) at the actual height \(j\ge h\). The phase lists match at height \(h\) and the later start is at least \(P^j(p)\ge P^h(v_h)\), since \(P\) never decreases its argument. At \(p=v_h\) this bound is attained at height \(h\) by the padded lift of the gap, using every available flank. The first integration gives an unequal pair, and each later derivative undoes exactly one step.

A left terminal cut at 0 must be the initial 2. A repeat requires the same digit and the phase of 0 at \(p\). A later start is then at least \(S^h(p)\), attained by the maximally right-padded prefix. Now \(1,p+1\) have matching lists by advancing one digit, so \(p+1\ge v_h\). Also
\[
                            P^h(p+1)=S^h(p)+1 .
\]
Indeed the digit at \(p\) is 2 and all subsequent iterated cuts through the needed steps also start at 2, by the parity assumptions. Only \(p+1=v_h\) can improve the previous bound, since \(P\) is strictly increasing. This proves (1).

For example \(v_4=v_5=11\), and both heights require the correction. At height 30, \(v_{30}=48820\) with earlier position 1610, giving \(B_{30}=9\,364\,630\,211\) without a correction. The [table](data/height_returns.csv) gives the first positive phase pair, the correction and one attaining physical block. The [verifier](height_returns.py) also checks the minimum by taking literal derivatives of common prefixes for the first few heights.

At height 48 the first pair is \(12\,295\,585,\ 17\,739\,709\) in the
driver. There is no one-site correction. Their gap gives the
[billion-digit example](first_collisions.md) and
\(B_{48}=5\,026\,978\,404\,986\,403\).

[The larger scan](phase_front.md) adds heights 49 and 50. The corresponding values are \(B_{49}=19\,554\,331\,616\,354\,023\) and \(B_{50}=48\,773\,356\,464\,476\,283\). The extra rows of the same table include the origin scales \(S^{49}(1)=834\,871\,315\) and \(S^{50}(1)=1\,252\,304\,937\).

## A dichotomy with no upper cutoff

Exactly one of the following holds.

1. Some two distinct nonnegative positions have identical infinite phase lists. The integers \(v_h\) are eventually constant and \(B_h/S^h(1)\) is bounded.
2. All infinite lists are distinct. Then \(v_h\to\infty\) and \(B_h/S^h(1)\to\infty\).

A coincidence involving 0 alone also gives a positive-index coincidence. Apply \(S\) once to the two cuts, dropping the first parity. They now both carry digit 2. Advance one letter to obtain equal lists at two positive positions. Conversely if \(v_h\) is bounded, a fixed positive pair works along an unbounded sequence of heights and hence forever.

When \(v_h\le V\), choose \(j\) with \(S^j(1)\ge V\). Then \(B_h\le S^{h+j}(1)\le 2^j S^h(1)\). In the remaining case, for any fixed \(j\), eventually \(v_h\ge S^j(1)+3\). The absence of triples gives \(P^h(x+3)\ge S^h(x)+3\). Thus \(B_h\ge S^{h+j}(1)\ge (4/3)^j S^h(1)\), since every nonempty prefix has at least one third twos. Let \(j\) increase. The dichotomy follows. The condition is now about **every** pair of positions, extending beyond the early tests of [return rigidity](return_rigidity.md).

## Consequences for ordinary lengths

Let \(m_i,M_i\) be the least and greatest lengths of generation \(i\) in the [strong-word tree](complexity.md), generation zero being 12 and 21. For \(h\ge2\),
\[
                     I_W(m_{h-1})\ \le\ B_h\ \le\ I_W(M_{h-1}+1).      \tag{2}
\]
Indeed an attaining gap produces a strong word at generation \(h-1\). The origin case gives the right-padded initial 2. Its first integration is 221, and the suffix 21 can be padded at every further step since \(P(1)=1\). In both cases there is a match at length at least \(m_{h-1}\). Conversely any word of height less than \(h\) has length at most \(M_{h-1}\), by the [padded pair argument](nearby.md).

Here is a consequence at the level of growth exponents. Take uniform positive constants \(c,C\) and \(1<u\le v\) such that every literal expansion of a 2, in arbitrary colors, has length between \(cu^h\) and \(Cv^h\). One can use [the certified growth rates](growth.md). For each choice of \(\star=\liminf,\limsup\) put
\[
       \eta_\star=\mathop{\star}_{h\to\infty}\frac{\log v_h}{h},
       \qquad
       \xi_\star=\mathop{\star}_{n\to\infty}\frac{\log I_W(n)}{\log n}.
\]
Then
\[
   \boxed{\quad
       \max\left\{1,\frac{\log u+\eta_\star}{\log v}\right\}
         \le \xi_\star\le\frac{\log v+\eta_\star}{\log u} .\quad}      \tag{3}
\]
The same conclusion holds for \(K\). These inequalities do not assume that either limit exists.

For the proof, \(m_i\ge cu^i\) since a padded pair contains the literal expansion of its 2. Also \(M_i=O(v^i)\) by counting the two initial digits and the two flanks introduced at each step. The expansion of a 1 is a prefix of that of a 2 at the same colors. The [prefix growth bound](growth.md) gives
\[
       S^h(p)\ge (c/3)pu^h,\qquad S^h(p)\le Cpv^h.
\]
For \(h\ge2\) we have \(v_h\ge4\), and \(P^h(v_h)\ge S^h(v_h-3)+3\). Hence \(B_h\) lies between constant multiples of \(v_h u^h\) and \(v_h v^h\), respectively.

In (2), for an arbitrary large \(n\) use \(h=1+\lfloor\log_v(n/C')\rfloor\) with \(C'\) large enough to have \(M_{h-1}<n\) for the lower estimate. For the upper estimate use \(h=1+\lceil\log_u(n/c)\rceil\). Each choice visits every sufficiently large \(h\) as \(n\) runs through the integers, proving both assertions in (3) after taking logarithms. The extra lower bound 1 follows from [the near-origin estimate](near_origin.md), since a first start less than \(n\) would require a second start greater than \(n\) for large \(n\). For \(K\), use \(I_W(n-1)\le I_K(n)\le I_W(n)+1\) for \(n\ge3\).

Thus even when the possible expansion rates differ slightly, estimates on a single first-collision index of binary lists constrain both exponents. If uniform growth \(u=v=q\) were available up to subexponential factors, the relation would reduce to \(\xi_\star=1+\eta_\star/\log q\). Neither a birthday-paradox estimate for \(v_h\) nor an asymptotic growth assumption has been used to obtain the numerical table.
