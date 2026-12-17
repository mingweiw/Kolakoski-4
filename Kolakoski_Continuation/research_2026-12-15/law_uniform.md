# A stationary probability with a uniform height bound

17 December 2026 · Proposed proof for review

Use the full smooth language or the language of the classical row \(W=221121\ldots\). Write \(H(w)\) for the number of trimmed derivatives to length at most one. Write \(U_n\) for the address of a site at depth \(n\), including the seed, the \(n\) colors and the offset in the tile. The position at which a tile begins is an \(n\)-cut. The bottom word can be read in either direction from the mark. We use right-hand prefixes for ordinary cylinders \([w]\).

Use the [slow pressure](law_cuts.md)
\[
 b(t)=\lim_n n^{-1}\log\sum_{k:\,\mathrm{seed}=2} L_n(k)^t
 \quad (t\le0),\qquad f(x)=\inf_{t\le0}\{b(t)-tx\}.
\]
Take \(x\) to be either one-sided slope of \(b\) at a strictly negative order, its left slope at 0, or the minimum speed \(\lim_{t\to-\infty}b(t)/t\). The assertion also works for any slope supplied by a differentiation-ergodic maximizer at a strictly negative order. Put
\[
                           a=f(x)+x .
\]

**Theorem.** There is a horizontally shift-invariant probability \(\nu\) on the chosen bilateral space with all the following properties. The little-oh errors are deterministic and uniform in the address or word.
\[
 \begin{aligned}
    \nu\{0\text{ is an }n\text{-cut}\}&=\exp(-xn+o(n)),\\
      \max_u\nu\{U_n=u\}&\le\exp(-an+o(n)),\\
        \sup_{H(w)=n}\nu[w]&\le\exp(-an+o(n)).                       \tag{1}
 \end{aligned}
\]
For every \(\epsilon>0\), the length \(L_n\) of the tile containing a typical **site** satisfies
\[
        \nu\{|\log L_n/n-x|<\epsilon\}\ge\exp(-o(n)).                  \tag{2}
\]
Here and below a lower bound \(\exp(-o(n))\) means that the log probability divided by \(n\) tends to zero. The probability could tend to zero. In contrast the lower tail \(\log L_n\le (x-\epsilon)n\) has probability at most \(\exp(-\epsilon n+o(n))\).

The result does not require [an overlap estimate](law_overlap.md). Its use at the ordinary word scale is developed in [the entropy theorem](law_moments.md). The method changes only the weights of the stationary row laws in a mixture. The resulting probability and the original barycenter have the same null sets.

## 1. A change of weights before drawing a site

Use the [choice of a maximizing distribution](law_cuts.md#1-selecting-an-actual-process) to take a differentiation-ergodic probability \(\pi\) on stationary row laws with \(\chi=x\), \(h_\pm=f(x)\). Write \(D\) for normalized run differentiation of a law, \(J\) for complement, \(\lambda(e)\) for the mean digit under \(e\), and
\[
        p=\frac{d\pi}{d(\pi+J_*\pi)},\qquad
        z_n(e)=\prod_{i=0}^{n-1}p(D^i e),\qquad
        G_n(e)=\prod_{i=1}^{n}\lambda(D^i e).
\]
The probability of an \(n\)-cut under \(e\) is \(1/G_n(e)\). For \(\pi\)-almost every bottom law \(e\), Birkhoff gives
\[
                    n^{-1}\log G_n\to x,\qquad
                    -n^{-1}\log z_n\to f(x).
\]
All finite \(z_n\) are positive almost surely. In particular there is a deterministic sequence \(c_n=o(n)\), \(c_n\ge0\), such that both deviations on the log scale are eventually at most \(c_n\) almost surely. For example at tolerance \(1/j\) in the averages choose a cutoff beyond which the chance of any failure is below \(2^{-j}\). Use increasing cutoffs and Borel–Cantelli.

Let \(d(e)\) be the infimum of 1 and all the numbers
\[
        G_n(e)e^{-xn+c_n},\qquad
        \frac{G_n(e)}{z_n(e)} e^{-an+2c_n},\qquad n\ge1.
\]
The infimum is strictly positive almost everywhere, since all but finitely many terms are at least one. Set \(g=d/\int d\,d\pi\) and
\[
                             \nu=\int e\,g(e)\,d\pi(e).
\]
This is a stationary law equivalent to the barycenter. Integrating \(g/G_n\) gives the cut upper bound. On a set of positive measure \(g\) is bounded below and \(G_n\le e^{xn+c_n}\) from a common cutoff. This gives the reverse exponential bound.

## 2. The same choice works on every address

Recall the [site experiment](law_information.md#2-switching-to-the-physical-site). After the auxiliary tree is drawn, each oriented key \(k\) comes from at most one branch. At that branch the bottom law is \(e\). For each of the \(L_n(k)\) offsets the joint density relative to the auxiliary probability and counting measure is \(z_n(e)/G_n(e)\). The reason is that the branch has probability \(z_n(e)\) at a cut, the cut intensity is \(1/G_n(e)\), and each offset is used once. Conditional on the itinerary, the marked bottom row after site sampling has law \(e\).

Multiplying by \(g(e)\) thus gives precisely the address marginal for \(\nu\). At any fixed address the density is at most
\[
             \sup_e \frac{g(e)z_n(e)}{G_n(e)}
                              \le \frac{e^{-an+2c_n}}{\int d\,d\pi}.
\]
Null branches can be discarded. Integrating over the auxiliary tree proves the second assertion of (1). It would not suffice here to know the limiting information at a typical site. The joint bound uses that the branch probability depends only on the bottom **law**.

For a word of height \(n\), use the reference cut immediately before its terminal singleton or at the terminal gap. Retrace the retained runs to the original word. Their colors and the relative position of the reference cut are fixed by the word, by the [trimmed cut rules](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor). At a last empty derivative the cut is between the two unequal digits. At each earlier step the reference is at the start of a run whose first digit is visible. Thus the final reference site is at a fixed offset of the word and has an \(n\)-address of offset zero with at most two choices of seed. Translation invariance and the address bound give the third assertion of (1).

## 3. How much of the cut estimate survives site sampling?

Condition on \(e\) and draw a typical \(n\)-cut. Let \(P_e^{(n)}\) denote this sampling. Its mean tile length is \(G_n(e)\). Consequently
\[
 \nu\{L_n\in I\}=\int g(e)\,E_{P_e^{(n)}}\left[
        \frac{L_n}{G_n(e)}{\bf1}_{L_n\in I}\right]d\pi(e).           \tag{3}
\]
Taking \(I=[1,e^{(x-\epsilon)n}]\) proves the lower-tail estimate using the first bound of (1).

Under \(d\pi(e)\,dP_e^{(n)}\), the probability of seed 2 is at least \(1/3\). On that event \(\log L_n/n\) converges to \(x\) in probability. Indeed the [cut theorem](law_cuts.md#2-the-pointwise-proof) gives almost sure convergence for the successive initial segments of a forward cut history. At each fixed horizon their law is the experiment here conditioned to have a 2 within each top law. Removing that conditioning on the event of a 2 costs only the corresponding seed probability. This use of the theorem requires no common backward coupling of the cuts.

Choose \(c>0\) so small that \(\pi\{g<c\}<1/12\). For any \(0<\delta<\epsilon\) and all large \(n\), the joint cut probability of
\[
       g\ge c,\quad G_n\le e^{(x+\delta)n},\quad
       \mathrm{seed}=2,\quad |\log L_n/n-x|<\delta
\]
is at least \(1/6\). On it the density in (3) is at least \(c e^{-2\delta n}\). Letting \(\delta\downarrow0\) proves (2), even retaining seed 2. This step is why the conclusion is useful without uniform integrability of the normalized lengths.
