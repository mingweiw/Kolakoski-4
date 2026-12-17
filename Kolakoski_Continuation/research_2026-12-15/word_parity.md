# Parity of ordinary factors

16 December 2026 · Proposed proof for review

Work in \(W=221121\ldots\), so \(K=1W\) in the classical convention. Sites start at zero. Count starts in \([0,n)\), reading beyond the cutoff. Write \(S(i)=\sum_{j<i}W[j]\), \(p_v=\rho[v]\) for the canonical probability of a smooth factor, and
\[
 C_v(n)=\sum_{j<n}1_{W[j:j+|v|]=v},\qquad
 L_v(n)=\sum_{j<n}(-1)^j1_{W[j:j+|v|]=v}.
\]
Allow the empty word with \(p_\emptyset=1\). For singleton words the probability is \(1/2\). For longer words \(p_v=p_{Dv}/3\), where \(D\) takes run lengths and trims each endpoint of length one. In particular all smooth factors have positive canonical probability. No assumption of recurrence in \(W\) is made here.

For \(X\ge1\) take both suprema over all smooth words and \(1\le n\le X\)
\[
 P(X)=\sup\frac{|L_v(n)|}{\sqrt{1+np_v}},
 \qquad D_*(X)=\sup\frac{|C_v(n)-np_v|}{\sqrt{1+np_v}}.
\]
Use zero for an empty range. Then
\[
 D_*(X)\le 7+4P(\lfloor 3X/4\rfloor),\qquad
 P(X)\le 2+2D_*(2X).                                             \tag{1}
\]
The [bispecial reduction](completion.md) and [extremal count rule](class_counts.md) make both tests finite for any finite bound \(X\).

## Transfer to the next row

Put \(t=\max\{i:S(i)\le n\}\), \(\delta=n-S(t)\in\{0,1\}\). One has \(t\le3n/4\). Indeed the first \(t\bmod3\) digits are twos, and each remaining triple has sum at least four.

If \(v\) is of length at least two and \(u=Dv\), then for one of the two signs
\[
  \left|C_v(n)-\tfrac12(C_u(t)\pm L_u(t))\right|\le1.          \tag{2}
\]
If \(v\) starts with a double run, its first run has index \(i\) and site \(S(i)\). For the occurrence of \(u\) at \(i\) to produce \(v\), the first color fixes the parity of \(i\). All \(i<t\) count under this condition and the only extra possibility is \(i=t\). For a trimmed initial singleton, its site is \(S(i)-1\), just before the runs of \(u\), and the index ranges over \(1,\ldots,t\). Changing from this interval to \([0,t)\) alters the filtered count by at most one. An end singleton is supplied by the neighboring run. This also proves the formula for \(u=\emptyset\).

The digit imbalance \(\Delta(n)=2S(n)-3n\) is the sum of signed whole run lengths and at most one extra letter, hence
\[
 |\Delta(n)-L_\emptyset(t)-L_2(t)|\le1,\quad
 |\Delta(n)|\le2+P(\lfloor3X/4\rfloor)\sqrt{1+t/2}.
\]
Since \(3t-2n=-\Delta(t)-2\delta\), the contribution from moving the cutoff in (2) is at most \(p_u(|\Delta(t)|+2)/6\). Divide by \(\sqrt{1+np_v}\) and use
\[
 \frac{\sqrt{1+tp_u}}{\sqrt{1+np_u/3}}\le\frac32,\qquad
 p_u\sqrt{1+t/2}\le\sqrt{1+tp_u}.
\]
The resulting bound is \(\tfrac34 D_*(X)+P(\lfloor3X/4\rfloor)+5/3\), including singleton words by the digit estimate. Taking the supremum yields the first part of (1). In reverse take the two complementary longest padded primitives of \(u\). Integrate \(u\) with alternating colors and put one site from the neighboring run on each side. At \(S(n)\) their count difference is \(\pm L_u(n)\) up to two units. Both probabilities are \(p_u/3\) and \(S(n)\le2n\), giving the second inequality.

## Consequences of a power bound

If \(P(X)=O(X^\theta)\) with \(0\le\theta<1/2\), then \(\Delta(n)=O(n^{1/2+\theta})\), and
\(C_v(n)/(np_v)\to1\) uniformly in every range \(np_v/n^{2\theta}\to\infty\).
The same holds with \(P\) replaced by \(D_*\). In particular if either quantity is subpower the other is subpower.

The [typical tile length law](sharp_windows.md) also gives total variation convergence for length \(\lfloor n^\alpha\rfloor\) throughout
\[
              0<\alpha<(1-2\theta)\chi/\log3.
\]
Choose \(\alpha\log3/\chi<c<1-2\theta\) and \(h=\lfloor c\log_3 n\rfloor\). Under the canonical site measure the window fits in its level \(h\) tile with probability tending to one. Such a word trims to length at most one in at most \(h\) derivatives, so its probability is at least \(1/(2\cdot3^h)\). The relative estimate applies on this set. Summing the positive deficits there and bounding the remaining deficits by canonical mass proves the assertion.

For fixed windows only, cancellation \(L_v(n)=o(n)\) for each \(v\) is equivalent to \(C_v(n)/n\to p_v\) for each \(v\). The forward argument uses (2), the digit identity, and induction through the derivative. The reverse uses the two padded primitives. These statements also hold with the supremum inside each little-oh. For any fixed length \(m\) the shorter tests form a finite list. For a longer word bound its count by that of its prefix of length \(m\) and let \(m\to\infty\), using \(\max_{|v|=m}p_v\to0\). The latter follows as words of bounded derivative height have bounded length. These are reductions. A subpower bound for the actual sequence remains open.
