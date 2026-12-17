# Growth exponents for the factors of the prescribed word

15 December 2026

Write \(W=221121\ldots\), \(K=1W\). Let \(\mathcal L_n\) consist of the **distinct length-\(n\) factors anywhere in \(W\)** and put
\[
 P_W(n)=|\mathcal L_n|,\qquad
 C_W(n)=\sum_{w\in\mathcal L_n}\rho[w],
\]
where \(\rho\) is the canonical probability on the full smooth language. Thus \(C_W(n)\) is the probability that a canonical window can be found somewhere in \(W\).

**Theorem.** There are constants \(d_W\ge0\) and \(\tau_W\ge1\) such that
\[
 \boxed{\displaystyle
 P_W(n)=n^{1+d_W+o(1)},\qquad C_W(n)=n^{1-\tau_W+o(1)} .}       \tag{1}
\]
Both logarithmic exponents exist. Replacing \(W\) by \(K\) gives the same two exponents. The proof below gives lower bounds by constants times the respective powers divided by \(1+\log n\). The [restart argument](counting_restart.md) removes that denominator in both bounds and in the corresponding moment estimates. In particular there is the following dichotomy.

* Every smooth word occurs, in which case \(C_W(n)=1\) for every \(n\) and \(d_W=d\) of the [full-language theorem](complexity.md).
* Some smooth word is absent, in which case \(\tau_W>1\). The canonical probability of the factors that **do** occur then tends to zero at a strictly negative power rate.

We give formulas below in terms of **which** finite lists of integration colors actually occur. The formulas do not require recurrence, a digit density, or the conjecture that every smooth word occurs. We do not determine which alternative applies, or assert that the exponent for word counts must change in the second alternative. The [finite search](coverage.md) concerns only finite prefixes. Its first gap cannot decide this dichotomy.

## 1. Allowed instructions

Let \(S(p)=\sum_{i<p}W_i\), with indices starting at zero. The \(h\)-tile at \(p\) occupies
\([S^h(p),S^h(p+1))\). Its **key** is the digit \(W_p\) followed by the \(h\) first run colors at the successive cuts
\[
                p,\ S(p),\ldots,S^{h-1}(p).
\]
The color at an input cut \(i\) is \(2-(i\bmod 2)\). Starting with the digit and repeatedly writing alternating runs with the indicated first colors yields the literal tile. Let \(\mathcal A_h\) be the set of keys occurring at least once, \(\mathcal B_h\) those with seed 2. Write \(L(v)\) for the output length. The same construction for \(K\) has the opposite parity convention and one extra candidate, the permanently singleton key at zero. Indeed its cut at \(p+1\) corresponds to the cut at \(p\) in \(W\) at every level.

Two facts are essential here.

1. Every prefix of an allowed list, keeping the seed, is allowed. This uses the exact self-run property. After the first \(j\) integrations, the intermediate word occurs in the same \(W\).
2. In a continuation by \(k\) further colors, each letter of that intermediate word has an allowed \(k\)-key. For a fixed letter position the new colors entering there are a **permutation** of the \(k\)-bit lists entering the intermediate word. At each step the flip is determined by the width to the left, known before the next color is read. Thus restriction to allowed continuations gives an injection.

Define
\[
 B_h(t)=\sum_{v\in\mathcal B_h}L(v)^t,\qquad
 A_h(t)=\sum_{v\in\mathcal A_h}L(v)^t.
\]
These sums count each allowed key once, regardless of multiplicity. We use the two functions
\[
 b(t)=\lim_h h^{-1}\log B_h(t)\quad(t\le0),\qquad
 a(t)=\lim_h h^{-1}\log A_h(t)\quad(t\ge1).
\]
The exponents in (1) are the unique solutions of
\[
                    b(-d_W)=0,\qquad a(\tau_W)=\log3.          \tag{2}
\]

### Existence of the two functions

Fix an allowed prefix \(v\) through \(j\) integrations and sum over its allowed extensions by exactly \(k\) further integrations. As in the [full composition calculation](complexity.md), for \(v\) from seed 2 at \(j\ge3\) the intermediate word has at least \(L(v)/5\) letters 2. Keep these letters, use convexity for the negative power and the injection in fact 2. For \(t\ge1\) use all letters and convexity. This gives
\[
 \begin{aligned}
 \sum_{v'\succeq v}L(v')^t &\le 5^{-t}L(v)^t B_k(t)
                 && (t\le0,\ v\in\mathcal B_j,\ j\ge3),\\
 \sum_{v'\succeq v}L(v')^t &\le L(v)^t A_k(t)
                 && (t\ge1,\ v\in\mathcal A_j).
 \end{aligned}                                                  \tag{3}
\]
For example with \(m\) retained letters and corresponding output lengths \(l_i\), the bound before summing over extensions is \(m^{t-1}\sum_i l_i^t\). At zero just use one retained position.

After summing over prefixes these are submultiplicative estimates. At fixed \(j\ge3\), divide an arbitrary height into \(j\)-blocks and a remainder. The resulting upper rate for \(B_h\) is \(\log(5^{-t}B_j(t))/j\). Let \(j\) tend to infinity along a subsequence attaining the lower rate. This proves existence. The same argument works for \(A_h\).

Uniformly on the seed-2 tree the lower and upper exponential rates of length are bounded by \(\log(4/3)\) and \(\log(5/3)\), respectively, by grouping digits in triples. Hence the secant slopes of \(b\) lie between these constants. For \(t\ge1\),
\[
 B_h(t)\le A_h(t)\le 1+\sum_{k=0}^h B_k(t).
\]
Indeed a singleton 1 persists until its first 2, with uniquely specified colors up to that time. The remaining seed-2 list is allowed. Since \(B_h(t)\) grows at least exponentially, \(a(t)=\limsup h^{-1}\log B_h(t)\), and the same secant bounds hold for \(a\). Both functions are convex by Hölder. Now \(b(0)\in[0,\log2]\) and \(a(1)\le\log3\), the latter by comparison with the sum \(2\cdot3^h\) of all tile lengths. This proves existence and uniqueness in (2). Restriction gives \(d_W\le d\).

## 2. Two ways to read the height of a factor

Use the trimmed run derivative \(D\) that removes length-one runs at the two exposed ends. Stop at the first empty word or singleton, and call the number of steps \(H\). For \(H\) steps and terminal length \(e\in\{0,1\}\), the [canonical cylinder formula](renyi.md) gives
\[
                              \rho[w]=3^{-H}2^{-e}.             \tag{4}
\]
We use the following elementary cut rules. At any step the retained letters are an interval \([p,q)\) of the parent row. The child interval is
\[
                         [S(p)-l,\ S(q)+r)
\]
with \(l,r\) equal to 0 or 1. For a nonempty parent, a flank is compulsory when the corresponding end digit is 1 and optional otherwise. The uncovered ends and the first core run color can be read back from the child. For the empty parent in a derivation stopped as above the child must be \(12\) or \(21\).

Fix a long factor \(w\) of length \(n\) and put \(j=H(w)-3\). We may take \(H>3\) since at each inverse step the length increases to at most twice the old length plus two. Its \(j\)-th derivative \(u\) has length at least 3 and at most 22. Write \([p,q)\) for this word in the parent row.

* The entire \(j\)-fold literal expansion of \(u\) lies in \(w\). In particular some allowed seed-2 key of height \(j\) has length at most \(n\).
* The interval of \(w\) lies inside the \(j\)-fold literal expansion of \([\max(0,p-3),q+3)\). A margin of three letters becomes at least four sites since there are no triples, so it can lose one site at every step. A margin clipped at the origin still has the origin as its outer endpoint. Hence some allowed key of height \(j\), of either seed, has length at least \(n/28\).

For either assignment a given key can serve at most \(C n\) distinct words \(w\) of length \(n\), with an absolute constant. Here and below the constants can be large. Record \(u\), the position of the chosen letter and any intervening digits in the bounded neighborhood. The colors entering \(u\) are then determined, by the permutation rule in either direction. Record also the distance in \(w\) to the literal left cut of \(u\), an integer from 0 to \(n\). These data determine \(w\).

For the last assertion, every inverse choice can be realized on a common copy of \(u\) with three smooth neighbors on each side and the specified entering colors at its left cut. Existence of the finite context follows from [two-sided extendability](complexity.md), and its colors can be translated to the beginning of the context successively. Every allowed flank always fits. On one common row, distinct possible starts stay strictly ordered and cannot coalesce. For start \(x\) the largest next start is \(S(x)-{\bf1}_{W_x=1}\), while the smallest one from \(x+1\) is exactly one greater. The same holds for ends, or follows by reversal. Thus the literal cut and the two offsets fix the word. This also gives the [rectangle rule](coverage.md) for the exact finite computation.

## 3. Upper bounds, including moments

In fact for every fixed \(s\le0\) let \(t\le0\) solve \(b(t)=s\log3\). For every fixed \(s\ge1\) let \(t\ge1\) solve \(a(t)=s\log3\). We claim
\[
       \boxed{\displaystyle
       \sum_{w\in\mathcal L_n}\rho[w]^s=n^{1-t+o(1)} .}          \tag{5}
\]
At \(s=0\) and \(s=1\) this gives (1). There is no interpolation claim here for \(0<s<1\).

For \(s\le0\) use the small seed-2 key from Section 2. For every \(\epsilon>0\) the number of these keys at height \(j\) is at most \(n^{-t+\epsilon}B_j(t-\epsilon)\), by summing the powers of lengths at most \(n\). Use (4) and the \(C n\) bound to obtain
\[
      \sum_{w\in\mathcal L_n}\rho[w]^s
         \le C_s n^{1-t+\epsilon}
                  \sum_{j\ge0}3^{-js}B_j(t-\epsilon).
\]
The series converges by strict increase of \(b\). For \(s\ge1\) use the large key, and replace the counting bound by
\((28/n)^{t-\epsilon} A_j(t-\epsilon)\) for \(t-\epsilon\ge1\). This proves the desired upper rate. At the endpoint \(t=1\) one has \(s=1\) and the direct upper bound is one.

## 4. Many keys at one scale

Here is the common lower-bound construction. Use \(R_j=B_j(t)\) or \(A_j(t)\) as appropriate, and put \(r_j=3^{-js}R_j\). Its exponential rate is zero. By iterating (3) on multiples of a fixed height, \(r_j\) is bounded away from zero. There exist arbitrarily large \(m\) for which \(r_i\le C r_m\) simultaneously for \(0\le i\le m\). If the sequence is bounded above take all \(m\), otherwise take successive records.

At one such \(m\) allocate probabilities proportional to \(L(v)^t\) on the allowed keys of that height. Take a subsequential weak limit on the infinite digit and color lists, continuing beyond \(m\) arbitrarily. Because allowed prefixes form a tree, almost every resulting list has only allowed prefixes. By (3) every cylinder given by a seed and \(h\) colors has probability at most
\[
                        C\, 3^{-hs}L(v)^t .                    \tag{6}
\]
Indeed the residual factor \(r_{m-h}/r_m\) is bounded along the chosen subsequence. Finitely many initial heights are absorbed into the constant. For \(s\ge1\) the path permanently trapped at 1 has zero mass by (6). Some fixed time of first reaching 2 has positive probability. Condition on it and delete the choices up to that singleton 2. Every remaining prefix is an allowed seed-2 key by fact 2. The bound (6) persists with a changed constant since the discarded prefix is fixed and its output length was one.

Stop every path from 2 when its output length first reaches \(R\). All resulting lengths are in \([R,2R)\) since growth per step is at most two. There are \(O(1+\log R)\) possible heights by the elementary uniform growth estimate. Consequently at some height \(h\) the number \(M\) of distinct stopped keys satisfies
\[
                   M\,3^{-hs}\ge c\,R^{-t}/(1+\log R).         \tag{7}
\]
This argument uses probabilities on the closure of the actual lists. Each finite key counted in (7) really occurs.

## 5. A bounded number of reconstructions at one height

For \(s\le0\) take \(R=n/4\). Each chosen \(h\)-tile has length in \([n/4,n/2)\). We prove that when a length-\(n\) word contains such a complete tile, the tile key and its position in the word have at most **an absolute constant** of possibilities at this specified height, even across different occurrences of the word.

Choose a fixed \(c\) so large that after the first \(c\) integrations every seed-2 output has length at least 10. Take \(n\) large so \(h>c\). Fix the first \(c\) colors, hence a particular word \(v\) of length \(l\in[10,2^c]\), and put \(r=h-c\). On applying \(D^r\) to the window, at least the part \(v[3:l-3)\) survives. At a single stage the output with three sites removed at each end contains the complete runs corresponding to all but three letters of the input on each side, with at least one more site on both sides. Those runs are internal and retained. This proves the assertion by induction and gives \(H(w)\ge r\).

In the fixed derivative \(D^r w\) specify the index at which \(v[3:l-3)\) begins. The derivative history of the window identifies the \(r\) colors at that cut. More explicitly, the first core color is visible in each inverse step, and the parity of the distance in the current parent word tells whether to flip it. Transport the index by summing the intervening digits and adding the left flank. This also identifies its physical cut. Undoing the known three starting letters of \(v\) now recovers the colors at the left edge of \(v\), and its position relative to the window. The key and offset follow.

There are at most six candidate indices for which the inferred interval of \(v\) hangs outside \(D^r w\). For all others the entire interval is inside it, and its literal descendants have definite positions in \(w\). Within a single residue class of the index modulo \(l\) these intervals are disjoint, so at most four of them fit by their physical length. This gives at most \(6+4l\) candidate indices. Sum over the fixed \(2^c\) possibilities for the first colors. The bound is independent of \(n,h\) and the surrounding word.

Now fix one occurrence for every stopped key at the selected height. At most four of them can start before site \(n\), by disjointness and their lengths. All others give at least \(n/2\) windows each by varying the offset. Each reconstructed word contributes at least a constant times \(3^{-hs}\) by (4) and \(H(w)\ge h-c\). For \(M\ge8\) the bounded reconstruction count therefore gives a lower bound of order \(n M 3^{-hs}\).

**The one-sided boundary when \(M<8\).** This case matters, in particular for negative powers. Let \(l_i\) be the shortest allowed seed-2 tile at height \(i\). Every allowed key extends one more step, by continuing at the very same driver position, so \(l_{i+1}\le2l_i\). Choose the largest \(i\ge h\) with \(l_i\le n/2\). It exists by uniform growth, and
\[
                   n/4<l_i\le n/2,\qquad l_{i-c}\ge l_i/2^c .
\]
Take an occurrence of such a shortest tile. Its first \(c\) integrations produce a word with a 2 among the first three letters and another among the next three. The two corresponding \((i-c)\)-tiles both have length greater than \(n/(4\cdot2^c)\). Start a window anywhere in the first and it contains the entire second. The reconstruction proof just given works with any fixed positive lower fraction in place of \(1/4\), changing the constant. Thus these are at least a constant times \(n\) distinct windows of height at least \(i-2c\), each contributing at least a constant times \(3^{-hs}\). This is enough for bounded \(M\), with no return to an earlier factor assumed.

Combining both cases with (7) gives \(c_s n^{1-t}/(1+\log n)\) for \(s\le0\).

## 6. Interior windows for the other powers

For \(s\ge1\), take \(R=2n\) in (7). At the selected height \(h\), every key in the stopping set gives at least \(n\) offsets at which the following \(n\) digits lie inside its literal tile. Each of these words belongs to \(\mathcal L_n\). Under the canonical law a specified oriented key and one of its offsets have probability \(1/(2\cdot3^h)\). This is the uniform address rule, or follows by choosing the run position successively among the three labeled possibilities and then the bottom color. The events for distinct addresses of this one height are disjoint. For a single word many events may contribute, but \((x+y)^s\ge x^s+y^s\) for nonnegative \(x,y\). Thus
\[
 \sum_{w\in\mathcal L_n}\rho[w]^s\ge
                 n M(2\cdot3^h)^{-s}\ge c_s n^{1-t}/(1+\log n).
\]
This completes (5). The proof applies unchanged to \(K\). The extra singleton key from the origin of \(K\) leaves both pressures unchanged, as discussed in Section 1.

## 7. A missing word forces a strict change at order one

A smooth word \(z\) of height \(k\) determines \(k\) colors at its terminal cut and, for a singleton, the terminal digit. The [cut lemma](coverage.md) says that whenever this key occurs with three letters of context it produces \(z\). For an empty terminal choose either digit at the cut. There is a block \(u\) of \(k+1\) colors forcing this key. Use its digit as the first color, then append the required \(k\) colors. Indeed
\[
    \Theta(S(p))=\operatorname{shift}\Theta(p),\qquad
    W[S(p)]=\Theta(p)_0
\]
for the infinite entering list \(\Theta(p)\). If \(z\) is absent, the block \(u\) cannot begin **anywhere** in \(\Theta(p)\) for any \(p\ge3\). When it begins at index \(j\), the forced key would occur at \(S^{j+1}(p)\ge3\). There are infinitely many letters to the right.

Consequently \(b(0)<\log2\) by counting disjoint groups of \(k+1\) colors, allowing three exceptional lists. To bound \(a(1)\) we must weight lengths as well. At height \(h\) choose a seed and \(h\) colors with probability \(L/(2\cdot3^h)\) per key. Given the seed and an initial segment of the colors, **either next color has conditional probability at least \(1/3\)**. For the last color it is \(1/2\). At earlier choices the two weights are in proportion to the digit sums of the two complementary outputs, and each sum lies between one and two times their common length. To see this when several future levels remain, summing over those colors multiplies the digit sum by a constant independent of the word, by the same complement identity. Hence, writing \(m=k+1\),
\[
 \frac{A_h(1)}{2\cdot3^h}
   \le (1-3^{-m})^{\lfloor h/m\rfloor}+\frac32(2/3)^h .        \tag{8}
\]
The last term covers the three exceptional positions by \(L\le2^h\). Therefore \(a(1)<\log3\) and necessarily \(\tau_W>1\). This proves the dichotomy. If an absent word matters only for \(W\), the same exponent for \(K\) still prevents full coverage in \(K\).

Conversely, if every smooth word occurs, all seed-2 instructions occur. Take any prescribed list and build one inverse derivative realization as in the cut lemma, starting from the singleton 2. It is smooth and its terminal key is unique. Thus \(b(t)=\log2+\Psi(t)\) for \(t\le0\) and \(d_W=d\).

## 8. What an entropy estimate could decide

The equality \(b(0)=\log2\) is already equivalent to full occurrence. A quantitative sufficient condition for the **count exponent** to drop is also available. Write \(H_*=b(0)\), let \(d\) be the full root, and put \(v_-=\Psi'_-(-d)\). For \(r>d\), Hölder gives
\[
 b(-d)\le (1-d/r)H_*+(d/r)\big(\log2+\Psi(-r)\big).
\]
If \(H_*<d\,v_-\), the right side is strictly negative for \(r\) just above \(d\), proving \(d_W<d\). For example if \(d=\log2/\log(3/2)\) and \(\Psi\) is differentiable at \(-d\), then \(\Psi\) is linear from \(-d\) to 1 by convexity and equality at 0, so \(d\,v_-=\log2\). Under those additional hypotheses any missing word would force a strict drop of the count exponent too.

The limits in (2) use whole-orbit supports. Observing a key proves it belongs. A finite search that misses it does not certify exclusion. This distinction is essential in using (1) or (8). See [finite occurrence inequalities](phase_coverage.md) for statements that use lower bounds on distinct keys in finite prefixes.

The [orbit spectrum](orbit_spectrum.md) expresses the loss \(\tau_W-1\) as a minimum over stationary ergodic position choices. It also gives the exponents in (5) throughout \(s\ge a(1)/\log3\) and exact dimensions for certain subsets of the orbit closure, without assuming recurrence.

The [paired tests](paired_growth.md) show that the lower threshold \(d_W\ge\log2/\log(3/2)\) and uniform balance on complementary pairs together imply completeness and uniform half-density. The [probability formula](law_pressure.md) gives both exponents by optimization over distributions of horizontal laws under run differentiation. It yields a [gap under countability](law_atoms.md) and [exact formulas for finitely many laws](law_cycles.md).
