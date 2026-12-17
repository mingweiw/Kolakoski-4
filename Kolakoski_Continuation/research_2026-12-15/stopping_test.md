# A half-depth test using only forward strings

17 December 2026 · Proposed proof for review

Take \(W=221121\ldots\), \(D_n=2\cdot3^n\). At a starting digit, read just until one of the following stopping rules, with \(n\ge0\).

* \(C_n\) stops the first time the trimmed derivative height is \(n\) and the terminal word has length one. This is the first digit followed by \(n\) complete ternary decisions in the [streaming code](sequential.md).
* \(V_{n+1}\) stops the first time the height is \(n+1\), allowing either terminal length. This includes the next binary decision.

Let \(R_n\) denote either choice, or the ordinary marked address \(U_n\). For a uniform start \(x\) in the first \(D_N\) sites, let \(m_n(x)\) count the starts in its aligned block of \(D_n\) sites with the same \(R_n\) as \(x\). Comparison looks past the block end when necessary. In particular \(m_N\) counts starts throughout the prefix. **Only rightward digit comparisons** are needed with either of the first two rules. Equivalently two starts match for \(C_n\) when the common initial string reaches the indicated state before the first mismatch. For \(V_{n+1}\) just test the height of the common string.

**Theorem.** Put \(k=\lfloor N/2\rfloor\) and \(A=1.13675\). The following two hypotheses together would imply all ordinary canonical word frequencies in \(W\) and \(K=1W\), including half-density.
\[
 \begin{aligned}
  &\lim_{M\to\infty}\limsup_{N\to\infty}\Pr\{m_N>M\}=0,\\
  &\limsup_{N\to\infty}\Pr\{m_k\le A^k\}>0.                          \tag{1}
 \end{aligned}
\]
The rules can be chosen independently for the two tests. Without the first hypothesis, a positive upper limit of \(\Pr\{m_N\le M,\ m_k\le A^k\}\) for some fixed finite \(M\) still implies horizontal ergodicity of the canonical law. This last assertion works on any sequence of smooth hierarchies using any \(D_N\)-intervals.

The first hypothesis is **equivalent** for the three rules. The second may use \(\exp(o(k)) A^k\) instead of \(A^k\). The [census of forward strings](stopping_counts.md) gives finite observations. Neither asymptotic hypothesis has been proved for the prescribed word.

## 1. The earlier stopping rule

Use the [two-cut notation](height_address.md), with \(P(i)=S(i)-1\), \(Q(i)=S(i-1)+2\), and \(P^n(p)\le x<P^n(p+1)\). Then
\[
                  C_n=[x,Q^n(p+1))\quad\text{as an interval},
       \qquad C_n\ \longleftrightarrow\ U_n^- .                     \tag{2}
\]
Indeed this right endpoint is the first that retains the one top letter at \(p\) through \(n\) derivatives. Every one-step preimage retaining a letter has length at least two, so no earlier derivative would already have stopped. Use the proof for two top letters with just the first letter. To recover the word, integrate the one letter with the maximum left guard, minimum right guard and indicated colors, then delete the number of initial digits indicated by the offset. Conversely the run colors and gap from the start to the ordinary cut are obtained by bringing the retained cut back down. Thus the shifted address is a raw cylinder observation. At depth zero (2) is just the digit.

There are \(D_n\) possible \(C_n\) in the full smooth language, each of canonical probability \(1/D_n\). They are prefixes of the corresponding \(V_{n+1}\), and each such prefix has two continuations to that later stopping time. This follows either from the three decisions or by letting the second top digit be arbitrary. Any prescribed one- or two-letter top word occurs in a bilateral smooth row, and all \(n\) entering colors may be chosen in order.

**Sharp bound.** Each of \(C_n,U_n\) permits at most **five** choices of the other. For the implication from \(U_n\) take the three letters after its top letter. In the opposite direction take the three letters before the retained top letter. The proof is exactly the cut transport using \(p-3\le r\le p\) in [the address theorem](height_address.md#2-the-bounded-numbers-of-choices). Among four-letter words with one end digit fixed only five avoid triples. Both bounds occur at \(n=7\), even using just \(W\).

* Starts \(2060,18494,42631,47600,111758\) have address \((247,31)\) and five different \(C_7\).
* Starts \(3882,8799,16925,42631,46436\) give five different addresses with the same 68-letter \(C_7\).

Indices start at zero and the low bit gives the seed minus one. The [verifier](verify_stopping.py) recomputes the addresses and reads to the stopping times.

## 2. Moving both observations at once

On any one block use \(m\) for the multiplicity with one rule and \(u\) for that with \(U_n\). For \(B\ge1\), under uniform sampling in the block,
\[
                 \Pr\{u>Bm\}\le7/B,\qquad
                 \Pr\{m>Bu\}\le5/B .                               \tag{3}
\]
Indeed inside any one address cell, at most seven word cells can occur, each contributing less than \(1/B\) of its size on the first event. Reverse the roles for the second event. The bounds follow from §1 and [the seven and four bounds](height_address.md). They remain true in an arbitrary mixture of uniform blocks. This proves equivalence of tightness. A bounded mean multiplicity is also equivalent, since splitting each cell into at most \(b\) cells decreases the sum of squared counts by at most a factor \(b\).

Under (1) choose \(M\) large enough that both tests pass simultaneously on a positive fraction along a subsequence. Apply (3) once at each depth with \(B\) fixed sufficiently large. The total discarded probability is at most \(14/B\). On a remaining positive fraction, the ordinary address counts are at most \(BM\) globally and \(B A^k\) locally. This comparison uses **the same sites** in both tests. If only digits in the first \(D_N\) places are supplied, one can discard the last \(3\cdot 2^{N+1}\) possible starts from both tests. Indeed (3) uses the same counting bound on any subset of starts with the denominator kept fixed. Both stopping words fit before this margin by inverse differentiation. The discarded proportion tends to zero. Removing these starts has no effect on tightness or on the test with a subexponential factor. For the latter, the local count changes only on blocks meeting the discarded part, a vanishing fraction of sites.

## 3. The numerical margin in the half-depth argument

Suppose the canonical law is horizontally nonergodic. In the notation of the [original half-depth proof](../entropy/Half_Depth.md), \(r\) is the mean entropy of the choice of component at a step. With \(q=3/2\), every stationary component has mean digit within \(1/56000\) of \(q\), by applying the [height-35 interval bound](fixed_cost.md) and letting length grow. Thus \(\epsilon=\operatorname{ess\,sup}|m(e)/q-1|\le1/84000\). The [sibling bound](../background/15.md) and the conditional branch probabilities give
\[
    p\ge (3-\epsilon)/(5-\epsilon)>0.59999,\qquad
    r\ge p\log(2/(1+\epsilon))>\log(4A/3).
\]
At a split the larger probability is at most \((1+\epsilon)/2\), so even the min-entropy suffices. The last strict inequality can be checked entirely in integers by
\[
                 168000^{59999}\,3000^{100000}>
                 84001^{59999}\,4547^{100000}.
\]
In fact the [height-28 certificate](smooth_bound.md) suffices for the same \(A\). It gives \(\epsilon\le1/24576\), so the lower bound on \(p\) still holds and the displayed integer comparison still holds on replacing \(168000,84001\) by \(49152,24577\).

For clarity, a positive fraction of starts with the two bounds of §2 has a fixed positive subfraction at distance at least \(c q^N\) from both ends of its \(N\)-tile, for \(c>0\) sufficiently small. There are \(2^{N+1}\) tile types with at most \(2\lceil c q^N\rceil\) offending offsets per type, each used at most \(BM\) times on the event. Intersect the aligned local block with this tile. The normalized local count of the shorter address on the intersection is at most
\[
      BA^k\max(1,D_k/(c q^N))
             \le (2B/c)(4A/3)^k .
\]
A subexponential factor is harmless. Existence of such an interval in the tile can be tested from the ordinary full address alone. Since each full address occurs at most \(BM\) times among the successful starts, this event has canonical probability bounded below. The [all-interval exponent](../entropy/Half_Depth.md#the-exponent-and-the-numerical-margin) gives probability tending to zero, a contradiction. This proves horizontal ergodicity.

Finally, global tightness implies that every limiting prefix law is absolutely continuous relative to the canonical law, by the [finite-address domination argument](speed.md#what-global-tightness-supplies). Those laws are shift invariant, hence coincide with the ergodic canonical law. This step is required for ordinary frequencies in the prescribed word.
