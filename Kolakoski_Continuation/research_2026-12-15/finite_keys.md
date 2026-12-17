# When a finite substitution can follow the actual runs

16 December 2026

This note gives a condition for the two-start fixed word \(W=221121\ldots\) to admit a substitution with one step per run integration. It leads to a restriction on [integer-base automata](automatic.md). The distinction between such a substitution and a completely arbitrary morphic presentation matters.

For \(S(p)=\sum_{i<p}W_i\) write the **infinite key** at \(p\ge0\) as
\[
 x(p)=W_p\,c(p)c(S(p))c(S^2(p))\cdots,\qquad c(p)=2-(p\bmod2).
\]
Let \(\mathcal K\) be the set of these lists. Its prefixes of length \(h+1\) form \(\mathcal A_h\), with \(\mathcal B_h\) the subset starting in 2. We use the shift \(\sigma\) of the **list**, and the letterwise run decoder \(g_a\) on color lists. Use \(P_W(n)\) for the number of distinct raw words of length \(n\) anywhere in \(W\).

## 1. The finite-state question is exact

Call a presentation compatible with the runs if it has a finite state at each position, output digit \(a\) on that state, and a substitution sending the state to exactly the \(a\) successive states starting at \(S(p)\). The state word must start at the origin of \(W\). No primitivity or recurrence is required.

**Theorem 1.** The following are equivalent.

1. A presentation compatible with the runs exists.
2. \(\mathcal K\) is finite.
3. At some \(h\), every observed prefix of length \(h+1\) has only one next symbol, i.e. \(|\mathcal A_h|=|\mathcal A_{h+1}|\).

In this case the minimum number of used states is \(|\mathcal K|\), and all lists are eventually periodic with a common bound on preperiod and period. The actual group of decoder permutations need not be replaced by a random model.

Indeed for an infinite key \(x=a\,i\,\psi\), where \(a,i\) are single letters, the first child is \(i\psi=\sigma x\). When \(a=2\) the second child is \(i(\psi\cdot g_i)\). This follows from \(x(S(p))=\sigma x(p)\) and reading the first of the two identical child digits. It shows that the key itself gives a substitution. Conversely the successive first children of **any** compatible state recover the entire infinite key by reading their output digits. Thus the minimum size follows. The shift preserves \(\mathcal K\), so unique continuation at a single depth determines the whole future by a sliding window. Finiteness implies separation by a common finite prefix length. These observations prove the theorem.

Two useful bounds follow. If \(\mathcal K\) is infinite then
\[
                  |\mathcal A_h|\ge h+2,\qquad
                  |\mathcal B_h|\ge(h+2)/3.                       \tag{1}
\]
The first bound starts with two digits at height zero and uses strict increase. A position with digit 1 is followed within one or two steps by a 2. The phase of the 2 and this distance determine the original phase by inverting that many digit-1 moves, giving the second bound. No minimality of the space of color lists is used.

For any finite presentation the [type census](data/types.csv) at height 33 already requires **at least 10,859,669,901 used states**. This counts distinct keys with a complete tile in one prefix alone. The conclusion does not apply to substitution presentations whose steps need not agree with the actual runs.

### A decision procedure at each fixed depth

For each prescribed \(h\) the equality in Theorem 1 can be decided in finite time, though the following bound is impractical. Color \(W\) by its length-\((h+1)\) keys, allowing at most \(D=2^{h+1}\) states. Starting at the single state at 0, take the initial segments of lengths \(S^j(1)\). Each segment expands exactly to the next one. Record the states and adjacent state pairs present. If any observed state has two different first children, equality fails. A different next color at two positions gives exactly such a difference. When the first child is known, the possible second child is determined by the formula above truncated to this height.

These sets of states and pairs are nested, and within \(D+D^2+1\) steps there is an expansion across which neither grows. Suppose no conflict of first children has been observed through this expansion. Use the substitution seen in this last step. It is defined on the entire state set found. All internal pairs of images and the joins of images of all observed pairs remain in the observed set. Hence iterating from the initial state introduces no new state or pair. Its image starts with itself and has length two, so the limit exists. Each state was seen at an index of the correct parity when the first color is included in its label. For \(h=0\) or in general use the first child's digit as the parity marker. It alternates across every observed pair and starts at 2. The coded limit therefore sends a digit at position \(p\) to precisely that many copies of \(c(p)\). Its initial digit is 2, so the coded word is \(W\), by uniqueness or iteration of its initial letter. Finally the displayed \(h+1\) labels agree with those obtained by repeatedly taking first children, since the shift identity held on every state at the stable step. The limit has exactly the claimed truncated keys and unique continuation. This proves decidability at fixed depth. It gives no stopping rule for failure at **all** depths.

## 2. Recovering finite state from small word counts

For \(v\in\mathcal B_h\) let \(L(v)\) be its expanded length. Consider the hypothesis that for some \(r>1\)
\[
             \sup_{v\in\mathcal B_h}|\log L(v)-h\log r|=o(h).       \tag{2}
\]
It concerns only occurring keys.

**Theorem 2.** Under (2), if \(\mathcal K\) is infinite then
\[
                           P_W(n)/n\longrightarrow\infty.          \tag{3}
\]
If the left side of (2) is \(O(1)\), the lower bound improves to \(P_W(n)\gg n\log n\). If \(\mathcal K\) is finite then \(r\) is an algebraic integer.

**Proof.** Take one representative of each infinite key starting at 2 and stop the expansion at its first length at least \(n/4\). It then has length less than \(n/2\). This is a finite cut of the prefix tree by the uniform lower growth from seed 2. By (2) all stopping heights lie in
\[
                       \log n/\log r+o(\log n),
\]
uniformly, and the spread is bounded under the stronger hypothesis. At the lowest stopping height (1) gives at least \(c\log n\) different seed-2 prefixes. All have a continuation on the cut. Thus at some **one** height the number \(M\) of stopped keys tends to infinity, or is at least \(c'\log n\) under the stronger hypothesis.

Use the [bounded reconstruction argument, §5](classical_complexity.md). At a fixed height, a length-\(n\) window containing a whole seed-2 tile of length between \(n/4\) and \(n/2\) allows only a bounded number of pairs consisting of its key and its offset. For each chosen key keep one occurrence. At most four start before position \(n\) by disjointness. Each other occurrence supplies at least \(n/2\) windows by varying its offset inside the window. This yields \(P_W(n)\gg n(M-4)\) when \(M>4\), proving both count assertions. The single-height restriction in the reconstruction bound is the reason for using (2).

If the keys are finite, form the integer incidence matrix of their substitution. Column sums of its \(h\)-th power are exactly the expanded lengths. A singleton 1 either persists forever or reaches a 2 after a bounded number of steps, by finiteness. Thus (2) makes the spectral radius exactly \(r\), using the maximum column sum norm. The Perron root of a nonnegative integer matrix is an algebraic integer. This proves the theorem.

## 3. Consequences of uniform growth

A convenient sufficient condition for (2) is that for some **fixed** \(t\ge1\), \(\Lambda>1\),
\[
         S^t(i+l)-S^t(i)=\Lambda l+o(l)\qquad(l\to\infty)
                                  \quad\text{uniformly in }i.     \tag{4}
\]
Then \(r=\Lambda^{1/t}\). Indeed apply (4) successively to a seed-2 tile as it grows, grouping integrations in sets of \(t\). The current length tends uniformly to infinity at least geometrically by the elementary seed-2 lower bound. The per-group log error therefore tends uniformly to zero. If the error in (4) is \(O(l^{1-\delta})\) for some \(\delta>0\), the log errors are summable uniformly and (2) holds with \(O(1)\).

In particular, uniform digit half-density **over long factors of \(W\)** forces (3), because \(3/2\) is rational and is not an integer. A uniform power saving in that discrepancy forces \(P_W(n)\gg n\log n\). The uniformity matters. The argument does not replace (4) by a single prefix limit. The [automatic case](automatic.md) provides additional structure for the prefix question.

## 4. Stronger conclusions without a common-rate assumption

The [complementary-pair criterion](complement_criterion.md) proves that arbitrary morphicity of either classical word is already equivalent to finiteness of these keys. It is also equivalent to a fixed upper bound on the lengths of complementary pairs occurring in the word. A linear subsequence of complexity counts suffices for finiteness, by the same criterion or by a [direct accumulation argument](sparse_to_finite.md). For the exact extra growth condition equivalent to linear complexity see [the gap count](linear_complexity.md). The counts of actually used keys in §1 thus apply to the **minimal compatible presentation** whenever a morphic presentation exists. A general substitution's own number of letters need not equal that minimum.

The [balance proof](best_line.md) gives a complementary finite-horizon bound. It counts a variable number of color bits up to a prescribed width and uses the deterministic phase update to bound the number of adjacent pairs by twice the state count (with a raw triple in the state).
