# Linear complexity on a subsequence and at all scales

16 December 2026 · Proposed proof for review

Let \(P(n)\) count the length-\(n\) factors of \(W=221121\ldots\), let \(S(n)=\sum_{i<n}W_i\), and use the [infinite keys and their substitution](finite_keys.md). Write \(L_j(x)\) for the number of letters after \(j\) substitutions of a key \(x\).

**Theorem.** The following are equivalent.

1. \(\liminf P(n)/n<\infty\).
2. \(P(n)=O(n)\).
3. The set of actual infinite keys is finite, and there is a real \(r>1\) such that
\[
                   L_j(x)\asymp r^j
           \qquad\text{for every key \(x\) beginning in 2.}       \tag{1}
\]
4. The set of actual infinite keys is finite, and there exist \(t\ge1,\ \Lambda>1,\ \delta>0\) with
\[
              S^t(i+n)-S^t(i)=\Lambda n+O(n^{1-\delta})
                   \quad\text{uniformly over }i\ge0 .             \tag{2}
\]

One has \(\Lambda=r^t\), and \(r\in(1,2)\) is a real algebraic integer bounding the moduli of its conjugates. In particular the alternative to linear complexity is divergence of \(P(n)/n\) along the full sequence of lengths. The theorem does not decide which alternative holds.

The essential initial step is [the proof of finiteness from a linear subsequence](sparse_to_finite.md). We give the remaining argument here, including a gap-count proof for the possibility of different growth rates. This part is related to Pansiot's complexity classification of pure morphic words. We include the proof because the output digits can merge many different substitution letters.

## 1. Comparing key words with raw words

Assume finitely many keys. Denote the key row by \(V\), its substitution by \(\theta\), and its length-\(n\) factor count by \(Q(n)\). At some finite height \(H\) the first \(H+1\) digits distinguish all keys. Given a length-\(n\) raw word and the \(H\) entering colors at its left edge, reading the raw word through the run decoders gives the keys of all its letters. Thus
\[
                          P(n)\le Q(n)\le 2^H P(n).
\]
There is at most one bounded letter. A seed 2 grows at least geometrically. A seed 1 either eventually reaches a seed 2 or is the key \(1^\infty\), fixed as a singleton. No three consecutive letters can be bounded by the absence of triples of 1's. In particular these singleton letters do not produce long gaps.

As in the [finite matrix growth argument, §5](macro_repeats.md), take a fixed power of the substitution so that every growing letter has length asymptotic to \(c j^a \alpha^j\), with \(c>0,\ a\) a nonnegative integer and \(\alpha>1\). In §§2–3 \(j\) counts steps of this powered substitution. Order growth types first by \(\alpha\), then by \(a\), ignoring the positive coefficient \(c\). The first letter has maximal type, since every letter occurs in some finite expansion of it. Call letters of maximal type fast. No other letter can have a fast child. Each fast letter has at least one fast child, by the formula for lengths as sums over the children. Write \(f(j)=j^a\alpha^j\) for the maximal type.

There are infinitely many fast letters in \(V\). Indeed the image of the initial letter \(A\) starts with \(A\), and must include another fast letter. Otherwise the difference of the lengths at \(j+1\) and \(j\) would be \(o(f(j))\), contradicting \(\alpha>1\). Iterating the image therefore gives at least one additional fast letter per step.

## 2. Different unbounded types give many visible gap lengths

Suppose some growing letter has smaller type. Take the greatest such type \(g(j)=j^d\beta^j\) and a letter of that type. In \(V\) it occurs in a finite gap of nonfast letters between consecutive fast letters, since \(V\) starts fast. Expand this entire fixed configuration \(j\) times. The gap between the **last** fast letter of the left block and the **first** fast letter of the right block has length at least \(c_1 g(j)\), counting only intervening letters. Both flanking blocks have lengths at least \(c_2 f(j)\).

There is also a uniform upper bound \(C g(j)\) for **every** gap or partial gap in this expanded configuration, for large \(j\). Indeed an image of a single fast letter has a nonfast prefix and suffix of length at most a constant times
\[
                           1+\sum_{i=1}^j g(i)=O(g(j)).
\]
At each step trace the first or last fast child, adding only the expanded bounded number of nonfast siblings. An internal gap is either inside one child block, or crosses the join between consecutive fast children and contains two such end pieces together with the images of a bounded number of nonfast siblings. This gives the same bound at every depth by tracing back to the split. The original configuration adds only finitely many other nonfast blocks of size \(O(g(j))\). Enlarge \(C\) to cover all of them.

For a given large \(n\) take the consecutive values of \(j\) for which \(c_2 f(j)\ge 2n\) and \(C g(j)\le n/4\). There are \(\gg\log n\) such values when \(\beta<\alpha\), and \(\gg\log\log n\) when \(\beta=\alpha,\ d<a\). Indeed for a bound \(j^a\alpha^j\asymp n\) the crossing is at \((\log n-a\log\log n)/\log\alpha+O(1)\), and likewise for \(g\). Keep every \(k\)-th value for a fixed \(k\) large enough that the intervals \([c_1g(j),C g(j)]\) are disjoint.

At each kept value, at least \(n/2\) length-\(n\) windows in the configuration contain the specified entire gap and both bounding fast letters. The end pieces are small and the two fast blocks are long enough. These windows include \(\gg n\) different words since repeats within a shift of at most \(n/14\) are impossible even after projecting to the raw digits. The largest stretch of nonfast letters inside each word lies in the specified interval of gap lengths. Thus words from different kept values are disjoint sets. It follows that
\[
 P(n)\gg
 \begin{cases}
     n\log n & \beta<\alpha,\\
     n\log\log n & \beta=\alpha,\ d<a .
 \end{cases}
\]
This excludes different growing types under condition 1.

## 3. The common type and the linear upper bound

If there is just one growing type, its polynomial exponent is zero. To see this, choose a terminal strongly connected class among growing letters. Its images outside that class contain only bounded letters. Its irreducible incidence block must have radius greater than one by geometric growth. Within-class counts grow as its Perron power up to constant factors, and bounded letters emitted at each step add at most a geometric sum of the same order. Consequently the lengths have no polynomial factor. Undoing the fixed powering (one-step ratios are between one and two), we obtain (1). This proves \(1\Rightarrow3\).

Conversely (1) holds also for each growing seed 1 after changing constants. Take \(j\) so that all growing blocks have size at least \(n\) and at most \(C n\), possible by (1). An \(n\)-window lies within a growing block and at most the next growing block together with a gap of at most two singletons, allowing an initial gap as well. There are a bounded number of block labels and gaps, and \(O(n)\) offsets in each configuration. Hence \(Q(n)=O(n)\). This proves \(3\Rightarrow2\), and \(2\Rightarrow1\) is immediate.

## 4. Uniformity in the translated interval

Take the power \(\eta=\theta^t\) that removes periods from nonzero diagonal blocks as in §1. Under (1), the leading poles in the length recurrences for growing letters are simple. There is a common \(1<s<\Lambda=r^t\) such that for every letter \(x\),
\[
       |\eta^j(x)|=c_x\Lambda^j+O(s^j),
\]
where \(c_x>0\) on growing letters and \(c_x=0\) otherwise. The estimate follows from partial fractions with the subleading polynomial factors absorbed by slightly increasing \(s\). In particular expanding a complete \(j\)-block once by \(\eta\) changes its length by a factor \(\Lambda\) with additive error \(O(s^j)\).

Given an interval of length \(n\) in \(V\), partition by level-\(j\) blocks of \(\eta\), with \(\Lambda^j\asymp\sqrt n\). The two partial end blocks contribute error \(O(\sqrt n)\) since one further application of \(\eta\) has bounded per-letter length. There are \(O(\sqrt n)\) whole growing blocks and at most twice that number plus two bounded blocks. Thus the error for the interval is \(O(\sqrt n(1+s^j))=O(n^{1-\delta})\) for some \(\delta>0\). On this key row the expanded length is exactly \(S^t(i+n)-S^t(i)\), giving condition 4 and its strengthening.

Finally (2) implies (1) with \(r=\Lambda^{1/t}\), by iterating along the growing lengths of seed-2 tiles as in [the finite-key argument, §3](finite_keys.md). Indeed the log errors are bounded by a constant times the current length raised to \(-\delta\) once the length is large, a uniformly summable series by geometric growth. This last step uses the power saving. A relative error merely tending to zero would allow a polynomial factor in the lengths.

The spectral radius of the one-step integer incidence matrix equals \(r\) by the maximum column sum norm. The claim on algebraic conjugates follows. The absence of triples puts the limiting growth strictly between 1 and 2. All arguments compare distinct words, independent of their frequencies or the distance to their first appearance.

For further consequences under these conditions see [the recurrence test and uniform power saving](linear_recurrence.md). In particular if \(S(n)/n\) itself converges under any of conditions 1–4, the digit mean has a power saving uniformly over all translated intervals.
