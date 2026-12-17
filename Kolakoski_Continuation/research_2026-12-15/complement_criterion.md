# A criterion for morphicity of the classical Kolakoski word

16 December 2026 · Proposed proof for review

Let \(W=221121221\ldots\) be the word equal to its own sequence of run lengths and beginning in 2. Put \(K=1W\), \(S(p)=\sum_{i<p}W_i\) with indices starting at zero, and \(c(p)=2-(p\bmod 2)\). For a word \(u\) write \(\bar u\) for its complement, interchanging 1 and 2. Write \(P(n)\) for the number of distinct length-\(n\) words **anywhere** in \(W\).

**Theorem 1.** These five conditions are equivalent.

1. \(W\) is morphic.
2. \(K\) is morphic.
3. There is a bound on the lengths of words \(u\) for which **both** \(u\) and \(\bar u\) occur in \(W\).
4. For some \(m\), each word of length \(m\) in \(W\) occurs at positions of only one parity.
5. There are only finitely many different infinite lists
\[
                    x(p)=W_p\,c(p)c(S(p))c(S^2(p))\cdots .
\]

Thus **nonmorphicity is equivalent to arbitrarily long complementary pairs**. The pairs may be very far apart and need not be prefixes. This is weaker than requiring the entire language to be invariant under complement. It is also equivalent to arbitrarily long equal factors at an odd displacement. If a bound exists as in 3, the infinite list at a position is determined by a fixed finite raw word starting there.

**Theorem 2.** If the set of horizontal ergodic probabilities of the bilateral hull of \(W\) is finite, then either \(W\) is morphic or \(P(n)\gg n^{1+\delta}\) for some \(\delta>0\). In particular,
\[
       \liminf P(n)/n<\infty\quad\Longrightarrow\quad
                 W\text{ has finitely many infinite lists.}       \tag{1}
\]
A [gap count](linear_complexity.md) then shows that a linear bound on any infinite subsequence implies a linear bound at every length. An [independent proof of (1)](sparse_to_finite.md) works directly with the compact set of lists.

For context, [Cassaigne and Henry, arXiv:2603.10733v6, Theorem 1.40 and §5.2](https://arxiv.org/abs/2603.10733v6) obtain a morphic presentation from uniform recurrence and a proper language. Their proof uses local determination of parity. The additional direction here goes **from any morphic presentation to bounded complementary pairs**, with no recurrence hypothesis. The proof also works if a final output morphism, possibly erasing, is allowed, provided the resulting prefixes grow without bound. A morphic word in the ordinary sense is the letter-by-letter coding of a fixed point obtained by iterating a substitution prolongable on its initial letter.

## 1. The elementary directions

If a word \(u\) appears at positions of opposite parity, the corresponding sequences of complete runs in \(W\) are complementary words of length \(\sum u_i\ge |u|\). This proves \(3\Rightarrow4\). Conversely a complementary pair has identical lists of internal run lengths occurring at opposite parities in the run-length row, which is \(W\). The number of these runs tends to infinity with the length, as each run has length at most two. Thus 4 implies 3.

Assume 4. Two occurrences of the same length-\(m\) word have the same parity, hence identical complete expansions at the two run starts. The new length is at least \(m\), so their starts again have the same parity. Induction determines every digit of \(x(p)\) from the initial length-\(m\) word. This proves 5.

For 5, the first child of a key \(a i\psi\), consisting of two digits and a tail, is the shifted list \(i\psi\). If \(a=2\) the second child is \(i(\psi\cdot g_i)\), where \(g_i\) updates all the entering colors by reading one digit \(i\) through the run decoders. This is precisely the [finite-key substitution](finite_keys.md) at the cuts \(S(p)\). Its fixed point starts in the key \(2^\infty\), and the initial digit of each key gives \(W\). Prefixing a fixed extra output 1 also gives a morphic word. Explicitly, if the old initial letter \(A\) has image \(A v\), add letters \(B,C\) with images \(B C\) and \(v\), and outputs 1 and the output of \(A\), respectively. The new limit is \(B C v\,\theta(v)\theta^2(v)\cdots\), as required. This proves both 1 and 2.

## 2. Complementary pairs and a cycle of laws

Let \(X_W\) consist of the bilateral rows all of whose finite words occur in \(W\). The horizontal map is shift by one site. All limits of empirical laws on intervals of lengths tending to infinity are invariant probabilities on this hull. At each fixed level, run lengths on the interior of the intervals are actual factors of \(W\). Thus run-length differentiation is defined throughout \(X_W\). The extra initial digit of \(K\) has no effect on this space.

Suppose there are finitely many horizontal ergodic laws. Then taking the sequence of run lengths at a typical run start **permutes** these laws. Write \(D\) for this permutation. For details see [the finite-cycle lemma, §2](finite_cycles.md). Inducing on run starts preserves ergodicity, then taking lengths is a factor map. For surjectivity, copy long generic segments for any desired law into \(W\), integrate there by taking all their runs, and take a limiting law of the resulting intervals. Observing its run lengths at starts gives the desired law. By extremality every ergodic component contributing to this lift gives that same parent. Finiteness gives bijectivity.

Suppose 3 fails. The compact invariant set \(X_W\cap\overline{X_W}\), where the bar denotes complementation, is nonempty. Center longer and longer complementary pairs and take limits. This set has an ergodic law \(e\). Both \(e\) and \(\bar e\) are ergodic laws on \(X_W\), and \(D(e)=D(\bar e)\). By injectivity,
\[
                               e=\bar e .                        \tag{2}
\]
So at least one law on a finite \(D\)-cycle is complement invariant. The next argument gives a quantitative word-count obstruction from any such cycle.

## 3. The extra factor in the word count

Take a cycle of length \(t\) and let \(b\ge1\) of its laws be complement invariant. Put
\[
      r=\left(\prod_{f\text{ in cycle}}\int y_0\,df(y)\right)^{1/t},
             \qquad \xi=\frac{b\log2}{t\log r}>0 .
\]
Then
\[
                       P(n)\gg\frac{n^{1+\xi}}{1+\log n}.          \tag{3}
\]
Only the existence of the cycle in \(X_W\) is needed for this step.

Use heights \(h\) divisible by \(t\). In one of the laws take the distribution at a typical \(h\)-cut, the beginning of an expansion through \(h\) run integrations. The row of top digits has that same law. The mean physical length of the tile at the cut is \(r^h\). Indeed the intensity of starts at one step is the reciprocal of the parent mean digit. Successive induction on starts multiplies these intensities, and a partition by the intervals between successive starts has mean length the reciprocal of the resulting intensity.

The first digit of the top row and the \(h\) entering colors form a key of length \(h+1\). **No individual such key has probability greater than \(2^{-bh/t}\).** To see this, descend from the entire top row one integration at a time, keeping the mark at the first site of its run. At a step whose output law is complement invariant, conditional on the parent row the first color is fair. Complementation interchanges the two possibilities, preserves run starts and leaves the parent row unchanged. Given the parent row and color, the entire output row is fixed. Conditioning also on higher cuts or rows does not change this argument, since they are functions of the parent row. At other steps use the upper bound one on either probability. Multiplying gives the assertion. This is the cut version of the [orientation calculation in the archive](../background/985.md).

By absence of triples the top digit is 2 with probability at least \(1/3\). By the mean-length bound at most \(1/6\) of the cuts have width greater than \(6r^h\). Hence at least \(2^{bh/t}/6\) distinct seed-2 keys have width at most \(6r^h\). All these keys occur in \(W\). At fixed height a marked start and its key are checked in a bounded raw neighborhood by following the run starts and lengths successively, and each such neighborhood in the hull occurs in the word.

Choose the largest nonnegative multiple \(h\) of \(t\) with \(6r^h<n/4\). This supplies \(\gg n^\xi\) distinct keys. At one actual occurrence of each continue the integrations until the first width at least \(n/4\). Widths then lie in \([n/4,n/2)\), since each step multiplies by at most two. The possible stopping heights number \(O(1+\log n)\) by uniform geometric growth from seed 2. Thus at some **one** height we have
\[
                         M\gg n^\xi/(1+\log n)
\]
different complete tile keys of these widths.

Here we use the [bounded reconstruction lemma, §5](classical_complexity.md), also detailed in [the independent proof, §4](sparse_to_finite.md). For any one fixed height, a length-\(n\) word containing such a complete tile allows only a bounded number of possible (key, offset) pairs, uniformly in the height and the word. In brief, differentiate back to a fixed number of levels above the single seed. The inner part of that short expansion survives, as three letters of margin on either side cover a one-site loss at each differentiation. Its index and the fixed first few colors recover the cut by retracing the runs. Apart from boundedly many boundary indices, candidates can be grouped by index modulo the short expansion length so the corresponding full tiles are disjoint, and at most four fit in a group.

Choose one occurrence of each key in the word. These tiles are disjoint and at most four start before position \(n\). Each remaining one supplies at least \(n/2\) windows by varying its offset. The reconstruction bound gives \(P(n)\gg n(M-4)\), proving (3).

## 4. Why a morphic presentation cannot have this growth

We include an elementary upper bound for this application, so we do not need to assume the substitution has constant length, is primitive, or even has all letters growing. Suppose either word has the form \(\tau(\theta^\infty(A))\). The [bounded-power argument and growth lemma](macro_repeats.md) and [bounded-gap argument](finite_cycles.md) give the following facts after taking a fixed power and discarding inaccessible letters.

* The lengths \(l_j(a)=|\tau\theta^j(a)|\) are bounded or grow at least geometrically. For the latter assertion, if some unbounded letters had only polynomial growth, a terminal class among such letters would have radius one. After powering a letter there has a single self-copy surrounded by bounded descendants. Their images are eventually periodic as finite words. Unbounded growth would give arbitrarily high powers, impossible in this word.
* In the partition into images of level \(j\), the gaps between images of consecutive growing letters have bounded output length, uniformly in \(j\). Trace a gap to the split of their last common ancestor. Only bounded-letter suffixes and prefixes accumulate on the two sides, and their output words are eventually periodic away from bounded end regions. Again a long gap would contain high powers.
* There are finitely many ergodic laws on \(X_W\). Along a common subsequence of levels take limiting laws of the growing blocks, using cyclic boundary conditions. Every ergodic law lies in their convex hull, by copying longer and longer generic intervals and counting complete blocks. Bounded gaps and endpoints give vanishing error. Extremality gives finiteness.

For clarity, we give the word-count step separately. For a large \(n\) choose \(j=O(\log n)\) so all growing level-\(j\) blocks have length at least \(n\). Windows that cross from such a block to the next, or touch a gap, have \(O(n)\) possibilities. Specify the adjacent letters, the bounded gap word and the offset. Windows contained in an individual level-\(j\) block can be followed down to the first split where they meet two or more child images. At a fixed remaining level there are at most \(C n\) such words, because each parent letter has a fixed finite list of joins and the offset to a join has at most \(n\) choices. The bottom images of individual letters have bounded lengths. Hence
\[
                             P(n)=O(n\log n).
\]
This contradicts (3). Thus 1 or 2 implies 3 by §2. Together with §1 this proves Theorem 1.

If the ergodic laws are finite and \(W\) is not morphic, then condition 3 fails by §1, so the argument in §§2–3 proves Theorem 2 with any \(0<\delta<\xi\). Finally a linear subsequence implies finiteness of ergodic laws by the elementary packing of [generic segments](finite_cycles.md). For any fixed number of distinct laws, generic length-\(2n\) segments supply disjoint groups of length-\(n\) factors for large \(n\), since every window in such a segment has statistics close to its law. Each group contains at least \(n/15\) distinct words by the power bound. This proves (1).

## 5. Consequences and limits

* Under **any** morphic presentation, each ergodic law of the hull has a period-two factor. In fact the local parity in 4 toggles at each step. No ergodic law in this hull can be complement invariant, and the hull is disjoint from its complement.
* If the ordinary frequency of 2 exists and is rational, [the arithmetic obstruction](macro_repeats.md) excludes morphicity. Hence complementary pairs and odd-displacement equal pairs must then have unbounded lengths. This uses only the ordinary prefix limit. It does not give complement invariance of the full language.
* If the ordinary frequency exists at all, [the automatic obstruction](automatic.md) excludes every integer-base automaton. Without assuming existence, any such automaton would require the local parity rule of 4 and all the other conditions of Theorem 1.

Neither finite computation nor this criterion decides whether the required bound on complementary pairs exists.

The [finite test through \(2\cdot3^{33}\) digits](opposite_words.md) finds a pair at an odd shift agreeing for **1,091,958,409 digits**, and a pair complementary for **1,637,939,331 digits**. The first number is a strict lower bound for \(m\) in condition 4. The [recurrence argument](linear_recurrence.md) describes what the arithmetic mean and visits to the initial key would have to do under the additional linear bound.

The [finite horizon lemma](best_line.md) quantifies Theorem 1. In the nonmorphic case the largest complementary pair in the prefix of length \(N\) has length \(\gg_u(\log N)^{1/u}\) for every \(u>d\), where \(1+d\) is the smooth language exponent. In the morphic case the same note proves that even the best affine fit of prefix counts has maximum error \(\gg\log N\).
