# What an integer-base automaton would require

16 December 2026 · Proposed proof for review

Consider a deterministic finite automaton with output (DFAO) reading the ordinary base-\(k\) expansion of the index, \(k\ge2\), to give the digit of \(W=221121\ldots\) or \(K=1W\). Set \(S(n)=\sum_{i<n}W_i\). Write \(k=b^a\) where \(a\) is maximal, so \(b\) is an integer which is not a proper power.

**Theorem.** If such an automaton exists, all of the following hold.

1. **The ordinary digit frequency fails to exist.** Thus even the existence part of the classical density question would exclude every integer-base automaton.
2. The long-chain speed \(r\) in [the finite-cycle theorem](finite_cycles.md) is irrational. For every cycle of ergodic laws contributing to a prefix limit, of length \(s\), one has
\[
                             r^s=b^u                             \tag{1}
\]
   for a positive integer \(u\). Some \(t\ge1\), \(\Lambda=r^t\in\mathbb N\) and \(\delta>0\) satisfy
\[
    S^t(i+n)-S^t(i)=\Lambda n+O(n^{1-\delta})
                          \qquad\text{uniformly over }i\ge0.        \tag{2}
\]
3. \(W\) admits a finite substitution whose single steps are the **actual run integrations**. The infinite keys at its sites have only finitely many values, all eventually periodic as lists. This substitution needs at least 10,859,669,901 used states by [the key census](finite_keys.md). A separate test of [aligned blocks](automatic_blocks.md) bounds the size of the input automaton itself.

The assertions are necessary conditions. The [bounded-error criterion](bounded_cuts.md) strengthens (2) to a constant error and gives a converse in combination with low complexity. The case of nonconvergent digit frequencies remains open.

## 1. Elementary facts about automatic words

We may use the most-significant-digit convention with leading zeros allowed. Reversal of the finite regular languages for the output digits changes the direction of reading, possibly changing the number of states. Shifting an automatic word by one site preserves automaticity. For instance in least-significant-digit order it suffices to apply finite-state addition with a carry, using an extra final place as needed. Thus it is enough to study \(W\).

For each accessible state \(x\), list the successors under \(0,\ldots,k-1\) in that order to form \(\sigma(x)\). Iterating from the initial state, which loops on 0, and reading the output labels produces \(W\). The substitution has constant length \(k\). In particular \(P_W(n)=O(n)\). For \(k^{j-1}<n\le k^j\) every window lies in two adjacent level-\(j\) blocks, with at most \(k^j\) offsets for each ordered pair of states.

For any real output \(f\) on the states, the averages in the \(j\)-blocks form the vector \(M^j f\), where \(M\) counts the transition probabilities for uniform random input digits. After a common powering, \(M^{mj}\) converges to a rational matrix. Indeed its closed classes split into primitive stochastic matrices, each with a unique rational stationary probability, and the transient block decays geometrically, with the total absorption probabilities given by a rational inverse. Convergence is exponential by the finite-dimensional spectral decomposition.

If the automatic output has an ordinary mean, the blocks starting at zero of lengths \(k^{mj}\) therefore give a rational mean for rational output. Applied to the digit this contradicts [the return-length obstruction](displacement_rank.md) with \(t=1\). This proves assertion 1.

Two refinements will be used below.

* Every horizontal ergodic probability on the bilateral hull of \(W\) has rational digit mean. In fact, take a common subsequence of the empirical level-\(mj\) blocks from all states on which their row laws converge. All limiting digit means are rational by the preceding calculation. Every ergodic probability belongs to the convex hull of these limiting laws, by copying a long generic segment and partitioning it into complete blocks, as in [the finite-cycle argument, §1](finite_cycles.md). Extremality proves the claim.
* For any bounded automatic output with ordinary mean \(c\), the error in the sum on **every** interval of length \(n\) is \(O(n^{1-\delta})\) for some \(\delta>0\). Each accessible state occurs at some fixed position \(p\), so its \(j\)-block mean tends to \(c\), by taking the difference of prefixes of lengths \(p k^j\) and \((p+1)k^j\). Thus \(M^j f\to c{\bf1}\) in every coordinate. The exponential rate on each residue class gives a discrepancy of \(O(k^{j(1-\delta)})\) in complete blocks, with \(0<\delta<1\). Decompose an interval into maximal contained \(k\)-adic blocks. There are at most \(2k\) per scale, giving the bound by geometric summation.

## 2. The cycle products

The [finite-cycle theorem](finite_cycles.md) gives a common long-chain speed \(r\in(1,2)\) and some \(t\) with \(S^t(n)/n\to r^t\). It gives integrality of \(r\) over \(\mathbb Z\), so \(r\) is irrational. On each contributing cycle, \(r^s\) is the product of its digit means. By §1 this is rational and hence a positive integer. By [the repetition theorem](macro_repeats.md), \(r\) is multiplicatively dependent with \(k\), since the level lengths are powers of \(k\). Prime factorization now gives (1). In detail the vector of prime exponents of \(r^s\) is proportional over the rationals to the vector for \(b\), whose entries have greatest common divisor one. Thus the proportionality factor is an integer.

## 3. Uniformity at depth \(t\)

The width sequence
\[
                         V_i=S^t(i+1)-S^t(i)
\]
is automatic. A sequential finite transducer on the digits of \(W\) keeps the \(t\) entering colors at the current cut. Reading the next digit expands its run through those \(t\) integrations, outputs the width and updates the colors. There are finitely many states and the initial colors are all 2.

For completeness, a sequential finite-state transformation of an automatic sequence is automatic. For each substitution state \(x\) let \(T_j(x)\) be the transition map on the transducer states obtained by reading its entire coded \(j\)-block. The tuple \(T_{j+1}\) is computed by composing entries of \(T_j\) in substitution order. The tuples are eventually periodic. When given a base-\(k\) index, descend from the initial state along its digits. At each step apply the maps of all skipped siblings, using the tuple for the number of digits still to come. This recovers the entering state at the desired site. The annotations by remaining tuples can be verified by a finite automaton using the adjacent recursion and the prescribed final tuple \(T_0\). Guessing them and projecting out the annotations gives a regular input language for each output, as required.

The prefix mean of \(V_i\) is \(\Lambda=r^t\) since the sum telescopes. The second refinement in §1 therefore gives (2). With \(P_W(n)=O(n)\), [the finite-key theorem](finite_keys.md) proves assertion 3.

## 4. A numerical restriction on periods

The [whole-stack estimates](stack_bound.md) imply
\[
                  \frac{3Q-1}{2Q}\le r\le\frac{3Q+1}{2Q}
                         \qquad (Q=8192).
\]
Indeed every sufficiently long prefix has mean in an arbitrarily small enlargement of this interval. The same bounds then hold for the geometric average along long chains. For a given \(s\), testing (1) requires only integer powers. The first arithmetically possible periods at this precision are as follows.

| Condition on \(r^s\) | First \(s\) | First candidate \(r^s\) |
|---|---:|---:|
| Any integer | 14 | 292 |
| Power of 2 | 53 | \(2^{31}\) |
| Power of 3 | 84 | \(3^{31}\) |
| Power of 10 | 159 | \(10^{28}\) |

[Integer checks](verify_automata.py) use no logarithmic rounding. These are lower bounds on the lengths of contributing cycles, not examples of such cycles. In a base-\(k\) automaton each contributing ergodic law requires a distinct limiting block law, so the period also gives a lower bound on the number of states in the leading-zero convention.

## 5. The form of the nonconvergence

The [profile theorem](automatic_profile.md) gives a more precise prediction. The sums \(S(n)\) would stay within a bounded distance of one continuous increasing function \(F(n)\) with \(F^t(x)=k^a x\). It would have finitely many rational slopes off a closed exceptional set of dimension less than one. Each ergodic law on the hull would have bounded digit discrepancy around its own rational mean. Every suffix of the actual word would begin with a word of zero upper Banach density, with a power saving uniform over translated intervals. The [initial-key count](linear_recurrence.md) separates this last obstruction from ordinary recurrence.
