# Testing for a row with two branching ends in the classical language

16 December 2026 · Proposed proof for review

Let \(X\) be the full bilateral smooth shift and \(X_W\) the part whose every finite word occurs in the classical \(W=221121\ldots\). Say that a row has a left partner if a row on a **different shift orbit** agrees with it far enough to the left, after a translation. Define a right partner similarly. The two partners can be the same orbit. Unless otherwise indicated they are allowed to be anywhere in \(X\).

The maps \(F(p)=S(p)+1\) and \(G(q)=S(q)-1\) act on actual cuts in \(W\), with \(S(n)=\sum_{i<n} W_i\). The [split comparison](split_maps.md) gives functions \(f,g\) obtained by pulling their iterates back to the initial scale. Here is a connection between that arithmetic and the occurrence of infinite rows.

**Theorem 1.** Suppose \(W\) is morphic. Then the following two conditions are equivalent.

1. Some row of \(X_W\) has a partner at each end.
2. For two integer cuts \(p\ge0,\ q\ge1\) one has \(3\le G^j(q)-F^j(p)\le5\) at every \(j\ge0\).

Either condition implies the other with partners in the full smooth space as stated. There is no claim that both partners constructed from condition 2 belong to \(X_W\). The implication from 2 to 1 holds without morphicity.

**Theorem 2.** Suppose \(W\) is morphic. Assume there is a row of \(X_W\) outside every minimal subsystem which agrees on each tail with some uniformly recurrent row. The two minimal subsystems need not be different. Then there is an actual occurrence of \(1221\) at \(p\) in \(W\) such that
\[
   p_0=p,\quad p_{j+1}=S(p_j)+1,\quad
   c(p_{2j})=c(p_{2j+1}) \quad (j\ge0),\qquad c(x)=2-(x\bmod2).       \tag{1}
\]
The colors in (1) are periodic and nonconstant. At each even step the word from \(p_{2j}\) starts with 1221. In particular \(f(p)=g(p+4)\). Equivalently, the number of twos in the prefix ending just before \(p_{2j}\) is odd for every \(j\).

These are conditional tests. In particular we have not shown that an arbitrary nonminimal substitution system must contain a row with the specified two tails. A [finite calculation](split_search.md) rules out both kinds of trajectories for \(p<2^{24}\).

## 1. From an actual trajectory to a row

Start with condition 2. Mark the cut \(p_j=F^j(p)\) in \(W\). Its distance from the origin tends to infinity. By compactness take a sequence \(j\to\infty\) along which the marked words converge on every bounded window and the distance to the second mark \(q_j=G^j(q)\) is fixed. The limiting row belongs to \(X_W\).

Look leftwards from \(p_j\). Its first outward digit is \(c(p_{j-1})\), preceded in the original order by the integration of the entire earlier prefix. Thus in outward order the rule is to prepend the indicated digit to the integration of the old ray starting with the opposite color. At \(q_j\) the same rule holds looking right, with first digit \(3-c(q_{j-1})\). After \(h\) steps the first \(h\) outward digits are independent of the old ray. Taking a further subsequence to fix every finite color history, each limiting flank has precisely the [branching-ray form](classical_orbit.md#individual-left-branching-rays)
\[
             P(i\alpha)=i I_{3-i}P(\alpha).
\]
Each such ray has both choices of the next digit in \(X\), so the actual row has a partner at both ends. An eventual equality up to a second translation would give a periodic tail and is excluded by [bounded powers](macro_repeats.md). This direction used only actual cuts.

## 2. From a row to an actual trajectory

Now suppose \(W\) is morphic. The [complement criterion](complement_criterion.md) gives a finite set of phases
\[
               v(p)=(c(p),c(S(p)),c(S^2(p)),\ldots)
\]
which are determined by a fixed number of digits beginning at \(p\). These phases are defined at every cut of \(X_W\), by copying a sufficiently long right context. Integration using the first color at a cut gives a row in \(X_W\), by integrating successively longer such copies there. This is the only orientation giving a row in \(X_W\), since that space is disjoint from its complement. Conversely differentiating any row in \(X_W\) again gives a row there.

Given a left partner and a right partner for a row, use the cut of first difference on the left and the cut immediately after the last difference on the right. Differentiate all three rows. Any two sharing an end remain distinct on orbits and again share that end by [the tail lemmas](tails.md). Reintegration tightens their cuts exactly as in §1. This remains true for two different alignments with the same partner, since the common row has a uniquely specified orientation. The partners themselves are not required to have phases in the finite set.

At sufficiently high ancestors, the word between the cuts has length 1 through 8. Indeed a nonpositive length decreases by at least two at every integration and a length at least 9 increases by at least one. Neither can persist from arbitrarily high levels to a fixed observed separation. At these ancestors the state consisting of the intervening word \(u\) and the phase \(v=i\beta\) at its start evolves **deterministically** by
\[
            (u,i\beta)\ \longmapsto\
                \big(I_i(u)[1:-1],\,\beta g_i\big).                \tag{2}
\]
Here \(g_i\) advances the remaining color list by reading one digit \(i\). The first deleted site accounts for that advance. There are only finitely many such states. In an infinite ancestry a state must recur. Between repetitions it is on a directed cycle, and determinism makes the entire subsequent trajectory follow the cycle as well. The [central-word table](tail_network.md#1-splits-and-a-central-interval) has only lengths 3, 4 and 5 on its cycles.

Take a sufficiently long right word at one of the left cuts to determine the whole intervening word and its phase. It occurs at some \(p\) in \(W\). With \(q=p+|u|\) the rule (2) is now exact in \(W\) for all forward steps. This proves the converse and also shows that an **exactly periodic** choice of states is possible.

## 3. When both outside partners are uniformly recurrent

A bilateral row is uniformly recurrent exactly when its orbit closure is minimal. This property passes in both directions through run differentiation. In one direction induce on the nonempty clopen set of run starts in a minimal system. The return map there is minimal, and taking run lengths is a factor. In the reverse direction attach the two possible alternating colors to a minimal parent row. Each orbit closure of this extension is minimal. Indeed for a minimal shift \(T\), a minimal set for \(T^2\) and its translate cover the space, and are either equal or disjoint. Keeping the color fixed under \(T^2\) proves the assertion. Replacing each colored site by its one or two children is a tower with bounded continuous heights over that orbit closure. It is minimal, and reading the child letters gives the integrated row.

Use the hypotheses of Theorem 2. The two outside partners are necessarily distinct from the middle orbit. They belong to \(X_W\) since all words of either occur arbitrarily far along its common tail. At every ancestor, the middle row is nonminimal and each outside row minimal. Two different minimal rows sharing a tail belong to the same minimal system. That observation alone does not give minimality for a third row agreeing with them outside a finite center.

Specifically, if at a high ancestor the component is one of the classical triples or alternating pairs at its root, every partner of that root orbit agrees with it on both tails, possibly with a relative displacement. A minimal partner and a nonminimal middle orbit are possible in principle. We explain next why these roots are excluded in this application.

* For the classical triple the three rows have the same right tail \(Q=W[1:]\) up to shifts. Uniform recurrence of one implies \(Q\) has all its finite factors in the same minimal system. Consequently the entire bilateral hull \(X_W\) is this minimal system. Every factor of a bilateral hull row occurs arbitrarily far in \(W\), as is seen by extending to the left before copying the word. This contradicts nonminimality.
* At the alternating root the two center choices are cyclically exchanged after **two** integrations with the specified orientations. For example \(11212\) gives \(21121\) in color 1 and then \(21211\) in color 2. The common flanks evolve with the same orientations. The other phase of this cycle gives the same exchange with the order of colors reversed. Minimality is therefore identical for the two rows.

Here it suffices to work at the roots. By the [agreement classification](tail_network.md), any eventually constant or eventually alternating split history reaches the corresponding root after sufficiently many differentiations. At a root triple use the earlier split if one chosen partner has its first difference later. In the alternating case the two partners coincide on orbits, and the exchange argument still applies.

The only remaining cycles of (2) pass through 1221 with both colors used. Departure from 1221 in color 1 yields 2211, and departure in 2 yields 1122. To return to 1221 the next color must be identical. The state cycle gives periodicity. Copy at 1221 as in §2 to obtain (1). The intervening length is always four, so the exceptional 212 case of the [split comparison](split_maps.md) is excluded. Finally \(S(x)=x+\#_2(W[0:x])\) gives the parity formulation.

## 4. A restriction for an automatic presentation

If \(W\) is automatic, the period \(s\) of the colors in (1) must be even and satisfy \(r^s=b^u\) for some positive integer \(u\), with \(r\) the long-chain speed and \(b\) the primitive integer base of the [automatic theorem](automatic.md). One can take the least period. Indeed a change of color occurs only at a pair boundary, and at least one change occurs. This forces any period to be even. The central words and the two flank histories then repeat with that period, so the corresponding two-sided middle orbit returns under \(s\) derivatives. The minimal systems of the tails therefore return too, since the words occurring arbitrarily far out on the respective tails determine these systems.

Each such minimal system is uniquely ergodic under the automatic hypothesis, as in the [closed-class argument](boundary_orbits.md#3-a-restriction-on-automatic-words). Over \(s\) integrations the product of the rational mean digits thus equals \(r^s\), using the uniform width estimate at a common multiple of the two depths. It is rational and an algebraic integer. Multiplicative dependence with the base gives \(r^s=b^u\) by prime factorization. No ergodicity hypothesis about the full smooth shift is involved.
