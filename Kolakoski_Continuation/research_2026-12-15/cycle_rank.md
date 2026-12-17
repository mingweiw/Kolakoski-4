# The action of run integration on cycles of cuts

16 December 2026 · Proposed proof for review

This note, [the junction argument](junctions.md) and [the integer test](twelve.md) give a lower bound for the size of **any** substitution presentation of \(W=221121\ldots\) or \(K=1W\). The substitution's iterates may have no direct relationship to the runs.

## 1. Edges, vertices and laws

Assume morphicity. By [the complementary-pair criterion](complement_criterion.md), the infinite keys are finite in number and for some \(m\) each length-\(m\) word in \(W\) has only one starting parity. At a cut before position \(p\) the phase is the list
\[
 v(p)=(c(S^j(p)))_{j\ge0},\qquad
 S(p)=\sum_{i<p} W_i,\qquad c(p)=2-(p\bmod 2).
\]
A raw word of length \(m\) **on either side** of the cut determines the phase. On the right, integrate starting with the prescribed color and repeat. On the left, the parity of the beginning and the word length give the parity at the end. Integrate the word with the prescribed color, retaining its right end, and repeat. The new word has at least \(m\) letters. By finite context these labels extend to the two-sided hull.

The key \(x=av\) at a site of digit \(a\) is an edge from \(v\) to \(v g_a\), where \(g_a\) reads one digit through the decoders in [text order](phase_group.md). For a list \(v=i\psi\), with \(i\) a single digit, the relation is
\[
          (i\psi)g_a=\bar i\,(\psi g_i^a),\qquad \bar i=3-i .
\]
Let \(\sigma\) drop the first symbol of a list. Substitution on edges sends \(a i\psi\) to the first child \(i\psi\) and, if \(a=2\), the second child \(i(\psi g_i)\). The expanded path goes from \(\sigma v\) to \(\sigma(vg_a)\). These rules come from actual integrations in \(W\).

Consider an ergodic law with minimal support \(Y_0\) in a cycle of such laws of size \(s\), in integration order \(Y_0,\ldots,Y_{s-1}\). The derivative of law \(j+1\) is law \(j\), with indices modulo \(s\). The applications below have disjoint supports if \(s>1\). In the probability at run beginnings the parent row determines the color of the first run by the local parity rule. Indeed a sufficiently long context can be copied to \(W\) and read at its actual parent sites. Thus the supports integrate into one another. Differentiation on the shift orbits of these supports is bijective, with this integration as inverse. A shift of the parent simply moves the origin by whole runs. The shift orbits meant here consist of all translates of a bilateral row.

Make the phase graph on \(Y_j\), using its actual keys as edges and its actual phases as vertices. It is strongly connected by minimality. Use the same letter \(M\) for the edge map of one step from each graph to the next, extended to vectors by counting letters, with the input in the column. Use separate copies of all graphs. The boundary \(\partial x\) is the end vertex minus the start. For each graph \(G\), its rational cycle space is \(C(G)=\ker\partial\). We have \(\partial M=\sigma\partial\) with the linear vertex map on the right.

On \(G=G(Y_0)\) set
\[
    T=M^s|_{C(G)},\qquad V=\bigcap_{n\ge0} T^n C(G),\qquad b=\dim V.
\]
Thus \(V\) is the eventual image of the powers, and \(T\) is invertible there. Define \(\beta\) as the product of the \(s\) mean digits in the cycle, and \(r=\beta^{1/s}\). The edge probability vector \(z\) at a stationary site of \(Y_0\) belongs to \(C(G)\), and \(M^s z=\beta z\) by counting all children of a typical parent. Every entry of \(z\) is positive. Consequently \(\beta\) is the spectral radius on the whole edge space, is attained on \(V\), and bounds the moduli of all the eigenvalues. The characteristic polynomial on \(V\) is monic integral. Indeed a rational invariant subspace of an integer matrix has a rational characteristic polynomial whose roots are algebraic integers.

## 2. A trace identity with nonnegative counts

For all \(n\ge1\),
\[
        \boxed{\ \operatorname{tr}(T^n|_V)
            =1+\#\{\text{closed paths of }sn\text{ child choices at level 0
                         using at least one second child}\}\ .\ }      \tag{1}
\]
A path here starts with an edge of the phase graph and follows its children, with the starting point included in the count. The level in the formula specifies the initial graph.

Indeed the full edge trace counts all closed paths. The quotient by \(C(G)\) is the zero-sum vertex space since \(G\) is connected. Its trace is the number of fixed vertices of \(\sigma^{sn}\) minus one. The paths using only first children start on keys \(x\) with \(\sigma^{sn}x=x\). They are counted precisely by those fixed vertices. More explicitly, a periodic edge list of level 0 gives its phase \(\sigma x\), periodic in the same graph. Conversely the last step of the \(sn\) successive vertex shifts of a fixed vertex \(v\) produces the edge \(\sigma^{sn-1}v\) in graph 0 by taking a first child from that vertex at the last step. This is the unique periodic list with phase \(v\). Zero eigenvalues make no contribution to traces.

Equivalently there are nonnegative integers \(m_j\), with \(m_1\ge1\), such that
\[
   \operatorname{tr}(T^n|_V)=\sum_{j\mid n}j m_j,\qquad
   \det(I-zT|_V)=\prod_{j\ge1}(1-z^j)^{m_j}.                       \tag{2}
\]
Group a closed path into steps of \(s\) choices and classify by its least period in these steps. A primitive cycle of length \(j\) gives \(j\) starting points. Removing the all-first paths respects taking powers. Add one extra loop. The determinant formula follows by taking logarithms at zero.

## 3. Reversal and the two possible loop counts

Write \(A=2^\infty\), \(B=1^\infty\), and \(J\) for entrywise complementation of a phase. Reversal on formal keys is
\[
                    R(av)=a\,J(v g_a).
\]
It reverses the edge endpoints with \(J\) on vertices. Indeed \(Jg_aJ=g_a^{-1}\), by induction on truncations in the decoder recursion. The children of \(Rx\) are the reversals of the children of \(x\) in reverse order. In particular \(R\) intertwines the linear maps \(M\). A formal key here can be any infinite list, whether or not it occurs.

Two simple observations will be useful.

* A closed itinerary of first and second choices with prescribed successive seed digits has **at most one** possible initial key. If the next key is \(i\eta\) and the input has digit \(a\), the input is \(a i(\eta g_i^{-e})\), with \(e=0\) for a first choice and \(e=1\) for a second. This inverse step adds a symbol to a known prefix. Repeating around the cycle proves uniqueness.
* If an edge has phase \(A\), its first child is the key \(A\). If a vertex is \(B\), its first child key is \(B\), whose exit is \(A\). Once \(A\) occurs as a key in a minimal support, its iterates at heights divisible by \(s\) give arbitrarily long initial words of \(W\) there. This forces the whole hull of \(W\) to be that minimal support. In particular all the supports must then agree. The same conclusion follows for a key \(B\).

Suppose first \(s=1\). The only possible loop using a second child has seed 2 and child digit 2. Its exit phase is fixed by \(\sigma\), since the chosen child is last. The exit starts in 1, so it is \(B\). By uniqueness, \(m_1=1\) or 2, and 2 forces the whole hull to be minimal.

Conversely if \(A\) occurs, then \(B\) occurs. At an occurrence of phase \(A\), expand once. Immediately before the new cut the digit is 1, with exit \(A\), hence its key is \(B\) since \(Bg_1=A\) on phases. The cut is internal in a bilateral row. Immediately before \(B\), after another integration, there is a 2 with exit \(B\). The key with this digit and exit is unique, and it is its own second child. Therefore \(m_1=2\). In particular this holds if \(W\) is uniformly recurrent and \(Y_0\) is its full hull, since a fixed length prefix determines the initial key.

In this second case all keys are preserved as a set by \(R\). The edge of digit 2 with exit \(B\) is \(RA\), and both its expanded words and those of \(A\) have lengths tending to infinity. The former contain the reversals under \(R\) of all factors in the latter. Minimality ensures that the latter contain every key. The **only** possible key fixed by \(R\) is \(B\). The equation \(v g_a=Jv\) forces \(a=1\) since the second phase bit has to flip. For \(v=i\psi\), it then forces \(\psi g_i=J\psi\), so iteration gives the all-1 list.

Consequently in the full edge trace of \(M^n\) the contributions pair under \(R\), except for the single fixed key \(B\) contributing 1. The fixed vertices of \(\sigma^n\) pair under \(J\) without exception. Subtracting the quotient trace gives
\[
           m_1=2\quad\Longrightarrow\quad
           \operatorname{tr}(T^n|_V)\text{ is even for every }n,
           \quad m_j\text{ even for every odd }j .                \tag{3}
\]
The last assertion follows by induction over odd divisors in (2).

## 4. A two-cycle with an extra loop

Let \(s=2\) and suppose the supports are disjoint. If \(m_1>1\), then \(R\) interchanges the two key sets. In particular **\(r\) has degree at most \(b\)**.

To prove this, take a closed two-step path in (1) using a second child, with keys \(x_0,x_1\) and digits \(a_0,a_1\). If both digits are 2, two second choices would give an exit phase \(B\) by the last-child rule, impossible here. With one second choice, reversal exchanges the two choices. Uniqueness of the itinerary gives \(Rx_0=x_1\).

Otherwise relabel the starting point to have \(a_0=2,a_1=1\). Both choices are last children. The exit phases \(v_i\) shift to one another, starting in \(\bar a_{i+1}\). Thus \(v_0=2121\ldots\), \(v_1=1212\ldots\). It follows that \(Rx_0=2\,Jv_0=v_0\), which occurs as a first child key in the other graph, by taking the edge immediately after \(x_0\) in a row. The same is true with the indices exchanged.

In either case, even powers of the matched growing keys have unbounded lengths and eventually contain every key of their respective supports by minimality. Reversing these expansions proves the assertion on the key sets, including their incidence as edges. Thus \(RM\) acts on the cycle space of the first graph. Its square is \(M^2\), and it preserves \(V\). The eigenvalue \(r^2\) of that square gives an eigenvalue \(r\) or \(-r\) of a rational matrix of size \(b\), as claimed.

## 5. Testing the dimension by bounded sums

We will need an upper bound on \(b\) in terms of an arbitrary presentation. Here is the key observation. Assign a rational weight \(f(x)\) to each key of \(G(Y_0)\). If sums of these weights on **all intervals** of \(Y_0\) are bounded, then
\[
                               f|_V=0.                             \tag{4}
\]

Multiply by a denominator so the weights are integers. There is a continuous integer transfer \(g\) with \(f=g\circ H-g\) on \(Y_0\), where \(H\) is horizontal shift. Indeed take the closure of a bilateral orbit under \((y,l)\mapsto(Hy,l+f(y))\) starting at height zero, then a minimal compact invariant subset. It projects onto the minimal base. If a fiber contained two heights, the set and a nonzero integer translate would intersect, so would be equal by minimality, impossible for bounded heights. Its graph therefore gives the continuous transfer.

The transfer is locally determined by either one-sided ray at the cut. For two identical right rays the future weights agree and the transfers coincide after a sufficiently long shift by continuity and discreteness. Telescoping gives coincidence at the cut. For identical left rays the past weights agree since a key uses just its digit and the phase determined on the left. Shift backwards for the same conclusion. Compactness gives a fixed finite sufficient length on either side.

At a cut of given phase \(v\), integrate \(sn\) times. The first letter on the right after one step and the last on the left are prescribed opposite colors. Continue expanding these letters into the two sides, using the subsequent colors of \(v\) on the right and their complements in reversed order of reading the left side outwards. The side begun with a 2 grows uniformly to arbitrary length. Indeed two equal symbols integrate to a word containing both digits, and from length three the absence of triples ensures growth by at least \(\lfloor l/3\rfloor\) at length \(l\). Thus for large \(n\) the transfer at the lifted cut depends only on \(v\). Summing \(f\) across the \(sn\)-step expansion of any edge now gives a difference of vertex potentials, by telescoping. It vanishes on every cycle. This gives (4) by the definition of \(V\).

The [junction argument](junctions.md) uses (4) for a second, unrelated substitution. It also explains why short letters in that substitution need attention.
