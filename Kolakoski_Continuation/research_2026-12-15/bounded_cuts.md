# An automaticity criterion using bounded errors at the run cuts

16 December 2026 · Proposed proof for review

Let \(k\ge2\) be an integer. Write \(W=221121\ldots\), \(K=1W\), \(S(n)=\sum_{i<n}W_i\) and \(P(n)\) for the number of different length-\(n\) words occurring in \(W\). Use the keys
\[
          x(p)=(W_p,c(p),c(S(p)),\ldots),\qquad c(p)=2-(p\bmod2).
\]

**Theorem.** The following three conditions are equivalent.

1. \(W\) is \(k\)-automatic, or equivalently \(K\) is \(k\)-automatic.
2. \(\liminf P(n)/n<\infty\) and there exist integers \(t,a\ge1\) with
\[
                 \sup_{n\ge0}|S^t(n)-k^a n|<\infty.                \tag{1}
\]
3. Only finitely many keys \(x(p)\) occur, and (1) holds.

In particular the base can be left unspecified by replacing \(k^a\) in this test by an arbitrary integer \(m\ge2\). No recurrence hypothesis is necessary. The proof gives a precise reason to ask for a **bounded** error in (1).

## 1. A bounded number of residues

Suppose \(W\) is \(k\)-automatic. Fix \(t\ge1\). At every scale \(B=k^j\),
\[
             \#\{S^t(pB)\bmod B:p\ge0\}\le H_t                   \tag{2}
\]
with a constant independent of \(j\).

Indeed the \(B\)-blocks starting at multiples of \(B\) have at most \(d\) values, where \(d\) is the number of states of a most-significant-digit automaton with leading zeros. Each such block expands through \(t\) integrations with at most \(2^t\) choices of first colors. The first \(B\) letters of the expansion are a word of length \(B\) starting at \(S^t(pB)\). There are at most \(2^t d\) possibilities. This word lies in a pair of adjacent aligned \(B\)-blocks, with at most \(d^2\) possibilities for the pair. In a given pair the same word cannot begin at two offsets at distance at most \(B/14\) by [the power bound](macro_repeats.md). Thus \(H_t=15\cdot2^t d^3\) suffices.

## 2. From a limit to bounded error

By [the automatic cycle and width argument](automatic.md), some \(t\) satisfies \(S^t(n)/n\to m\) where \(m\) is an integer power of \(k\), after multiplying \(t\) by a fixed positive integer if necessary. Indeed \(r^s=b^u,\ k=b^a\) on a contributing cycle, and any multiple of a depth with an existing limit again has a limit, the corresponding power. The same argument gives
\[
     \sup_{p\ge0}|S^t((p+1)B)-S^t(pB)-mB|=o(B).
\]
Fix **one** power \(B\) so large that the left side is \(<B/(H_t+1)\). Follow the walk on the residues in (2), with each step assigned the signed integer
\[
                  S^t((p+1)B)-S^t(pB)-mB .
\]
The step agrees modulo \(B\) with the change of vertex. Any simple directed cycle has at most \(H_t\) edges. Its weight is both divisible by \(B\) and of absolute value less than \(B\), hence zero. Remove simple cycles successively from any finite beginning of the walk. The remaining simple path has total weight of absolute value less than \(B\). Consequently
\[
                  |S^t(pB)-mpB|<B\qquad(p\ge0).
\]
Between grid points the increments of \(S^t\) are at most \(2^t\), so (1) holds. Linear complexity is elementary for automatic words, proving \(1\Rightarrow2\).

If (1) holds, all translated intervals of length \(n\) have expanded lengths \(k^a n+O(1)\) at depth \(t\), by subtraction. The [finite-key theorem, §§2–3](finite_keys.md) now gives \(2\Rightarrow3\). Indeed infinitely many keys would force \(P(n)\gg n\log n\).

## 3. A finite decoration by future errors

Suppose condition 3 holds. Put \(m=k^a\), \(f=S^t\), \(e(p)=f(p)-mp\), \(|e(p)|\le C\). On the finite alphabet of keys use the compatible substitution of [the finite-key theorem](finite_keys.md), raised to the \(t\)-th power. Denote this substitution by \(\eta\). It is nonerasing and the word of states \(x(0)x(1)\ldots\) is fixed. The image of position \(p\) begins at \(f(p)\).

The extra label
\[
                      E(p)=(e(f^j(p)))_{j\ge0}                     \tag{3}
\]
takes only finitely many values, each eventually periodic. Let \(M\) be the incidence matrix of \(\eta\), with images as columns, and \(v_p\) the vector of original state counts in the prefix of length \(p\). Then
\[
          e(f^j(p))={\bf1}^{T}(M-mI)M^j v_p .
\]
All these sequences obey the same monic integer recurrence by Cayley–Hamilton, and all their entries are integers in \([-C,C]\). The first \(\dim M\) terms determine the future, proving the assertion.

The label of the first child is obtained by shifting (3). To move to the next position use
\[
       E(p+1)_j-E(p)_j=|\eta^{j+1}(x(p))|-m|\eta^j(x(p))|.
\]
Thus the children and all their labels are determined by the parent state and label. We may further include the next two **original** states as right context. Their images supply all needed child context since \(\eta\) is nonerasing. Denote the resulting finite substitution by \(\widehat\eta\). It still partitions precisely at \(f(p)\).

## 4. Integer lengths and equal-size images

Define
\[
    L(p)=\lim_{j\to\infty}m^{-j}f^j(p)
         =p+\sum_{j\ge0}m^{-j-1}E(p)_j.
\]
The series converges uniformly in the error term, \(|L(p)-p|\le C/(m-1)\), and \(L(f(p))=m L(p)\). By eventual periodicity the finitely many differences \(L(p)-p\) are rational. Fix a common denominator \(D\ge1\). On the decorated state \(z(p)\) we know the bounded integer \(d(p)=D(L(p)-p)\). Assign width
\[
                  w(p)=D(L(p+1)-L(p))\ge0 .
\]
This is a nonnegative integer depending only on the **original** state, since the unscaled difference is the limit of \(|\eta^j(x(p))|/m^j\). The widths of all children of a state sum to \(m\) times its width. A zero-width state therefore has only zero-width children.

Every digit 2 has positive width. Indeed its expanded length tends uniformly to infinity, and any interval \([u,v)\) satisfies \(L(v)-L(u)\ge v-u-2C/(m-1)\). Apply this after sufficiently many integrations grouped in powers of \(t\), then use \(L(f(p))=mL(p)\). In particular the initial state has positive width and no more than two consecutive widths vanish, by absence of triples.

Replace each state \(z\) of positive width \(w\) by a row of \(w\) symbols \((z,0),\ldots,(z,w-1)\), and erase zero-width states. The analogous row for its list of children has length \(mw\). Split this row into \(w\) successive pieces of length \(m\), assigning the piece of index \(i\) to \((z,i)\). This is a constant-length substitution on the used symbols. The infinite row of symbols is fixed, since the deleted states have only deleted children. Its first symbol maps to a word beginning with itself. Thus the row is \(m\)-automatic.

## 5. Recovering the ordinary indexing

At position \(D L(p)=Dp+d(p)\) of the new row, the symbol \((z(p),0)\) marks the start of a positive-width state. It gives the original digit at \(p\) and those of the following at most two zero-width states, which are determined by its right context. These lists partition \(W\).

To recover \(W_q\), take the finite union over the possible marker symbols and the offsets \(i\in\{0,1,2\}\) covered by their respective lists. Test \(q\ge i\) and that the given marker occurs in the row at
\[
                           D(q-i)+d
\]
with \(d\) the displacement of that marker, excluding negative arguments. This is an automatic test. Multiplication by a fixed integer and addition of a fixed integer have regular digit relations by finite carries, and the row is automatic. Exactly one list and offset cover \(q\). Hence the original word is \(m\)-automatic. Finally \(m=k^a\), so grouping base-\(k\) digits into packets of length \(a\) after padding on the left gives \(k\)-automaticity. This proves \(3\Rightarrow1\).

The criterion concerns the existence of a **single fixed pair** \((t,a)\) with a finite error bound. A good fit over any finite range of tested lengths cannot verify it.
