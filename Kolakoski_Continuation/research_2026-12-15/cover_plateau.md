# When a shortest local sample forces the canonical counts

17 December 2026 · Proposed proof and finite tests

The [four shortest samples](cover_paths.md) use a word graph that can have millions of vertices. Here is a much smaller graph for the **local circle** problem in a whole interval of lengths. It determines both the price of seeing every smooth word and whether every minimum already gives the exact canonical frequencies. Those questions have different answers.

Take \(b_i,B_i\) to be the least and greatest lengths of the \(i\)-fold padded integrals of the empty word, with \(b_0=B_0=0\). Fix
\[
                   B_{h-1}+2\le n\le b_h+1,\qquad h\ge1.
\]
No assumption is made that these intervals stay nonempty indefinitely. A circle must contain every smooth word of length \(n\) and have no nonsmooth window through length \(n\). The [exact-frequency construction](circular.md) gives a sample of \(D_h=2\cdot3^h\) sites.

## 1. A weighted traversal on \(2^h\) vertices

Use the [graph for counting exact circles](circle_graph.md). A vertex \(v\) consists of a digit and \(h-1\) entering colors at its cut. Let \(L(v)\) be the length obtained by **literal** integration of that digit at those colors. Advance the colors past the digit. Write \(S(v)\) for the next vertex if the next digit is the same, \(D(v)\) if different. Both maps are permutations. For this note a letter \(D\) with no subscript denotes the change map.

Let \(\ell(v)\) be the length of the shortest lift of a triple with this middle digit and list. That is, lift through the \(h-1\) steps with just the compulsory guards. The [interior argument](circle_graph.md) shows independence of both neighbors, including the case of a forbidden triple. Call \(v\) protected if \(\ell(v)\le n\).

Use two distinguishable outgoing edges at each vertex.

* A change goes to \(D(v)\), with cost \(L(v)\).
* A stay goes to \(S(v)\), with cost \(L(v)\), if that target is unprotected. If protected, the edge combines the stay and the forced change. It goes to \(D(S(v))\), with cost \(L(v)+L(S(v))\).

**Theorem 1.** The minimum length of a local circle is exactly the minimum cost of a balanced integer edge vector using **each edge at least once**. Every such vector gives a covering circle. There is a one-to-one correspondence between these edge vectors and the attainable vectors of length-\(n\) word counts.

**Necessity.** The periodic extension of the raw circle admits \(h-1\) cyclic readings of complete runs. Indeed a triple first arising at depth \(j\le h-2\) lifts to a forbidden raw word of length at most \(B_{j+1}+2\le n\). This is the same containment argument as for exact circles. For every vertex, both possible following digits are required, since the two-letter lifts have lengths at most \(B_{h-1}+2\). Likewise, at a protected vertex the three admissible patterns of two consecutive moves must all occur, and two consecutive stays are impossible. The admissible patterns are change-change, change-stay and stay-change. Contract every stay ending at a protected vertex with the following change. Each stay is still counted. The change-change requirement leaves at least one uncontracted change at every protected vertex. At an unprotected vertex all changes are uncontracted. The cost counts precisely the raw digits.

**Sufficiency.** The graph is strongly connected by the phase-graph argument in the [earlier proof](circle_graph.md). Take an Euler circuit of the multiplicities, expand contracted edges and integrate through the remaining \(h-1\) levels. There is no phase mismatch at the seam. Every top pair occurs. At a protected center all three legal transitions occur, since a change emitted as an uncontracted edge must have been preceded by a change there. No triple of identical digits occurs with a protected center.

For clarity, here is why this covers exactly the required language. A forbidden raw factor of length at most \(n\) must yield a triple during differentiation. It cannot do so before row \(h-1\). At row \(h-1\) that triple would have a protected center. Nor can a factor of length at most \(n\) reach a nonsmooth row of height beyond this with no earlier triple. A factor on row \(h-1\) whose derivative has length at least two contains at least two retained runs. The corresponding two digits on row \(h\) lift back with the minimum guards, hence require at least \(b_h+2\) raw sites by the shortest-interior argument. This remains valid if other runs outside the retained pair have length greater than two, since only one bordering site is used.

For coverage, all digit and phase choices at height \(h-1\) occur, so projection and the cut description give every required word of height at most \(h-1\). At height \(h\) the remaining top pattern after \(h-1\) derivatives is an unequal pair, an equal pair with zero, one or two opposite guards, or a triple of the form \(aba\), \(a\ne b\). Any triple required in it has a protected center. An equal pair guarded on both sides has both centers protected and the stay forces both changes. Thus all these top patterns occur at their prescribed phases. This recovers the required raw words by the [cut correspondence](coverage.md).

These same rules determine the counts. At a protected vertex, the incoming and outgoing stays count stay-change and change-stay respectively. The number of uncontracted changes is the number of change-change transitions. Every doubly guarded stay with both centers protected is determined by that stay. Counts at smaller heights follow by projection. Conversely, counts at length \(n\) determine the counts of all shorter words. Lifting a pair with fixed phase gives its exact top count, hence recovers the stays and all changes. Subtract forced changes to recover the uncontracted ones. This proves the correspondence, with linear maps in both directions on the feasible vectors.

## 2. Testing the full cost and the possible changes

The exact-frequency vector uses each special stay edge once. It uses each change edge once at protected origins, twice elsewhere. Expanded, it has one stay and two changes from every top vertex. Call this the reference vector.

Use every forward edge with its cost and include a reverse change of cost \(-L(v)\) precisely at unprotected origins \(v\), traversed from \(D(v)\) to \(v\). This is the residual graph of the reference vector. A simple negative cycle gives a cheaper cover by changing the loads along that cycle by one unit. Conversely the difference to a cheaper vector decomposes into residual cycles, at least one of negative cost. Thus a potential \(\phi\) with
\[
             \phi(y)\le \phi(x)+c(x,y)
\]
on every residual edge proves optimality of \(D_h\). It exists whenever there is no negative cycle, by taking shortest paths from a free initial point at every vertex.

Suppose now the reference vector is optimal. Keep tight arcs, those with equality, and find their strongly connected components. In a component of \(v\) vertices containing \(e\) tight **original** edges the dimension of possible changes is \(e-v+1\). Sum these dimensions. Indeed any optimal change is a sum of tight cycles. Each retained edge at its lower bound can be increased around a tight return path, so averaging gives a point strictly above all the retained lower bounds. The rank and integrality arguments of [the full word calculation](cover_balance.md) apply. Equivalently, a nonintegral optimal circulation splits by the two cycle perturbations, since the cost is linear.

Give each forward edge also the signed digit excess of its emitted literal digits, including a forced second step when present. Use the opposite charge in reverse. All optimal circles are balanced exactly when this charge is a potential difference within each tight strong component. In fact the sum vanishes on all directed cycles precisely in that case, by comparing two paths with a common return. Any cycle with nonzero charge supplies a different optimal digit count.

## 3. A family of independent changes

Take two vertices \(y,y'\) with the same entering list and opposite digits. Their change predecessors \(x,x'\) also have opposite digits. If **all four** vertices are unprotected, substitute the two stays \(x\to y'\), \(x'\to y\) for one copy each of the changes \(x\to y\), \(x'\to y'\). Each modified origin still offers the required change. The number of emissions from each vertex is unchanged, so these changes preserve both cost and digit counts. They can be made independently for distinct target pairs. Write \(f\) for their number.

When the computed dimension is \(f\), the full set of optimal count vectors is a cube with **exactly \(2^f\) integer points**. The displayed changes are independent by their disjoint edges. Thus they span all possible differences, and each coefficient is between zero and one by the two lower bounds at its origin. Every subset is feasible. All these optima have the exact canonical counts through \(b_{h-1}+1\), since there are exactly three visits to each top digit and phase.

Conversely if every optimum has three visits to each top vertex, it arises this way. An extra stay must replace a change. Its origin cannot be protected since at least two changes must depart there. Its target cannot be protected either since at least two changes must enter. Conservation at \(y,y'\) then forces the two substitutions to occur together. The same statements hold for real optimal vectors by convexity and integrality.

As \(n\) increases within the range, every higher-order local cover is also a lower-order one, by extendability. Thus once the minimum reaches \(D_h\), it stays there. Within that interval, universal balance, three visits per vertex and exact frequencies are each persistent once attained. For the last assertion the shorter counts already determine the expanded stays and changes, whose reference values characterize exactness at every order in the range by Theorem 1. For the first two assertions just use the same physical circle and top row. If \(r\) is the first full-cost order and \(s\) the first order at or above \(r\) with dimension \(f\), the first exact order is
\[
 \max\left\{s,\quad
 \max_{\{y,y'\}}\min\{\ell(y),\ell(y'),\ell(D^{-1}y),\ell(D^{-1}y')\}\right\}
\]
whenever it lies in the range.

## 4. Results and checks

The [threshold table](data/cover_plateau.csv) gives the first order in each column subject to attaining the full cost. The columns mean that the full cost is necessary, all optima are balanced, all optima are given by independent swaps, and finally all optima have exact frequencies. The last does not imply uniqueness of the cyclic spelling.

| \(h\) | Range tested | Full cost | Balanced | Swaps only | Exact |
|---:|---:|---:|---:|---:|---:|
| 8 | 72–88 | 80 | 80 | 80 | 81 |
| 9 | 109–133 | 122 | 122 | 122 | 124 |
| 10 | 165–200 | 185 | 185 | 185 | 188 |
| 11 | 250–301 | 279 | 280 | 280 | 285 |
| 12 | 377–452 | 421 | 421 | 421 | 429 |
| 13 | 568–679 | 633 | 633 | 633 | 646 |
| 14 | 854–1,019 | 951 | 951 | 951 | 972 |
| 16 | 1,929–2,291 | 2,138 | 2,138 | 2,138 | 2,191 |
| 19 | 6,527–7,731 | 7,229 | 7,229 | 7,229 | 7,413 |
| 20 | 9,792–11,594 | 10,847 | 10,847 | 10,854 | 11,121 |
| 22 | 22,047–26,082 | 24,412 | 24,412 | 24,442 | 25,043 |
| 23 | 33,076–39,113 | 36,626 | 36,626 | 36,672 | 37,571 |
| 24 | 49,621–58,667 | 54,946 | 54,946 | 55,022 | 56,372 |
| 25 | 74,439–87,990 | 82,420 | 82,420 | 82,536 | 84,561 |

For instance at \(n=7,229\), there are exactly \(2^{7612}\) optimal count vectors, all balanced, at period 2,324,522,934. At \(n=279\) the dimension is 40 with only 36 independent swaps. Some optimal circles have nonzero digit excess even at the full cost. At \(n=10,847\) there are also four extra dimensions, yet every optimum is balanced. The [complete counts](cover_faces.md) show exactly how many choices remain at each subsequent order.

The [compiled test](cover_plateau.cpp) computes a potential or a negative cycle for the first threshold. For the preceding order the final column encodes that cycle, using \(4v+i\) where \(i=0,1,2\) means change, special edge, reverse change. The saving is the cost reduction on this one cycle. A vertex uses digit minus one in the low bit and colors in order from the next bit upward. The [Python checker](verify_plateau.py) verifies negative witnesses, recomputes positive certificates, dimensions and charges at the threshold orders, and compares to full word calculations where available.

### Computing the triple lengths

The programs need no raw words to build the graph. For phase \(\phi\), let \(R(\phi)\) count just the right padding after all its levels, starting with no padding. If the first bit specifies digit \(c\) and the rest are \(\psi\), then \(R(\phi)=L(c,\psi)+R(g_c\psi)\), with \(g_c\psi\) the exit list after that digit. The first new right pad is \(c\), and later pads start with the colors on exiting its image. At depth zero \(R=0\). The left padding at the entering list \(\phi\) is \(R(\overline\phi)\), since reading in reverse exchanges entering and preceding colors at every cut. Hence
\[
        \ell(v)=2+L(v)+R(\overline\phi)+R(g_a\phi),
        \qquad v=(a,\phi).
\]
This recursion and the analogous concatenation rule for lengths, charges and exit lists build all the entries in time proportional to \(2^h\). The shortest-path and component calculations are additional. Direct padded integrations check the formula at small heights.
