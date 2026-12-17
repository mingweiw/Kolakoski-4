# When a shortest locally smooth circle is unbalanced

17 December 2026 · Proposed proof and computational check

For a fixed \(n\) require the set of length-\(n\) windows on the circle to be **exactly** the full smooth language of that length. Every required word must occur, and no other word may occur. Among such circles take a shortest one. In the [unrestricted problem](cover_tree.md) every shortest solution has equally many ones and twos. Does this still hold under the extra constraint?

**No. The first exception is \(n=52\).** The [4,366 digits](data/unbalanced52.txt) give an example with 2,182 ones and 2,184 twos. It has exactly 2,666 distinct length-52 windows. The [four-length calculation](cover_paths.md) certifies the minimum. Complementation gives the reversed excess. All other possible excesses and the numbers of solutions can be determined too.

## 1. An exhaustive count without listing circles

Let \(E\) be the required words, regarded as directed edges on the length-\((n-1)\) words. An optimal **count vector** gives the number \(t_e\ge1\) of copies of each edge around the circle. It determines the counts of all shorter words by summation. Several different Euler circuits can have this same vector. For now we count vectors once each.

Take a certified minimum and its dual potential \(\phi\) as in the [path proof](cover_paths.md). This satisfies \(\phi(y)-\phi(x)\le1\) for each edge \(e:x\to y\). Let \(L,R\) be the vertices with excess incoming and outgoing degree, respectively, in the required graph. The extra multiplicities \(t_e-1\) have fixed divergence. Consequently
\[
 \sum_e(t_e-1)(\phi(y)-\phi(x))=
       \sum_{y\in R}\phi(y)-\sum_{x\in L}\phi(x)
       =\sum_e(t_e-1).
\]
The last equality follows from a matching with tight lower bound. Every additional copy must be on an edge with difference exactly one, called tight. Conversely every balanced assignment above the quotas using only tight extras has this same cost. It gives an actual circle because the required graph is connected. If \(L,R\) are empty there is only one optimal vector.

Use a known optimum \(t\) as reference. Make a directed residual graph with all tight edges forward and also a reverse for any tight edge with \(t_e>1\). A difference to any other optimum decomposes into cycles here, by sending its positive changes forward and negative changes backward. Thus only edges internal to strongly connected components can change.

Forget the directions on these remaining tight edges, taking each original edge just once. Separate into biconnected blocks. Each simple cycle involving different edges lies in one block. A reversal followed immediately by its own forward edge makes zero change. It follows that the net change has divergence zero within each block, even at articulation vertices. Conversely choices at different blocks can be added independently, since they use disjoint edges and each has zero divergence. Bridges never change.

The affine dimension contributed by a nontrivial block is its number of edges minus its number of vertices plus one. To see equality with this circulation dimension, each retained tight edge having zero initial surplus can gain one on a residual cycle, since its endpoints communicate and it has no reverse. Average these witnesses with the reference optimum. At the resulting point the surplus on every retained edge is positive. Thus all sufficiently small real circulation changes are feasible. The [integrality argument](cover_support.md) identifies the affine hull with that of the integer solutions. The block dimensions add.

## 2. Computing excesses

The original tight edges point in the direction of increasing \(\phi\), so they contain no directed cycle. For one block process the vertices in a topological order. At \(x\) split the known incoming change among the outgoing edges, subject to change \(\ge1-t_e\) at each edge. With two outgoing choices this is an integer interval. A sink must have incoming change zero. Keep the net incoming changes still pending at later vertices.

For each pending state keep a Laurent polynomial. The coefficient at \(z^a\) counts partial assignments of signed digit change \(a\). A change \(c_e\) contributes \(c_e\) times the sign of the final digit of \(e\), since every circular digit is the last digit of one window per turn. Pool equal states by addition. Contracting a directed chain with just one edge entering and one leaving each internal vertex preserves the count. Its common change is bounded below by the negative of the smallest old surplus, and the charge is the sum of the signs along the chain.

At the end take the empty state. Multiply the polynomials of the blocks, shifted by the reference circle's excess. This gives the [exact counts by excess](data/balance_counts.csv). A [summary](data/balance.csv) gives the dimension, the number of nontrivial blocks, the largest number of pending states in one sweep, total vectors, largest excess and balanced vectors. The [program](verify_tour_balance.py) also backtracks an extremal assignment, spells a circle and recounts all its windows.

At \(n=26\) there are already nine optimal vectors and all are balanced. At 52 the dimension is 14, across six blocks. There are 144 vectors each with excess \(2\) and \(-2\), and 288 with excess zero. The first test rules out an imbalance in every optimum through 51. At 118, for comparison, all 22,968,008,704 optimal vectors are balanced.

## 3. Counting actual circles up to rotation

The [second enumeration](count_shortest.py) through order 52 keeps every block assignment separately, without chain compression or polynomial pooling. For each vector, spell one Euler circuit and verify its counts. To count all possible circuits with those multiplicities let \(d_x\) be the common degree including multiplicity and \(L'\) the directed out-Laplacian. The answer is
\[
 \det L'_{\widehat r,\widehat r}
        \frac{\prod_x(d_x-1)!}{\prod_e t_e!}.
\]
This is the [last-exit formula](circle_entropy.md) followed by forgetting labels on the copies. There is no periodicity correction. A shorter period would itself give a circle covering every required word with all windows smooth. Thus each unlabelled circle admits precisely \(\prod_e t_e!\) labelings modulo rotation.

The [exact determinant code](count_circles.py) eliminates vertices with just one kind of outgoing edge. With a branching vertex chosen as root, such an eliminated row contributes a pivot \(d_x\) and reroutes every incoming edge to the forced successor. This cancels the factorial quotient at the eliminated vertex. No cycle can consist entirely of forced vertices since the graph is strongly connected with a branch. The remaining calculation uses exact rational elimination. For small periods the program also compares with all binary circles, reduced by rotations.

At order 52 the [result](data/shortest_circles.csv) gives the fraction of circles that are unbalanced as
\[
 \frac{2A}{2A+B}=0.5000138574\ldots,
\]
where \(A\) counts circles of excess \(2\) and \(B\) those of excess zero. The fraction among count vectors is exactly \(1/2\). These are two distinct sampling rules.

The [smaller graph](cover_plateau.md) explains why many later orders permit substantial variation of counts with an exact constraint on the digit balance.
