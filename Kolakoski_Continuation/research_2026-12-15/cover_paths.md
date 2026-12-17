# Four shortest samples of the smooth language

17 December 2026 · Proposed proof and finite certificates for review

Fix \(n\ge1\). The sample must contain every smooth length-\(n\) word. It may be a circle or an ordinary string. In the unrestricted problem, other length-\(n\) windows may occur. In the **local** problem every such window must be smooth. This rule applies only through length \(n\). Neither problem specifies how often the required words must occur. For that stronger requirement see [exact circles](circular.md).

| Window | Required | Free circle | Local circle | Free line | Local line |
|---:|---:|---:|---:|---:|---:|
| 6 | 18 | 18 | 18 | 23 | 23 |
| 11 | 62 | 88 | 98 | 92 | 100 |
| 26 | 446 | 628 | 682 | 633 | 672 |
| 52 | 2,666 | 4,052 | 4,366 | 4,056 | 4,311 |
| 679 | 2,398,298 | 3,188,344 | 3,188,646 | 3,188,359 | 3,188,782 |
| 1,019 | 7,178,510 | 9,563,954 | 9,565,938 | 9,563,962 | 9,566,141 |

The [table through 300](data/cover_tours.csv) gives the four minima at every order. The [certificates](data/cover_tours.txt.gz) include all four digit strings. The large single-order cases have separate files for [679](data/cover_679.txt.gz) and [1,019](data/cover_1019.txt.gz). We give lower bounds that can be checked from the files.

## 1. From words to paths

Set \(m=n-1\). Take one directed edge for each required word, from its length-\(m\) prefix to its length-\(m\) suffix. These edges are strongly connected by the [exact circle construction](circular.md). All their vertices have indegree and outdegree one or two. List the vertices of indegree two and outdegree one as \(L\), and those of indegree one and outdegree two as \(R\). Both lists have length \(k\).

Let \(d(x,y)\) be the shortest distance from \(x\in L\) to \(y\in R\), either in the full binary word graph for unrestricted samples, or using only required edges for local samples. Let \(C_i\) be the minimum sum of distances in a size-\(i\) matching, with distinct endpoints in each list. For either rule the optimal sizes are
\[
 \boxed{\text{circle}=P(n)+C_k,\qquad
        \text{line}=P(n)+m+C_{\max(0,k-1)}.}                       \tag{1}
\]
For a circle, the required edges plus the matched paths form a balanced connected graph with an Euler circuit. In the other direction remove one copy of every required edge from any feasible traversal. The remainder decomposes into paths from \(L\) to \(R\) and possibly cycles, proving the bound.

For a line, omit one source and one target. The resulting Euler trail starts at the omitted target and ends at the omitted source. Spell the initial vertex before adding one digit per edge. Conversely close any trail with an artificial arc of cost zero from its end to its start. On removing the required edges at most one path in the decomposition uses this arc. The remaining paths give the lower bound. For \(k=0\) start with the required Euler circuit. In particular the local line can cost less than the local circle, since closing that line need not respect the local rule.

## 2. Greedy matching for arbitrary extra windows

In the unrestricted case \(d(x,y)=m-a\), where \(a\) is the longest suffix of \(x\) that is a prefix of \(y\), measured in letters. The empty overlap is allowed. To optimize **any fixed number** of pairs, take a longest available overlap, remove both endpoints, and repeat to the desired cardinality.

Indeed take a pair \(x,y\) with overlap \(a\). In an optimal matching that misses this pair, suppose \(x,y\) are matched to \(y',x'\) with overlaps \(b,c\). Both are at most \(a\). In the length-\(a\) common word, the prefix of length \(c\) is a suffix of \(x'\), and the suffix of length \(b\) is a prefix of \(y'\). They overlap in at least \(b+c-a\) letters when this is positive. Consequently replacing the two pairs by \(x,y\) and \(x',y'\) loses nothing. With one endpoint unused replace the incident pair. With both unused replace any pair. Induction proves the rule, including arbitrary choices among ties. The [extension recursion](cover_tree.md) independently gives the circle minimum. Its [imbalance recursion](cover_support.md) tracks the number of matches at each step.

## 3. Lower bounds for the local rule

A certificate supplies integers \(u_x,v_y\) with
\[
                      u_x+v_y\le d(x,y).
\]
Writing \(B=\sum_xu_x+\sum_yv_y\), this proves \(C_k\ge B\) and for \(k>0\) gives \(C_{k-1}\ge B-\max u-\max v\). The certificates make both sharp. A single shortest-path computation suffices to check all inequalities. Start each vertex \(x\in L\) at cost \(-u_x\) and propagate along unit edges. For the resulting values \(\phi\) check
\[
 \phi(x)\le-u_x,\quad \phi(y)\ge v_y,\quad
 \phi(t)-\phi(z)\le1\ \text{on each edge } z\to t .
\]
Adding along paths proves the inequalities. Given the lower bounds, it suffices to read each sample, check its size and compare its set of windows with the required set.

### Finding one certificate for both sizes

This section explains how [the solver](cover_tours.cpp) obtains a sharp pair. For \(k>0\) group the two lists into pairs exchanged by digit complementation \(J\). There are no fixed points since \(m>0\). For representatives \(x,y\) the new cost is
\[
                          c(x,y)=\min(d(x,y),d(x,Jy)).
\]
Use the Hungarian algorithm on this square array. Each matched pair lifts to two complementary matches using the cheaper orientation. Copy each dual price to both members of its pair. These are feasible prices on the whole array, and equality on matched pairs proves optimality.

In the smaller assignment index the rows by \(i\) and denote their matched columns by \(r_i\). Start a shortest-path computation at the simultaneous initial costs \(-v_{r_i}\), with arc \(i\to j\) of cost \(c(i,r_j)-u_i-v_{r_j}\ge0\). Write \(D_i\) for the final distances. Make the change
\[
                 u'_i=u_i-D_i,\qquad v'_{r_i}=v_{r_i}+D_i.
\]
The triangle inequalities preserve dual feasibility and the original matches remain tight. All new column prices are nonpositive. A starting point of a shortest path has new column price zero. Take a simple shortest path ending at a row attaining \(\max u'\). All forward edges of the path are tight after the change. Delete its matches and match each row but the last to the column of the next. The omitted row and column attain the two maxima.

Lift this rearrangement just **once** to the full assignment. Start with either orientation. On each step use the cheaper orientation of the new column and continue at the unique row formerly matched there. Distinct smaller indices prevent collisions. Each new edge is tight and we have deleted just one full match. This attains the claimed lower bound for the open problem.

## 4. Replay and larger examples

For each order, the compressed text has seven lines. The first gives \(n,P(n),k\) and the four entries in (1) in the order displayed above. The next two give \(u,v\) in lexicographic order on \(L,R\), with blank lines for empty lists. The four remaining lines are the complete digit strings in table order. Ignore the newline and wrap only the first two. Counts start at zero-based site zero.

The [standard library checker](verify_tours.py) generates the smooth language by avoiding minimal forbidden words. The general solver instead tests extensions at branching vertices by direct differentiation, and its single-order version uses a finite automaton. The checker uses a different tie order for the free match and verifies all dual inequalities and literal windows. The [compiled checker](cover_tree.cpp) constructs extension masks, checks the same bounds on the large orders, and also computes the optimum via the extension recursion. The two [large](data/cover_679.csv) [audits](data/cover_1019.csv) number variants from zero in the same order. Their final column counts **starts** with a nonsmooth length-\(n\) window.

At the final length \(b_h+1\) of each exact-frequency range through \(h=12\), the free circle needs all \(2\cdot3^h\) sites. At \(h=13\) it saves 302 sites and at \(h=14\) it saves 1,984. See the [additional recursion values](data/cover_large.csv). The local circle still needs the full size in both cases. A [smaller weighted graph](cover_plateau.md) proves a more precise statement. The [balance analysis](cover_balance.md) asks what can change between optimal samples.
