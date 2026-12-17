# Agreement among all shortest circles

17 December 2026 · Proposed proof for review

Take a shortest circle containing every smooth word of length \(n\), allowing extra windows of any kind. The [recursion for the optimum](cover_tree.md) counts how many starts of each shorter word one must provide. Here we determine when those lower bounds can be exceeded and how many independent changes of counts are possible.

**Two consequences.** All shortest circles have the same counts of every word through length \(\min(n,7)\), and all those windows are smooth. Seven is sharp for smoothness. Even for growing lengths \(k=o(n)\), the total variation distance between the empirical \(k\)-word distributions of **any two** shortest circles tends to zero. The second conclusion also holds for circles or ordinary strings of length \(F(n)+o(F(n))\).

## 1. A recursion using only the imbalance

Write \(A(w)\) for the lower bounds, \(F=F(n)=A(\varnothing)\), \(C(w)\) for the actual number of starts, and put
\[
 s(w)=\sum_a A(aw)-\sum_b A(wb),\qquad M_j=\sum_{|w|=j}s(w)_+,\qquad 0\le j<n.
\]
Here \(z_+=\max(0,z)\). The same \(M_j\) results using the negative parts because the sum of the differences is zero. At \(j=n-1\) the difference is indegree minus outdegree in the smooth word graph. At every preceding level,
\[
 s(w)=\sum_a s(aw)_+ - \sum_b (-s(wb))_+.                         \tag{1}
\]
Indeed, write each \(A(aw)\) as its right sum plus the positive difference, and each \(A(wb)\) as its left sum plus the negative part. The double sums cancel. Thus \(M_j\le M_{j+1}\). Also
\[
 \sum_{|w|=j}A(w)=\sum_{|u|=j+1}A(u)+M_j,
 \qquad F=P(n)+\sum_{j=0}^{n-1}M_j.                               \tag{2}
\]
In the [overlap algorithm](cover_paths.md), \(M_j\) is the number of pairs still needed just before processing overlaps of length \(j\). Positive masses drop their first letter, negative masses their last. At a common label opposite masses cancel, exactly (1). This gives the extra edge count once again, by charging each pair once for each position of overlap lost before it is matched.

Let \(l\ge F\) be the size of any covering circle, and \(\nu_k=C/l\) its empirical law at length \(k\le n\). Put \(B_k=\sum_{|w|=k}A(w)\). Every such law dominates the same measure \(A/l\). Therefore
\[
 \left\|\nu_k-A/B_k\right\|_{\rm TV}\le 1-B_k/l,\qquad
 1-B_k/l=\frac{l-F+\sum_{j<k}M_j}{l}
     \le \frac{l-F}{l}+\frac{5k}{n}.                               \tag{3}
\]
Use \(M_{n-1}\le P(n)-P(n-1)\le5P(n)/n\) from the earlier proof. The bound also holds between any two laws, with the larger of the two lengths on the right, by their common mass. It bounds the probability of a nonsmooth window as well. The reference law \(A/B_k\) is complement and reversal invariant and supported on smooth words.

Closing an ordinary string preserves its required windows. Removing the wrap-around starts changes its \(k\)-word law in total variation by at most \((k-1)/l\). In particular all subsequential stationary limits of nearly shortest samples are smooth and invariant under both symmetries. This does not identify a unique limit as \(n\) varies.

## 2. Exact support of the set of optima

Define \(T(w)\) to mean that some optimum has \(C(w)>A(w)\). This is a question about excess above a bound. It does **not** by itself imply that \(C(w)\) varies among optima. The empty word and the two single letters have \(T\) false. For a word \(aub\) with outer digits \(a,b\),
\[
 \boxed{T(aub)=[T(au)\ \lor\ s(au)>0]\ \land\
                  [T(ub)\ \lor\ s(ub)<0].}                         \tag{4}
\]
Use all binary words in this rule, including nonsmooth ones where \(A=0\).

In the two-by-two table at \(u\) start each cell at its lower bound. The row deficit at \(au\) is \(C(au)-A(au)+s(au)_+\), and the column deficit at \(ub\) is \(C(ub)-A(ub)+(-s(ub))_+\). Both must be positive to increase the cell. Conversely, suppose each deficit can be positive. Average the two realizing count systems. This gives a real system with both positive. Keeping the shorter counts, assign a positive amount to the cell, fill the rest of the table and continue up to length \(n\) as in the proof of attainment. Other tables at the same order are independent given the shorter counts.

**Why real feasibility suffices.** A feasible length-\(n\) count vector is a circulation with integer lower bounds. Every fractional circulation at the minimum total is a convex combination of integral ones with that same total. In the subgraph of nonintegral edges there cannot be a vertex incident with just one non-loop edge and no other fractional incidences, by flow conservation. Find an undirected cycle, allowing loops and parallel edges. Perturb around it in either direction with the appropriate signs until some fractional entry reaches its next integer. Both perturbations preserve the total, since otherwise one sign would improve the minimum. Express the starting vector as their convex combination and iterate on fewer fractional entries. Each integral optimum gives an actual circle by connectedness and minimality. Projection to shorter words is linear. Thus a strict increase witnessed by a real vector occurs in at least one integral solution. This proves (4).

**Dimension.** The affine dimension of the convex hull of the optimal length-\(n\) count vectors is exactly the number of centers \(u\), \(0\le |u|\le n-2\), where **both** rows and **both** columns can have positive deficit. The first varying length is the least such \(|u|+2\). Indeed every shorter feasible assignment extends. For fixed margins the residual table has at most one free entry, and is determined if any margin vanishes. If all four can be positive, averaging witnesses makes them simultaneously positive. In such a table one can change along the checkerboard of signs while keeping the margins. At each order the resulting kernel directions are independent across tables. Dimension therefore increases by exactly their number, since projecting to the previous order is onto. By integrality the same first variation is seen among actual circles.

## 3. Why agreement holds at seven

Here is a short finite argument valid for **every** \(n\ge9\). Write \(r\) for reversal, \(J\) for digit exchange. At any order the positive signs of \(s\) are confined to smooth \(w\) with \(w\ne rw,Jrw\), by the two symmetries. Use all such words at order eight as an upper set \(U_8\). For \(j=7,\ldots,1\) take as \(U_j\) the suffixes of length \(j\) of \(U_{j+1}\), deleting words fixed by \(r\) or \(Jr\). This keeps every possible positive sign by (1). The negative signs are contained in \(rU_j\).

At orders one through four these upper sets are empty. At the next two orders the full lists are
\[
 \begin{split}
 U_5&=\{11212,12211,21122,22121\},\\
 U_6&=\{121122,122121,122122,211211,211212,212211\}.
 \end{split}
\]
Start \(V_1=\varnothing\). For \(j=1,\ldots,6\), include \(aub\) in \(V_{j+1}\) exactly when \(au\in V_j\cup U_j\) and \(ub\in V_j\cup rU_j\). By (4) this contains every true \(T\). Through order five the sets are empty. \(V_6\) consists of \(112122,122112\) and their complements. \(V_7\) consists of the following five words and their complements
\[
       1121221,\quad1211221,\quad1221121,\quad1221211,\quad1221221.
\]
All are smooth. Neither of the last two construction steps has any center with both rows and both columns available. This proves the assertion by the dimension test. For \(1\le n\le8\) direct evaluation of (1) and (4) gives zero dimension and no forbidden word. The [short check](verify_cover_tree.py) repeats both arguments.

The smoothness guarantee stops at seven. At \(n=34\) the unique count vector uses forbidden words of length eight. For instance \(11211211\) is nonsmooth, since its derivative is \(21212\), whose derivative contains a triple. At \(n=11\) the first forbidden length is nine, the first departure at any order from the rule that all windows through \(n\) are smooth.

## 4. Checks and data

The [support table](data/cover_support.csv) records orders 1 through 100. Zero in either first-length column means there is no such length through the sampled order. The final column counts distinct nonsmooth length-\(n\) words possible across **all** optima. A first forbidden length can be positive even when the dimension is zero.

The [enumeration](data/cover_completions.csv) lists counts of integral vectors through 40 and the total number of nonsmooth starts summed over those vectors. The first variation occurs at \(n=26\). There are four vectors in dimension two, first differing at length 14. All have 314 of each digit. Different Euler circuits can spell different circles even for a fixed vector. For the local smoothness constraint see [the separate count](cover_balance.md).
