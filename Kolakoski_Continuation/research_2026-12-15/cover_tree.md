# The shortest circle containing every smooth word

17 December 2026 · Proposed proof for review

How many digits are needed to exhibit all smooth words of length \(n\)? A sample here is a circle on \(1,2\). At each site take the next \(n\) digits including the site itself, with wrap-around. Every smooth word must be present. In this note we allow additional windows of any kind. Write \(F(n)\) for the minimum number of sites.

The [exact-frequency problem](circular.md) makes a stronger demand. For example, at \(n=11\) there are 62 smooth words. Seeing them all takes 88 sites. The [local smoothness rule](cover_paths.md) raises the minimum to 98. Giving them all their canonical frequencies takes 162.

We give an exact recursion and a general conclusion about **every** optimum. For \(n\ge1\) every shortest circle has equal counts of the two digits. For \(n\ge3\) even its triple counts are forced, and it contains no \(111\) or \(222\). At larger window sizes the corresponding balance conclusion can fail if we require every window to be smooth. The [first example has \(n=52\)](cover_balance.md).

## 1. The recursion

Smooth words have no run of three equal digits during iteration of the derivative that lists run lengths and trims one exposed 1 from each end. The empty word is smooth. The [language proof](complexity.md) gives closure under taking factors, extension on both sides, complement symmetry and reversal symmetry. The [exact circle](circular.md) gives a single circle with all windows smooth that includes all length-\(n\) smooth words. In particular the directed graph of length-\(n\) words, from prefix to suffix of length \(n-1\), is strongly connected on the required vertices. None of these facts presupposes that the classical sequence contains every smooth word.

**Theorem 1.** Give a length-\(n\) string value one if it is smooth, zero otherwise. For shorter \(u\) compute
\[
  A(u)=\max\{A(1u)+A(2u),\ A(u1)+A(u2)\}.
\]
Then
\[
                         F(n)=A(\varnothing).
\]
More generally, the same formula works for arbitrary positive integer quotas on a strongly connected set of required words. Assign zero at length \(n\) off that set.

**Lower bound.** Let \(C(u)\) count starts of \(u\) in a circle. The empty word has one start at every site. Each of the two sums, using \(C\) in place of \(A\), is exactly \(C(u)\). Starting from the quotas and descending in length gives \(C(u)\ge A(u)\).

**Attainment.** Start with \(C(\varnothing)=A(\varnothing)\). Choose single-letter counts dominating the corresponding lower bounds and summing to this value. Suppose the counts through length \(j+1\) are fixed and consistent under deletion from either end. For each \(u\) of length \(j\) form the two-by-two array of counts \(C(aub)\). Its required row and column sums are \(C(au)\) and \(C(ub)\). Put \(A(aub)\) in each cell first. The row and column deficits are nonnegative by the recursion, with the same total. Fill them in integers, each time putting the smaller of the remaining row and column deficits in their common cell. This includes \(j=0\). Continue to length \(n\).

The resulting edge multiplicities on the directed word graph are balanced. All required edges belong to one connected component. Any further positive component would be balanced on its own. Removing it and taking an Euler circuit of the required component would give a circle shorter than the lower bound. Thus an Euler circuit gives the desired length. This reasoning also covers the two loops at order one.

Equivalently, start at the empty word and at each step decide whether to read one letter on the left or on the right of the current interval. Record both possible outcomes as branches when they are legal. The largest possible number of leaves after \(n\) steps is \(F(n)\). The optimal next choice can depend on the word already read. This interpretation counts paths, so the same word reached with different alignments is counted separately.

## 2. What is forced in every optimum?

Complementation and reversal preserve \(A\). At the root \(F(n)=2A(1)=2A(2)\). Both digit counts are forced. Whenever \(C(u)=A(u)\) and both sums in the recursion are equal, all four one-sided extensions attain their lower bounds. A word equal to its reversal, or to the complement of its reversal, always gives this tie. This includes every word of lengths one and two. Induction therefore forces \(C(u)=A(u)\) for \(|u|\le\min(3,n)\). Nonsmooth triples have value zero by factor closure.

The same argument gives a stability estimate. For any covering circle of length \(M\), the absolute digit excess is at most \(M-F(n)\), by the two single-letter lower bounds. Closing an ordinary covering string into a circle preserves all its required windows. The estimate thus holds for ordinary strings too. It is useful only close to the optimum.

## 3. Comparison to the language size

Let \(P(n)\) be the full smooth complexity and \(D(n)=P(n)-P(n-1)\). Then
\[
             P(n)\le F(n)\le P(n)+(n-1)D(n)<6P(n).
\]
In particular \(F(n)=n^{1+d+o(1)}\) with the same exponent as in the [complexity theorem](complexity.md). The minimum length of an ordinary unrestricted string has the same exponent, by appending the first \(n-1\) digits of a circle.

To prove the middle bound, put one copy of each required edge in the graph. Each vertex has one or two incoming and one or two outgoing edges. There are at most \(D(n)\) vertices with one more incoming than outgoing edge, since exactly \(D(n)\) vertices have indegree two. Pair the excesses with the opposite deficits. A path of \(n-1\) steps connects any pair by appending the entire target string. Euler traversal gives the bound. The [path proof](cover_paths.md) optimizes each pairing.

For the last bound use the strong words of the complexity proof. For \(n\ge2\), \(D(n)\) is one plus the number of strong words of length at most \(n-2\), including the empty word. Every nonempty strong word has one parent under the derivative. Each parent has two children. For parent length \(x\) the child length is at least
\[
           2+x+\lfloor x/3\rfloor \ \ge\ (4x+4)/3
\]
because every triple contains a 2. Thus a child counted at \(n\) has parent length at most \(3n/4-5/2\). With \(m=\lfloor3n/4\rfloor\) every such parent is counted at \(m\). Hence \(D(n)\le 2 D(m)\), also for \(m=1\). Since \(D\) is nondecreasing, induction from \(P(1)=2\) gives
\[
 P(n)\ge P(m)+(n-m)D(m)\ge(n-4m/5)D(m)\ge nD(n)/5.
\]
This proves the claim. No asymptotic estimate of the extremal tile length is required.

## 4. Checking the recursion

[The program](cover_tree.cpp) keeps a left and right extension mask for each smooth word in lexicographic order. The right children occur consecutively. For the left children use two lists in suffix order, one per prepended letter. Their lengths are equal by complement symmetry. This suffices for the two sums in the recursion, with periodic checkpoints to reduce storage.

For the forward construction, start from the two full masks at the empty word. Suppose \(au\) and \(ub\) are smooth. The pair \(aub\) is allowed unless it is a minimal forbidden word. The minimal forbidden words are precisely \(111,222\) and all successive **shortest** guarded integrals of those two triples. Indeed a minimal forbidden word without a triple must have nonsmooth derivative. Dropping its first or last letter must shorten the derivative, so every outer guard must be necessary. Deleting either end then drops exactly the corresponding derivative letter. The derivative is minimal forbidden. Conversely each of the two shortest integrals has the forbidden derivative, and deleting either end gives a smooth word. These observations prove the rule in both directions. A shortest integral uses one guard for an exposed 1 and none for an exposed 2.

The resulting [tree counts](data/cover_tree.csv) agree with a separate overlap algorithm at each length through 300. The columns after the optimum count strictly better left choices and ties, over all shorter smooth words. Reversal interchanges the two strict choices. The [larger cases](cover_paths.md) also give literal examples.

All statements here concern the full finite language, with its specified sampling rule. In particular the balance argument provides no density conclusion for the classical Kolakoski sequence itself.
