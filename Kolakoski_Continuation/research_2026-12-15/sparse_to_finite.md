# A linear subsequence of word counts would force finitely many infinite keys

16 December 2026 · Proposed proof for review

Write \(W=221121\ldots\) and \(S(p)=\sum_{i<p} W_i\). Let \(P(n)\) count the different length-\(n\) factors **anywhere** in this one-sided word. Its infinite key at \(p\) is
\[
 x(p)=W_p\,c(p)c(S(p))c(S^2(p))\cdots,\qquad c(p)=2-(p\bmod2).
\]

**Theorem.** If \(\liminf_{n\to\infty}P(n)/n<\infty\), then the set of infinite keys of \(W\) is finite. Consequently \(W\) has a finite substitution whose one-step images agree exactly with its runs. Equivalently, failure of every such presentation implies
\[
                           P(n)/n\longrightarrow\infty .
\]
Adding an initial 1 changes the counts by at most one. In particular nonmorphicity of either \(W\) or \(1W\) would imply this divergence. The proof does not require a common growth rate over all factors, uniform recurrence or existence of digit frequencies.

The difficulty is that two long intervals far from the origin could a priori expand at different exponential rates. A count of expansions at **one** height can then miss most of the keys of a given physical size. We use two consequences of having only finitely many horizontal ergodic measures. They give a stable fastest rate on each compact family of keys closed under taking children, and a finite-dimensional constraint on the frequencies of key prefixes. The first controls accumulation at the fastest rate. The second rules out a last nonempty finite set of accumulation points.

## 1. The compact set of keys and its children

Let \(X\) be the closure of the actual keys in the product topology on lists of 1's and 2's. Every finite prefix in \(X\) occurs in the word. A *letter* of the expanded row will carry its own infinite key. On a key \(x=a i\psi\) (two digits and a tail) use the substitution
\[
  \theta(x)=
  \begin{cases}
       (i\psi),&a=1,\\
       (i\psi)\,(i(\psi\cdot g_i)),&a=2 .
  \end{cases}                                                   \tag{1}
\]
Here \(g_i\) reads the single digit \(i\) through the run decoders, updating the list of entering colors. On every finite level this is a permutation respecting prefixes, since a bit toggles by a function of the preceding bits. At actual sites (1) gives exactly the keys on \([S(p),S(p+1))\), as in [the finite-key lemma](finite_keys.md). Continuity gives closure under children on \(X\). Write \(L_j(x)=|\theta^j(x)|\). Reading the initial digit of each letter in this finite list gives the raw expansion.

We use these elementary properties.

* If distinct lists agree for exactly \(l\ge 1\) digits, corresponding children agree for exactly \(l-1\) digits. For the second child use prefix preservation in both directions by \(g_i\) when \(l\ge2\). If \(l=1\) the first digits of the children already differ. Thus for \(j\le l\) the two depth-\(j\) lists of children have the same size and each corresponding pair agrees for exactly \(l-j\) digits.
* For keys beginning in 2, \(L_j\) grows at least geometrically, uniformly. The first expansion has two identical digits. In the next two steps one gets length at least three. Thereafter each full triple has sum at least four. The per-step upper factor is two.
* Any finite expansion, with any fixed finite number of key digits recorded on its letters, occurs in the actual key row. It suffices to realize a sufficiently long prefix of the original key.

Call \(Z'\) the set of accumulation points of a compact set \(Z\subset X\). Put \(X_0=X,\ X_{i+1}=X_i'\). Each \(X_i\) is compact and closed under children. Indeed each child of a limit of distinct keys is a limit of distinct children by the first property.

In every \(X_i\), each key \(1\phi\) has a companion \(2(\phi\cdot g_1^d)\) in \(X_i\) with \(d=1\) or 2. At actual sites this uses the next 2 and the absence of triples. For the closure or for an accumulation point pass to a fixed \(d\) on a subsequence. Distinct keys give distinct companions for that \(d\). In particular every nonempty \(X_i\) has a key beginning in 2.

## 2. Two uses of the finite cone of horizontal measures

The bilateral hull is the set of rows all of whose finite subwords occur in \(W\). All empirical limits on intervals in \(W\) with lengths tending to infinity are invariant probabilities there. Boundary values in such empirical measures have no effect. Assume for now just that the horizontal ergodic probabilities \(e_1,\ldots,e_b\) on this hull are finite in number. This follows from our word-count hypothesis by [the finite-cycle argument, §1](finite_cycles.md). In brief, in a generic segment of length \(2n\) for each of any fixed number of laws, all windows of length \(n\) have cylinder statistics close to the law for large \(n\). Distinct laws can be separated by finitely many statistics. The [power bound](macro_repeats.md) gives at least \(n/15\) distinct windows in each group.

Use the positive linear map \(A_*\) taking the run lengths observed at run starts, without dividing by the start intensity. By [the finite-cycle argument, §2](finite_cycles.md), differentiation \(D\) permutes the \(e_i\), with
\[
 A_* e_i=e_{D i}/m_{D i},\qquad m_i=\int x_0\,de_i .
\]
Indeed each ergodic law maps to an ergodic law after normalization, and a long generic row segment of any law can be realized in \(W\) and integrated once there. Any limit of the integrated segments maps back to the given law after normalization, giving surjectivity by extremality. Let \(t\) be a common multiple of the cycle lengths. Write \(r_i>1\) for the geometric mean of the \(m\)'s on the cycle of \(e_i\). Thus
\[
                   A_*^t e_i=r_i^{-t}e_i.
\]

The ergodic probabilities are linearly independent, for example by disjoint sets of generic points. On their span put \(B=A_*^{-1}\). For intervals tending to infinity with empirical limit \(\mu\), the raw measures on the expanded intervals at any **fixed** depth \(h\), divided by the **original** length, converge to \(B^h\mu\). Indeed any limit \(\eta\) is invariant and \(A_*^h\eta=\mu\) by the complete cuts, so the limit is unique. This proof applies also to intervals made by (1), by finite realization in \(W\).

**Key frequency consequence.** For any fixed union \(C\) of finitely many key cylinders, the fraction of letters with keys in \(C\) on such intervals converges to a linear function of \(\mu\). To see this for a prefix of length \(h+1\), count the corresponding \(h\)-cuts on the expanded interval. The cut and its key are local tests of the raw expanded row. Check for a run start, read the length and repeat in the run-length row, recording the colors and finally the top digit. At fixed depth a bounded neighborhood suffices because all runs have length at most two. End effects are bounded. Thus we integrate a cylinder function against \(B^h\mu\). This is also valid for the complement of any finite union. In particular one cannot realize more than \(b\) pairwise disjoint such sets each containing all the keys of arbitrarily long intervals. Their limiting raw measures would be linearly independent by these tests.

**Growth consequence.** For each key \(x\) beginning in 2,
\[
                    \lim_{h\to\infty} L_h(x)^{1/h}
                    \quad\text{exists and is some }r_i .         \tag{2}
\]
We need the following uniform refinements. On any nonempty compact family \(Y\) of keys beginning in 2, let \(R\) be the largest rate in (2) attained there. Then
\[
 \begin{split}
   &\limsup_{h\to\infty}\ \sup_{x\in Y} h^{-1}\log L_h(x)\le\log R,\\
   &\text{the set in \(Y\) attaining \(R\) is relatively open, and}\\
   &h^{-1}\log L_h(x)\to\log R
       \quad\text{uniformly on its compact subsets.}              \tag{3}
 \end{split}
\]

Here are details. At heights \(jt\) approximate the raw empirical probabilities of the expansions by probabilities \(\sum_i u_{j,i}(x)e_i\) on the simplex. One can use cyclic empirical counts on the finite word and a nearest point in any metric for weak convergence. The approximation error tends uniformly to zero by compactness, finite realization and uniform divergence of lengths. The coordinate vector \(u_j\) depends on finitely many initial digits for each \(j\), choosing ties consistently. With \(\lambda_i=r_i^t\), the fixed-depth observation gives
\[
 \begin{split}
    u_{j+1,i}&=\frac{\lambda_i u_{j,i}}{\sum_k\lambda_k u_{j,k}}+o(1),\\
    L_{(j+1)t}/L_{jt}&=\sum_k\lambda_k u_{j,k}+o(1).
 \end{split}                                                     \tag{4}
\]
Both errors are uniform over the keys beginning in 2, by taking a convergent subsequence of any proposed counterexamples.

For any gap between consecutive distinct rates, let \(a_j\) be the total weight strictly above the gap. With \(\beta>1\) the ratio of the adjacent \(\lambda\)'s,
\[
               a_{j+1}\ \ge\
             \frac{\beta a_j}{1+(\beta-1)a_j}-o(1).               \tag{5}
\]
For each fixed \(0<\epsilon<1/2\), at all sufficiently late steps the half interval \([\epsilon,1]\) is forward invariant by (5), as is \([1-\epsilon,1]\). Each step in \([\epsilon,1-\epsilon]\) then gains at least a fixed positive amount. Thus each tail weight tends to 0 or 1. In particular a subsequence reaching any fixed positive threshold arbitrarily late forces limit 1. This proves concentration at one rate and (2) by (4), taking logs and averaging. The intervening \(t-1\) heights change log lengths by a bounded amount.

If no key in a family has a rate above a specified gap, the corresponding tail weights are uniformly small at all sufficiently late steps, by the threshold argument. This proves the first line of (3). For the gap immediately below \(R\), membership in the maximal set within \(Y\) is certified by crossing \(1/2\) at any sufficiently late step. These are open finite-prefix tests. On a compact subset of that set a finite subcover gives a uniform crossing time and then (5) gives uniform convergence to 1. This proves (3). Empty tails and a single distinct rate require no gap test.

## 3. Finding fast descendants at bounded gaps

Fix a nonempty \(Z=X_i\), take \(Y=\{x\in Z:x_0=2\}\) and let \(R\) be its maximal rate. Fix \(x\in Y\) attaining \(R\). There is a finite union \(U\) of prefix cylinders relative to \(Z\), entirely of seed 2 and rate \(R\), such that for every sufficiently large \(j\), **some** list
\[
                \theta^{jt}(x),\ldots,\theta^{jt+t-1}(x)          \tag{6}
\]
contains a key in \(U\).

To prove this, exhaust the relatively open maximal set by increasing finite unions \(U_n\) of such cylinders. Otherwise we can find \(j_n\to\infty\) for which all \(t\) lists in (6) miss \(U_n\). Take a subsequence along which the raw empirical probabilities of the first lists converge to \(\mu\). By (4) it is supported in the sense of convex combination on laws of rate \(R\), so \(B^t\mu=R^t\mu\).

For every fixed \(k\ge0\) the empirical probability of **keys** in \(\theta^{j_nt+k}(x)\) has a limit \(\nu_k\). Indeed the raw limit is \(B^k\mu/\|B^k\mu\|\), with norm denoting total mass. All key cylinder frequencies follow by §2. Hence \(\nu_{k+t}=\nu_k\). Their supports lie in \(Z\). Each child of a key in the support of \(\nu_k\) lies in the support of \(\nu_{k+1}\), because every sufficiently small prefix neighborhood of the parent supplies such a child and there are at most two children per letter.

The union of these \(t\) compact supports is therefore closed under children and avoids all \(U_n\). It contains keys beginning in 2 by absence of triples. Their maximal rate \(R'\) is strictly smaller than \(R\). By (3), choosing \(R'<s<R\), we have \(L_h(y)\le C s^h\) uniformly for those keys and all heights. The same bound with \(C\ge1\) holds throughout the union. A seed 1 stays a singleton until it first reaches a seed 2, if ever. On the other hand
\[
               \int L_{ht}(y)\,d\nu_0(y)=\|B^{ht}\mu\|=R^{ht}
\]
for each fixed \(h\), by expanding the original lists and counting their lengths. This is impossible for large \(h\), proving (6).

## 4. A nonisolated fast key would force superlinear counts

Suppose \(x\) in §3 is not isolated in \(Z\). We first show that \(U\) contains at least \(cH\) distinct prefixes of length \(H\), for some \(c>0\) and **every** sufficiently large \(H\).

Choose another key \(\widetilde x\in Z\) agreeing with \(x\) for exactly \(l\ge2H\) digits. For depths \(j\) in the interval
\[
                      l-3H/4\ \le j\le l-H/2 ,
\]
there are at least \(H/(4t)-2\) different \(j\) with a descendant of \(x\) in \(U\), by taking complete groups (6). Each such descendant and its corresponding descendant of \(\widetilde x\) agree for exactly \(l-j\) digits. Hence both are in \(U\) once \(H/2\) exceeds its fixed defining prefix length. These are branching nodes of the prefix tree of \(U\) at different depths less than \(H\). Each branching node increases the number of leaves at depth \(H\) by one, proving the assertion.

Now stop the keys in \(U\) at the first height \(h\) with \(L_h\ge n/4\). These lengths lie in \([n/4,n/2)\). By compactness and (3) all stopping heights satisfy
\[
                     h=\log n/\log R+o(\log n)
\]
uniformly, so there are \(o(\log n)\) possible heights. At the smallest such height the prefix count already supplies at least a constant times \(\log n\) distinct stopped keys, because each shorter prefix has a continuation and a key at height \(h\) records \(h+1\) letters. Thus some one height has \(M=M(n)\to\infty\) different stopped keys.

We recall the [bounded reconstruction argument, §5](classical_complexity.md) to make explicit why the count now concerns raw words. At a fixed height, each length-\(n\) window can have only \(O(1)\) possible keys and offsets of complete tiles of seed 2 and length in \([n/4,n/2)\), across all realizations of the window. Take a fixed number \(c_0\) of first expansions producing a word \(v\) of length \(l_0\ge10\). In the \((h-c_0)\)-fold trimmed derivative of the window the middle \(v[3:l_0-3)\) survives. Three letters on a side give at least four sites, so the side may lose one at each step. Its index and the fixed first expansions recover the cut and all colors by following the recorded run positions back, then undoing the known three letters. At most six indices leave part of the proposed \(v\) outside the derivative. Among the remaining indices in one residue class modulo \(l_0\) the full proposed \(v\)'s are disjoint, so at most four can have physical lengths at least \(n/4\). The first \(c_0\) colors have only a fixed number of choices.

Realize each of the \(M\) keys once in \(W\). These tiles are disjoint, so at most four start before position \(n\). Each remaining one supplies at least \(n/2\) windows by varying the offset, and the preceding bound gives \(P(n)\gg n(M-4)\). This contradicts the hypothesis on a subsequence. Thus **every seed-2 key of maximal rate in \(X_i\) is isolated there**.

## 5. Why the removal of accumulation points must stop immediately

While \(X_i\) is nonempty, its seed-2 maximum exists and is one of a fixed finite list of rates. If \(X_{i+1}\) is nonempty, it has a strictly smaller maximum by §4. Consequently some \(X_i\) is empty.

Suppose \(X\) were infinite. Then for some \(i\) the compact set \(Z=X_i\) is infinite while \(F=Z'\) is finite and nonempty. Choose \(z\in F\) beginning in 2. Take distinct \(x_n\in Z\setminus F\) converging to \(z\) and let \(l_n\to\infty\) be the exact number of agreeing initial letters. Take \(a_0\ge1\) such that prefixes of length \(a_0\) separate the keys of \(F\).

For each fixed \(a\ge a_0\), compare the expansions of \(x_n,z\) at depth \(l_n-a\) for large \(n\). Each descendant of \(x_n\) agrees with the corresponding descendant of \(z\) for exactly \(a\) digits. The latter descendant belongs to \(F\) by closure under children. No other member of \(F\) can agree for more digits. Hence the entire expanded interval of \(x_n\) lies in the set
\[
 C_a=\{y\in X:\max_{f\in F}\text{ length of the common prefix of }y,f=a\}.
\]
This is a union of cylinders of length \(a+1\). The interval lengths tend to infinity by the seed-2 lower bound, and the tests can be realized exactly on intervals of the actual word. The sets \(C_a\) are pairwise disjoint. This contradicts the finite-dimensional key frequency consequence in §2. Therefore \(X\) is finite. The substitution (1) proves the theorem.

The last argument is important. Merely having finitely many successive stages of removing isolated points would still allow an infinite countable set. Here a defect in a common prefix is carried to **every** descendant at the same depth, allowing a separate long-interval test for each distance from the last finite set.

## Scope

The conclusion improves the [single-rate criterion](finite_keys.md) by removing its extra growth hypothesis in the linear-subsequence case. It is compatible with the [arithmetic restrictions](finite_cycles.md) on low complexity. It does not prove that the actual keys are infinite. A large finite census of distinct keys cannot by itself prove divergence.
