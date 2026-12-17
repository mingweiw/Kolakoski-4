# Recurrence and uniform digit estimates under linear complexity

16 December 2026 · Proposed proof for review

Here \(W=221121\ldots\), \(K=1W\), \(S(n)=\sum_{i<n}W_i\) and \(P(n)\) counts length-\(n\) factors of \(W\). Assume throughout that \(\liminf P(n)/n<\infty\). The [linear complexity theorem](linear_complexity.md) gives the finite-key substitution \(\theta\), with all growing letters having lengths \(\asymp r^j\) after \(j\) steps for one \(r>1\). A bounded letter, if present, is \(1^\infty\) and is fixed. No three bounded letters can be consecutive.

**Proposition 1.** For each \(b\ge1\), if \(S^b(n)/n\to\Lambda\), then for some \(\delta>0\)
\[
           S^b(p+n)-S^b(p)=\Lambda n+O(n^{1-\delta})
                              \qquad\text{uniformly over }p\ge0 .
\]
Necessarily \(\Lambda=r^b\). In particular existence of the ordinary digit mean alone under this complexity assumption forces a power saving on all translated intervals and an irrational mean.

Indeed each growing key occurs at some fixed position \(i\). The interval from \(S^j(i)\) to \(S^j(i+1)\) has length \(\asymp r^j\), and both endpoints are \(O_i(r^j)\) by expanding the finite prefix through \(i\). Subtract the two prefix estimates to get
\[
             |\theta^{j+b}(x)|/|\theta^j(x)|\longrightarrow\Lambda
\]
for that key \(x\). Thus \(\Lambda=r^b\) by iteration and the growth bound. The length sequences satisfy fixed linear recurrences. The difference \(|\theta^{j+b}(x)|-\Lambda|\theta^j(x)|\) is \(O(s^j)\) for some common \(1<s<r\), because after separating finitely many residue classes the leading terms cancel. This also holds for bounded letters. Partition an arbitrary interval by the \(\theta^j\)-blocks at \(r^j\asymp\sqrt n\). There are \(O(\sqrt n)\) complete blocks, allowing for the bounded gaps, and two ends of total size \(O(\sqrt n)\). Applying \(\theta^b\) gives the required estimate. Irrationality at \(b=1\) follows since \(r\) is an algebraic integer strictly between one and two.

**Proposition 2.** Under the same complexity assumption, the following conditions are equivalent.

1. \(W\) is recurrent, meaning that each initial word occurs again.
2. The initial key \(2^\infty\) occurs at another position.
3. Some \(p\ge1\) has \(S^j(p)\) even for every \(j\ge0\).

For \(1\Rightarrow2\) use the [local determination of the full key](complement_criterion.md) by a fixed length word. Clearly 2 gives 3, and 3 gives 2 by going to the position \(S(p)>0\), which has digit 2 and the shifted all-even trajectory. For \(2\Rightarrow1\) expand any second occurrence of the initial key repeatedly. This copies arbitrarily long initial words starting at positive indices, proving recurrence.

**Proposition 3.** Write \(A=2^\infty\) for the initial key, and \(\alpha\) for the spectral radius of the internal incidence matrix of its strongly connected class. Then \(1\le\alpha\le r\), and every length-\(n\) interval in the key row contains at most \(O(n^\gamma)\) copies of \(A\), where
\[
                        \gamma=\frac{\log\alpha}{\log r}.
\]
The prefix of length \(n\) has \(\asymp n^\gamma\) copies. Recurrence is equivalent to \(\alpha>1\). The following stronger conditions are equivalent.

1. \(\alpha=r\).
2. Every initial word has positive upper Banach density of occurrences, that is, a positive limsup of the maximum fraction of its starts in an interval of length \(n\).
3. \(W\) is linearly recurrent, meaning that for one constant \(C\), every length-\(n\) factor occurs in every interval of length at least \(Cn\).

These three imply existence of the ordinary mean. Thus any automatic presentation would have to satisfy \(\alpha<r\) and, if recurrent, \(1<\alpha<r\).

Indeed \(\theta(A)=A y\). The class of \(A\) has a self-loop, so its block is primitive. A second occurrence of \(A\) must descend from \(y\), giving another return path and \(\alpha>1\). Conversely \(\alpha>1\) forces multiple occurrences in a high iterate. No path leaving the class can return, and all letters are accessible from \(A\). Thus the number of copies of \(A\) in a \(j\)-block of a letter in the class is \(\asymp\alpha^j\), and elsewhere zero. At \(r^j\asymp n\), only a bounded number of growing blocks meet the interval. For the lower bound on prefixes use a level a bounded number of steps earlier to fit the whole initial block. This proves the bounds including the case \(\alpha=1\). Because some fixed prefix determines \(A\), condition 2 implies 1.

Suppose \(\alpha=r\). There cannot be an exit from this class to another growing letter. Such a letter has growth \(\asymp r^j\), and at depth \(l\) the number of opportunities to follow an exit from an iterate of \(A\) is \(\gg r^l\) for all large \(l\). The descendants of paths first exiting at different depths are disjoint, so summing would give growth at least of order \(j r^j\). Consequently every growing letter belongs to this primitive class.

All key words of length at most four occurring in the row occur inside some fixed iterate of \(A\), hence in every sufficiently high iterate of every growing letter by primitivity and the initial loop. At the least level where every growing block has length at least \(n\), each length-\(n\) factor is covered by the images of at most four adjacent letters, since gaps contain at most two singletons. Therefore a bounded number of levels above this one every growing block contains every such factor. Those blocks have sizes \(O(n)\) and gaps at most two, proving 3. Condition 3 immediately gives 2.

Finally, primitivity and the only possible bounded output \(1^\infty\) give \(|\theta^j(x)|\sim c_x r^j\) for every growing letter by the primitive matrix limit and geometric summation of the emitted singletons. The mean digit of each such block is \(|\theta^{j+1}(x)|/|\theta^j(x)|\), tending uniformly to \(r\). Partition a long prefix into these blocks at a large fixed level and let that level tend to infinity, absorbing the bounded gaps. This proves existence of the ordinary mean. [Automaticity would exclude it](automatic.md).

The argument distinguishes a single recurrence from a recurrence of positive upper density. A primitive block at the initial letter could a priori have smaller spectral radius than a class accessible from it.
