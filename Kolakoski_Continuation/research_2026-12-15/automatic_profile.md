# The shape of the digit sums under the automatic hypothesis

16 December 2026 · Proposed proof for review

Suppose \(W=221121\ldots\) were automatic in an integer base \(k\ge2\). Put \(S(n)=\sum_{i<n}W_i\). We show that the nonconvergence in [the automatic obstruction](automatic.md) would have a specific form. It would also force bounded discrepancies within every ergodic law and quantitative sparsity of a block at the beginning of **each** suffix.

**Theorem.** For some \(m=k^a\), \(a\ge1\), and integer \(t\ge1\), there would be a continuous increasing function \(F\) on \([0,\infty)\) with
\[
   F(mx)=mF(x),\qquad F^t(x)=mx,\qquad
                 \sup_{n\ge0}|S(n)-F(n)|<\infty.                \tag{1}
\]
The superscript denotes iteration. The following properties would hold.

* On the complement of a closed set of Hausdorff dimension strictly less than one, \(F\) is locally affine. Its slopes belong to a finite set of rational numbers. On every orbit avoiding that exceptional set, the product of the slopes over \(t\) successive steps is \(m\).
* The limit set of prefix means \(S(n)/n\) is the range of the nonconstant function \(F(x)/x\) on \(1\le x\le m\). In particular this profile describes oscillations of a fixed size, up to an \(O(1/n)\) error in the means. At integer \(n\), the values \(F(n)\) lie on one rational lattice.
* For every ergodic probability on the bilateral hull, there is a rational \(d\) such that **every** finite word \(v\) in its support satisfies \(\left|\sum v_i-d|v|\right|\le C\). The constant can be chosen common to all the laws.
* For each \(p\ge0\), some prefix \(v_p\) of \(W[p:]\) occurs at most \(C_p n^{1-\epsilon}\) times in any interval of \(n\) consecutive starting positions. Here \(\epsilon>0\) can be chosen independent of \(p\).

The conclusions are conditional. In particular no piecewise affine law is asserted for the actual digit sums.

## 1. The scaling limit

By the [bounded-cut theorem](bounded_cuts.md) there are \(m=k^a>1,\ t\ge1,\ C<\infty\) with
\[
                      |S^t(n)-mn|\le C\quad(n\ge0).
\]
Let \(S\) also denote the linear interpolation between successive integers. It is 2-Lipschitz and its increments dominate the increments of its argument. Because \(S\) and \(S^t\) commute on integers,
\[
                         |S(mn)-mS(n)|\le3C .
\]
Rounding real arguments down gives the same assertion with a fixed larger constant \(C'\) on the whole half line. Thus
\[
                         F(x)=\lim_{j\to\infty} m^{-j} S(m^j x)
\]
exists, with error from the \(j\)-th approximant at most \(C'm^{-j}/(m-1)\), uniformly on the entire domain. It inherits the two Lipschitz bounds. Taking a fixed number \(t\) of iterates commutes with this limit by the common Lipschitz bound. The integer estimate on \(S^t\) extends to real arguments with error at most \(C+2^t+m\), proving (1).

By scaling, \(F(x)/x\) is periodic in \(\log_m x\). The meshes \(m^{-j}\mathbb Z\cap[1,m]\) approximate every argument there. This proves the claim on the limit set. A constant profile is excluded since an automatic presentation forbids the existence of an ordinary digit mean [by the arithmetic theorem](automatic.md).

## 2. The slopes

Take the constant-length presentation arising from the automaton with a leading-zero loop. Use its finite set of accessible states, transition matrix \(P\) for a uniform input digit, and digit output vector \(d_0\). A state at position \(p\) gives the entire \(k^l\)-block at position \(p k^l\), of mean \((P^l d_0)_s\) when the state is \(s\). Along \(l=aj\) these means tend to \(F(p+1)-F(p)\) by §1. Thus \(P^{aj}d_0\) converges coordinatewise. Its limit is rational, since a further fixed power of a finite rational stochastic matrix has rational limiting projection by the closed-class decomposition. Hence \(F(p)\), a sum of these increments starting at zero, lies in \(D^{-1}\mathbb Z\) for a common integer \(D\).

We may increase both \(a\) and \(t\) by a common factor so that raising the stochastic matrix to \(a\) splits every closed class into primitive classes. This changes \(m\) to the corresponding power, and keeps the same function \(F\). Work in base \(m\) by grouping digits. For each closed class of \(P^a\) there is one limiting block mean \(d\). On a grid interval
\[
                [p/m^l,(p+1)/m^l]
\]
whose state at \(p\) is in this closed class, every subdivision into \(m\)-adic intervals stays in the class. Thus every subinterval in these grids has slope \(d\) between its endpoints. Continuity proves affinity on the entire interval.

On any fixed bounded interval, at level \(l\) there are \(O(m^l\zeta^l)\) intervals with transient states for some \(\zeta<1\). Indeed from each transient state there is a positive probability of reaching a closed class in a uniformly bounded number of grouped digits. Enlarge \(\zeta\) toward one if needed. All points outside the interiors of closed-class intervals lie in the transient intervals or among the countably many endpoints. Their Hausdorff dimension is at most \(1+\log_m\zeta<1\) by this cover. Taking the complement of the union of the open interiors gives the required closed set, also on the half line by countable union of bounded domains. The chain rule at affine points gives the slope product from \(F^t(x)=mx\).

## 3. Bounded discrepancy within the closed classes

Fix one primitive closed class and its mean \(d\). Use integer aligned blocks of length \(B=m^l\) whose initial states lie in this class. Their digit sums are \(dB+o(B)\) uniformly over the class, by convergence of powers of the stochastic matrix. The set
\[
                         \{S(pB)\bmod B:p\ge0\}
\]
has cardinality at most a fixed \(H\) by [the residue lemma](bounded_cuts.md), applied at depth one. This uses the bounded power of the word, and does not require a global mean.

Write \(d=u/v\) in lowest terms. Choose **one** \(B\) so large that all the above errors are less than \(B/(Hv+1)\). In any succession of such blocks from this one class, follow the residues at their endpoints and assign each step weight
\[
                         S((p+1)B)-S(pB)-dB.
\]
Every simple closed subwalk has weight in \((B/v)\mathbb Z\) and absolute value strictly below \(B/v\). It therefore has weight zero. Removing these subwalks leaves a simple path, so the total discrepancy across any such succession is bounded by \(B\). Allowing two partial blocks gives a common bound on every interval inside any higher block from the class, since its level-\(l\) subblocks all stay in that class.

We recall why these classes account for the ergodic laws. The letter substitution of length \(m\) on each primitive closed class defines a uniformly recurrent language of coded blocks. Every finite word found inside an iterate of a class letter occurs in every sufficiently high class block, by primitivity. Occurrence frequencies in class blocks converge uniformly to one vector of word frequencies. For a fixed word, first count within complete subblocks of a fixed level \(l\). The joining error in frequency is at most the word length divided by \(m^l\). Let the remaining number of substitution steps tend to infinity using the primitive stochastic matrix, then let \(l\) grow. This proves convergence and also shows that any sufficiently long segment of this language has mean \(d+o(1)\), by removing two partial subblocks.

Take any ergodic law on the hull and copy long generic segments into \(W\). At a high fixed block size partition the copies into complete blocks, discarding at most two partial blocks. Inside each complete block, descend halfway through its levels. Only an exponentially small proportion of the resulting subblocks are transient, and the others approximate one of the finitely many class laws. The joining errors tend to zero. Thus the ergodic law lies in their convex hull, and by extremality equals one of them. Every word in its support occurs inside some class block. The discrepancy bound follows.

## 4. A sparse word in every suffix

No suffix \(W[p:]\) can have all its prefixes in the language of one primitive closed class. Otherwise each of its prefix sums would have the bounded discrepancy of §3, giving a global mean by discarding just \(p\) sites. Since there are only finitely many classes, some one prefix \(v_p\) is absent in all of them.

Take \(m^j\asymp n\) with \(m^j\ge n\). The interval of possible starts meets at most two aligned blocks of size \(m^j\). Descend \(\lfloor j/2\rfloor\) levels. The total length of subblocks with transient states is \(O(m^j\zeta^{\lfloor j/2\rfloor})\). In a closed-class subblock only the last \(|v_p|-1\) starts can work, since the word cannot occur wholly inside. These boundary positions number \(O(|v_p| m^{j/2})\). The two terms give the asserted bound with a common positive exponent saving. Shifting positions by one gives the corresponding conclusion for \(K=1W\), allowing its single extra starting site.
