# Slow growth in the tree of possible positions

17 December 2026 · Proposed proof for review

Fix the full smooth language or the language of the classical word \(W\). Use the set \(\mathcal B\) of infinite integration histories at seed 2. In the classical case every finite initial list of colors must occur at a 2 in \(W\). A list of \(n\) colors, retaining its last orientation, is denoted by \(k_n\). Its output length is \(L_n\). Use the [slow pressure and its slopes](law_cuts.md)
\[
 b(t)=\lim_n\frac1n\log\sum_{k_n}L_n^t,\quad t\le0,\qquad
 u=\lim_{t\to-\infty} b(t)/t,\qquad
 f(y)=\inf_{t\le0}\{b(t)-ty\}.
\]
In particular \(f(y)=-\infty\) for \(y<u\). Use \(2^{-n}\) for \(n\) shared colors and \(3^{-n}\) for \(n\) shared **trits**, where the three edges record a singleton and the first and second positions of a double. For \(z\in\mathcal B\), let \(E_z\) be the set of trit paths compatible with every color of \(z\). Write
\[
           A(x)=\{z:\log L_n(z)/n\longrightarrow x\},\qquad
           E(B)=\bigcup_{z\in B}E_z.
\]
An \(n\)-trit word specifies the starting seed, the first \(n-1\) colors and one of the \(L_n\) positions. Hence it has at most two compatible \(k_n\)'s. Every consecutive subblock is permitted in its own right, using its starting digit. These facts follow from the [coding of positions](raw_dimension.md#1-notation-and-variational-statement). In particular distinct infinite histories give disjoint fibers.

**Theorem.** With Hausdorff dimension on both sides of the fiber test,
\[
 \dim_H\{z:\ (\log3)\dim_H E_z\le y\}\ \le\ f(y)/\log2.                \tag{1}
\]
A negative right side means the set is empty. Thus every seed-2 fiber has Hausdorff dimension at least \(u/\log3\).

There is equality in (1) at \(y=x\) for the minimum \(u\), either one-sided slope of \(b\) at any \(t<0\), and the left slope at 0. More generally include every speed at a negative order realized by an ergodic maximizing distribution as in the [cut theorem](law_cuts.md). At each such \(x\),
\[
  \boxed{\quad
     \dim_H E(A(x))=\dim_P E(A(x))=(f(x)+x)/\log3 .
        \quad}                                                       \tag{2}
\]
A single probability on trits attains this dimension. Its image on colors has exact dimension \(f(x)/\log2\). Almost every corresponding fiber has Hausdorff, packing and box dimensions \(x/\log3\), and the conditional trit probability there has that same exact dimension. These assertions include the case \(f(x)=0\).

## 1. One path experiment for all histories

Partition successive levels into deterministic blocks of lengths \(3,4,5,\ldots\). Given the infinite history, begin at the root. At each block end choose uniformly from the descendants of the current mark carrying **digit 2**, and use this site as the next mark. This produces a probability \(\nu_z\) on the fiber. The block trits are determined by the position chosen. Each new block starts at a 2.

Use \(n\) for a block end and \(r=O(\sqrt n)\) for the number of completed blocks. For a sampled trit prefix \(\xi\) of length \(n\) let \(X_i\) be the expansion length of its \(i\)-th block, treated as a trit word on its own, and set \(B=\prod_{i=1}^r X_i\). A block has length at least three in levels, so its expansion has at least three digits. At least \(X_i/5\) of them are 2 since there are no triples. Thus
\[
        B^{-1}\le\nu_z[\xi]\le5^r B^{-1}.                            \tag{3}
\]
These prefix probabilities depend only on \(k_n\), including the orientation needed to select the last digit. Write them also as \(\nu_{k_n}[\xi]\).

For every \(t\le0\) there is a bound **summed over all histories** at this depth,
\[
\begin{aligned}
 \sum_{k_n}\nu_{k_n}\{\log B\le yn\}
    &\le 2\cdot5^r e^{-tyn}\prod_{i=1}^r Z_{m_i}(t)\\
    &\le\exp\{n(b(t)-ty)+o(n)\},                                    \tag{4}
\end{aligned}
\]
where \(m_i\) are the block lengths and \(Z_m(t)\) is the sum defining \(b\). Indeed \(1/B=B^{-t}\prod X_i^{t-1}\) and \(B^{-t}\le e^{-tyn}\) on the event. Each full prefix is counted at most twice. Now drop the consistency conditions between the blocks. In one block the sum of \(X_i^{t-1}\) over trit words starting at a 2 is at most \(Z_{m_i}(t)\), since an oriented key supplies exactly its length in positions. This proves the first inequality. The second uses convergence of the pressure with block length and \(r=o(n)\).

## 2. Exceptional fibers and all slopes in the theorem

Fix \(y'>y,\ \delta>0,\ t\le0\). Call a history bad at an endpoint \(n\) if its conditional probability of \(\log B\le y'n\) exceeds \(e^{-\delta n}\). By (4) the number of bad cylinders of \(n\) colors is at most
\[
                    \exp\{n(b(t)-ty'+\delta)+o(n)\}.                \tag{5}
\]
Outside the limsup of these cylinders the conditional probabilities are summable over the endpoints. Hence for \(\nu_z\)-almost every path, (3) gives
\[
             \liminf_n -n^{-1}\log\nu_z[\xi_{0:n}]\ \ge y' .
\]
Here the assertion extends from block ends to all depths by monotonicity, since adjacent endpoints have ratio tending to one. The mass distribution principle gives fiber dimension at least \(y'/\log3\). Therefore the set in (1) is contained in that limsup. Sum the covering costs from (5), taking an empty limsup when the exponent is strictly negative. Let \(y'\downarrow y\) and \(\delta\downarrow0\) at fixed \(t\), then optimize over \(t\). This proves (1).

Choose \(x\) from the theorem and the cut probability \(\gamma\) of [the marked-cut result](law_cuts.md). It satisfies almost surely
\[
    \log L_n/n\longrightarrow x,\qquad
          -\log\gamma[k_n]/n\longrightarrow h=f(x).                 \tag{6}
\]
For every \(y<x\) some \(t<0\) satisfies \(b(t)-ty<h\). At a negative maximizing order take that order. At \(x=u\) send \(t\to-\infty\). At the left slope of zero take a sufficiently small negative order. By (4), the joint probability of \(\log B\le yn\) and \(\gamma[k_n]\le e^{-n(h-\epsilon)}\) is summable for sufficiently small \(\epsilon>0\). Apply (6), Borel–Cantelli and (3). The joint lower limit of the conditional information divided by \(n\) is at least \(x\).

For the reverse inequality at any depth there are just \(L_n\) trit prefixes in the fiber. The conditional probability of sampling one of mass below \(e^{-\epsilon n}/L_n\) is at most \(e^{-\epsilon n}\). This proves, using (6),
\[
           -\log\nu_z[\xi_{0:n}]/n\longrightarrow x                 \tag{7}
\]
almost surely in the joint experiment. Disintegrate to obtain the conditional assertion. The box estimate follows directly from the cylinder count \(L_n\). Thus the set in (1) at \(x\) has full \(\gamma\)-measure, proving equality there.

## 3. Joint dimension

Let \(\sigma=\int\nu_z\,d\gamma(z)\). At an endpoint the probability of a pair \(k_n,\xi_{0:n}\) is exactly \(\gamma[k_n]\nu_{k_n}[\xi_{0:n}]\). For fixed trits there are at most two such pairs. The probability that the sampled pair has mass smaller than \(e^{-\epsilon n}\sigma[\xi_{0:n}]\) is at most \(2e^{-\epsilon n}\), by summing first over the trits. Equations (6) and (7) now give
\[
              -\log\sigma[\xi_{0:n}]/n\longrightarrow h+x .
\]
Again interpolate by monotonicity. The infinite trits determine the history, so \(\nu_z\) are indeed conditional probabilities. This proves the Hausdorff lower bound of (2).

At a fixed depth the trit words starting in 2 with \(L_n\le e^{n(x+\epsilon)}\) number at most
\[
                    e^{(1-t)n(x+\epsilon)} Z_n(t),\qquad t\le0.
\]
Apply upper box dimension to sets on which the bound for \(L_n\) holds from a fixed depth on, then use countable stability of packing dimension. Send \(\epsilon\downarrow0\) and infimize over \(t\). This proves (2).

## 4. A lower bound from the size of any collection of histories

Let \(C\) be a nonempty Borel collection with \((\log2)\dim_H C=s\). Put
\[
                     v(s)=\sup\{y:f(y)<s\}.
\]
This is finite since \(s\le b(0)\) and \(f\) is constant equal to \(b(0)\) from the left slope at 0 onward. Also \(v(s)\ge u\). Then
\[
                    (\log3)\dim_H E(C)\ \ge s+v(s).                 \tag{8}
\]
For \(s=0\) one fiber suffices since \(v(0)=u\). Otherwise fix \(y\) with \(f(y)<s\), choose \(0<s'<s\) with \(s'>f(y)\), and take a Frostman probability on \(C\) with cylinder masses at most a constant times \(e^{-s'n}\). The argument from (4) through (7) gives conditional lower information rate at least \(y\) without the length assumption in (6). The two-pair comparison then gives joint lower rate at least \(s'+y\). Let \(s'\uparrow s\) and take the supremum in \(y\). Equality in (8) holds for \(C=A(x)\) at every speed of the theorem by (2), (6), the color dimension theorem and \(v(f(x))=x\).

The proof uses trits read from the seed towards its descendants. Reading a prescribed suffix of a long path asks a different question. In particular (2) alone does not give dimensions of the slow levels for the metric on ordinary digit prefixes.
