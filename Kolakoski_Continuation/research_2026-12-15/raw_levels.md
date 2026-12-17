# The Hausdorff dimension at the fair growth rate

16 December 2026

Let \(X\) be the set of one-sided infinite smooth rows. In the [raw prefix metric](raw_metric.md), unequal rows with a common prefix of length exactly \(n\) have distance \(1/\max(1,n)\). Let \(\rho\) be the canonical law on these rows. Use
\[
 q=3/2,\qquad \gamma=\log3/\log q,\qquad
 u=\Psi'_-(0),\qquad \chi=\Psi'_+(1).
\]
Here \(\Psi\) is the [literal length pressure](complexity.md), \(u\) is the [almost sure log growth per integration with fair colors](fair_speed.md), and \(\chi\) is the [corresponding speed at a canonical site](threshold_paths.md). Thus \(0<u\le\log q\le\chi\). These inequalities allow equality throughout.

For \(v>0\) consider
\[
 E_v=\left\{x\in X:\ \lim_{n\to\infty}
           \frac{-\log\rho[x[0:n]]}{\log n}=\frac{\log 3}{v}\right\}.
\]
Equivalently the number \(H(x[0:n])\) of trimmed derivatives needed to reach length at most one, divided by \(\log n\), tends to \(1/v\). Indeed a prefix of height \(j\) has canonical mass \(3^{-j}2^{-e}\) with \(e=0\) or 1.

**Theorem.** Both of the following level sets have exact Hausdorff and packing dimensions:
\[
 \boxed{\begin{aligned}
 \dim_H E_u=\dim_P E_u &=1+\frac{\log 2}{u},\\
 \dim_H E_\chi=\dim_P E_\chi &=\frac{\log 3}{\chi}.
 \end{aligned}}                                                     \tag{1}
\]
Consequently, with \(1+d\) the exponent of full smooth complexity,
\[
 \boxed{\quad
 \gamma\le 1+\frac{\log2}{u}\le\dim_H X\le\dim_P X=1+d .
 \quad}                                                             \tag{2}
\]
In particular if \(d=\log 2/\log q\), then both dimensions equal \(\gamma\), **even without a constant-factor bound on complexity or any length regularity hypothesis**. The first inequality in (2) is strict if \(u<\log q\). Every nonempty open subset has the same two dimensions as \(X\) by [the embeddings](raw_packing.md).

The canonical measure itself has dimension only \(\log3/\chi\) in this metric. The lower bound in (2) comes from other measures on actual raw prefixes. The forward [tree of integration instructions](tree_dimension.md) by itself would miss the contribution of a position within each long word.

## 1. Upper bounds from counts

Use the [canonical moment identity](renyi.md), in particular
\[
        \sum_{|w|=n}\rho[w]^{\log2/\log3}\le C n .
\]
The number of prefixes of height at most \(j\) is therefore bounded by \(C' n2^j\). The sum of the masses themselves gives the other bound \(2\cdot3^j\). For each \(v\), write \(E_v\) as a subset of the union over \(N\) of sets on which
\(H(x[0:n])\le(1/v+\epsilon)\log n\) for all \(n\ge N\). These two counts bound the upper box dimension of each set. Taking the countable union and sending \(\epsilon\downarrow0\) gives
\[
       \dim_P E_v\le\min(1+(\log2)/v,(\log3)/v).
\]
For example one may sum the packing costs in dyadic radius bands on each set as in [the packing argument](raw_packing.md). More generally the same argument with any real moment in that identity gives
\[
 \dim_P E_v\le\inf_{t\in\mathbb R}
     \left(1-t+\frac{\log2+\Psi(t)}{v}\right)                       \tag{3}
\]
for nonempty levels, using a two-sided height band and then a fixed \(t\) at a time.

By the [fixed-origin information theorem](threshold_paths.md), \(\rho(E_\chi)=1\). The local mass estimate restricted to a positive-mass set where it holds past a common cutoff gives \(\dim_H E_\chi\ge\log3/\chi\). This proves the second line of (1).

## 2. A family of independent block laws

Fix an integer \(k\ge1\). Work in the direction of expansion, from older ancestors to their descendants. A trit \(t_i\) gives the digit \(a(t_i)=1,2,2\) and child offset \(b(t_i)=0,0,1\) in trit order \(0,1,2\). A string of \(k\) trits is in bijection with

* a seed and the first \(k-1\) entering colors,
* one offset among the \(L_k\) positions in the resulting \(k\)-step expansion.

The last color does not affect \(L_k\) or this offset. To invert the map, trace the position back through its runs, as in [the position formula](ray_offsets.md). Use independent blocks on the entire axis, with boundaries at the multiples of \(k\). In each block choose the \(k\) bits of its history independently and fairly, then choose the offset uniformly in that history. A particular block has probability
\[
          2^{-k}/L_k,\qquad
          h_k=k\log2+m_k,\qquad m_k=E_{\rm fair}\log L_k,           \tag{4}
\]
where \(h_k\) is the block entropy. The expectation in \(m_k\) uses a fair seed. In particular all trit blocks have positive probability. We have \(m_k/k\to u\).

At time zero use digit \(a(t_0)\) and the trits at negative times, nearest ancestor first. To construct the \(h\)-tile and its mark at time zero, start with digit \(a(t_{-h})\). Give each marked run the color \(a(t_{i+1})\), choose the child of index \(b(t_i)\) and alternate colors along the rest of the row. Thus for current position \(r_i\) the entering color is \(a(t_{i+1})\) flipped when \(r_i\) is odd. The resulting tiles with their marks nest as \(h\) increases. The right arms from the mark, inclusive, give a single infinite smooth ray once their lengths tend to infinity. We show this below. Call the induced law on rays \(\mu_k\).

**Fairness at any block boundary.** From a seed at time \(jk\) the entire future sequence of entering colors for the expansion of this site has the fair law. More generally take a finite word with a specified mark at this time, with letters given up to complementation by the past and the mark colored by the new fair seed. The first \(k-1\) colors of the expansion of the marked site are the fair bits just drawn. The entering colors for the larger word are obtained by triangular flips, since the part preceding the site in each successive row has already been determined when the corresponding color is used. At the last step the color at the new mark is the next independent seed. Its offset has already been chosen, so this is one more fair bit up to a known flip. Repeat conditionally, using the fresh \(k-1\) bits of that next block. This proves the assertion by induction. In particular a different site already specified in the same word at a block boundary also receives fair future colors, by another triangular change. No assertion of independence between distinct sites is needed.

## 3. Growth when the *end* time is fixed

Let \(L^{\rm in}_h\) and \(R_h\) be the length and the right arm of the enclosing tile of depth \(h\) at time zero. Almost surely, along multiples of \(k\),
\[
 \frac1h\log L^{\rm in}_h\longrightarrow u,\qquad
 \frac1h\log R_h\longrightarrow u,\qquad
 \frac1h H(\text{right arm at }h)\longrightarrow1 .                \tag{5}
\]
We give details since almost sure growth for a *fixed start* does not directly imply a limit at a fixed end.

For \(\epsilon>0\) call a block boundary good if the forward expansion of its marked digit has length at most \(e^{(u+\epsilon)n}\) for all durations \(n\ge K\). By fairness and the [forward theorem](fair_speed.md), a finite deterministic \(K\) makes its probability positive. The shift by a block is ergodic. In the negative time direction the good boundaries have positive limiting density. For all large multiples \(h\) there is one at time \(-m\) with \(h\le m\le(1+\epsilon)h\), by subtracting the two counting asymptotics. By nesting,
\[
              R_h\le L^{\rm in}_h\le e^{(u+\epsilon)m}.
\]
Send \(\epsilon\) to zero along a sequence.

For the reverse estimate fix \(0<\epsilon<\min(u,1)\). Among the first \(\lfloor\epsilon h/k\rfloor\) blocks after time \(-h\) there are eventually at least seven trits indicating a **first** child of a double. Indeed the number of blocks containing such a trit has a positive limiting fraction in this interval by the same ergodic argument. At the block boundary \(-j\) ending this portion we have \(j\ge(1-\epsilon)h\). At least seven distinct sites to the right of the mark have now been added inside the tile, since each such choice contributes a sibling and all subsequent expansions are nonempty. Thus the arm at zero touches at least eight \(j\)-tiles. The [seven-tile bound](word_entropy.md) gives \(H(\text{arm})>j\). On the other hand \(H(\text{arm})\le h\), since retained letters after \(h\) derivatives must come from complete \(h\)-tiles.

At \(-j\) take the first site to the right of the mark in that expanded tile. Its existence is decided before the new seed of the block, and its future colors are fair by the boundary observation. For either possible seed the probability of a length below \(e^{(u-\epsilon)j}\) is exponentially small in \(j\) by [the lower deviation bound](fair_speed.md). These probabilities are summable over \(h\). By Borel–Cantelli the arm has length at least this much eventually. This proves (5). In particular the ray is defined almost surely. Since heights are nondecreasing on extension, sandwiching a prefix between arms at successive multiples of \(k\) gives
\[
                  H(x[0:n])/\log n\longrightarrow 1/u .
\]
Thus \(\mu_k(E_u)=1\).

## 4. Why missing the entire left side costs no exponent

We prove that \(\mu_k\) is exact dimensional, with
\[
      \lim_n\frac{-\log\mu_k[x[0:n]]}{\log n}
                 =\frac{h_k}{ku}
                 =\frac{\log2+m_k/k}{u}
                 \quad\text{almost surely}.                        \tag{6}
\]
For \(h\) a multiple of \(k\) a marked address specifies the digit at zero and the preceding \(h\) trits. Its information under the block law, divided by \(h\), tends almost surely to \(h_k/k\) by (4) and the strong law. The digit is fair and independent of these blocks. The address determines its whole right arm. Thus the probability of the observed prefix of any length \(n\le R_h\) is at least that of the address. Equation (5) gives the upper local dimension bound in (6).

For the other direction put \(r=h_k/k\). Fix \(\epsilon>0\) small. Restrict the block law to the event on which, for every multiple \(h\ge H_0\) of \(k\),

* the arm has length at most \(e^{(u+\epsilon)h}\) and height at least \((1-\epsilon)h\),
* the observed address has probability at most \(e^{-(r-\epsilon)h}\) in the unrestricted law.

These events increase to full probability as \(H_0\) increases. Write \(\xi\) for the pushforward of one restriction, without normalization. Fix a word \(w\) of length \(n\ge e^{(u+\epsilon)h}\) occurring in the restriction. There is a **single** shortest prefix \(z\) of \(w\) reaching height \((1-\epsilon)h\). Every address contributing to \(\xi[w]\) already specifies \(z\) inside its arm. Under the canonical law all \(2\cdot3^h\) addresses have the same mass, and the occurrence of each of these particular addresses forces \(z\). Therefore their number is at most
\[
              2\cdot3^h\rho[z]\le 2\cdot3^{\epsilon h}.
\]
It is immaterial how many possible extensions to the left produce that prefix. In the new law this proves
\[
              \xi[w]\le 2\exp\{-h(r-\epsilon-\epsilon\log3)\}.
\]
Take the largest multiple of \(k\) with \(e^{(u+\epsilon)h}\le n\). This already gives the Hausdorff lower bound on the full-measure level by using one positive restriction. To obtain (6) for \(\mu_k\) itself, the ratio \(\xi[x[0:n]]/\mu_k[x[0:n]]\) converges to \(d\xi/d\mu_k\) by martingale convergence and is positive in the limit \(\xi\)-almost everywhere. Thus the lower local dimension bound holds also for the unrestricted measure there. Exhaust by the restrictions and then let \(\epsilon\downarrow0\).

Taking \(k\to\infty\) in (6) proves the remaining lower bound of (1). The last equality in (2) is the [packing dimension theorem](raw_packing.md). The possibility that \(1+\log2/u<1+d\) is left open by these arguments. The later [variable-duration proof](raw_dimension.md) gives \(\dim_H X=1+d\) in either case.

[verify_levels.py](verify_levels.py) enumerates short independent blocks, checks the exact uniform law of the combined forward histories despite the change of mark, and tests the arm and prefix counting bounds. These are finite consistency checks on the construction. The limits use the arguments above.

The [orbit spectrum](orbit_spectrum.md) proves equality in (3) at the largest speed and at either one-sided slope of the pressure above 1. That argument also works on the actual language, with its own pressure and levels.
