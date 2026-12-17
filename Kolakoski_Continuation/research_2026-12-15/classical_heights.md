# Fixed-height moments of the factors that actually occur

16 December 2026 · Proposed proof for review

Count distinct words anywhere in \(W=221121\ldots\), with no frequency weighting or cutoff on the search position. For real \(t\) set
\[
 V_h(t)=\sum_{\substack{v\text{ occurs in }W\\ H(v)=h}} |v|^{t-2},
\]
where \(H\) stops at the first empty or one-letter trimmed derivative. Write \(B_h(t)\) for the sum of the \(t\)-th powers of the lengths of the distinct actual **seed-2** keys of height \(h\), and \(U_h(t)\) for the sum allowing both seeds. A key includes every entering color. Use the [classical pressures](classical_complexity.md)
\[
 b(t)=\lim h^{-1}\log B_h(t)\quad(t\le0),\qquad
 a(t)=\lim h^{-1}\log U_h(t)\quad(t\ge1).
\]
These are defined without assuming that every smooth word occurs.

**Theorem.** With the same two ranges,
\[
 \boxed{\displaystyle \lim_{h\to\infty}\frac{\log V_h(t)}h=
    \begin{cases} b(t)&t\le0,\\ a(t)&t\ge1 .\end{cases}}            \tag{1}
\]
In particular the count of all factors at exact height \(h\) is
\(\exp(h a(2)+o(h))\). The inverse length and inverse square sums measure the two distinct entropies \(a(1)\) and \(b(0)\). Equality of **either** with the corresponding full value \(\log3\) or \(\log2\) is equivalent to occurrence of every smooth word, by the [forbidden-block argument](classical_complexity.md#7-a-missing-word-forces-a-strict-change-at-order-one). No such equality is inferred from finite coverage.

Here are stronger comparisons. Constants may depend on \(t\), and \(C,A>0\) are finite.
\[
 \begin{array}{rlr}
 c_t e^{h b(t)}\le V_h(t)\le C_t B_h(t) & & t<0,\\
 c(1+h)^{-A}e^{h b(0)}\le V_h(0)\le C(1+h) B_h(0),\\
 V_h(t)\le C_t U_h(t)&& t\ge1.
 \end{array}                                                     \tag{2}
\]
Let \(r_-\) be the limiting minimum length root for unrestricted literal integrations of the digit 2. Then
\[
 \begin{aligned}
 V_h(t)&\asymp_t B_h(t) &&\text{if }t<0,\ b(t)<0,\\
 V_h(t)&\asymp_t U_h(t) &&\text{if }t\ge1,\ t\log r_-> a(1).
 \end{aligned}                                                   \tag{3}
\]
In particular the second comparison applies for \(t\ge4\) just from \(r_-\ge4/3\), or for \(t\ge3\) with stronger uniform bounds as explained below. For the **full** language the [two-tree proof](height_moments.md) gives constant comparisons for all real \(t\), including the range \(0<t<1\) not treated by (1).

## 1. Bounded changes of height and the upper estimates

For a factor \(v\) of height \(h\ge1\), its derivative occurs in the parent row. Conversely a nonempty factor can be lifted to a factor of height one greater by integrating and supplying the compulsory guards. At the one-sided origin the first digit is 2 and needs no left guard. A fixed lift is injective because the derivative recovers the word. The number of lifts per word is at most eight, and lengths change by factors between 1 and 4. Thus
\[
               D_t^{-1} V_h(t)\le V_{h+1}(t)\le D_t V_h(t)         \tag{4}
\]
with a fixed \(D_t>1\), including \(h=0\) after adjusting the constant. The empty terminal at height one is handled separately.

For \(h>3\) use the [two assignments](classical_complexity.md#2-two-ways-to-read-the-height-of-a-factor) at \(j=h-3\). A length-\(n\) factor can be assigned to a seed-2 key of length at most \(n\), or, independently, to a key of either seed of length at least \(n/28\). In either case one key accounts for at most \(C n\) length-\(n\) words. For \(t<0\) sum \(C n^{t-1}\) over \(n\ge L\) for a short key of length \(L\). For \(t>0\) sum over \(n\le28L\) for a long key. Each costs \(O_t(L^t)\). Every key continues at the same driver position, with lengths increasing by at most two per step, so the change from \(j\) to \(h\) costs a constant. At \(t=0\) truncate the first sum at \(n\le3\cdot 2^h\), from the inverse derivative bound, and use the harmonic sum. This proves all the upper estimates.

## 2. The long-key side

For \(t\ge1\) there is a convolution in the other direction,
\[
       U_h(t)\le C_t\sum_{j=0}^h U_{h-j}(1)V_j(t).                \tag{5}
\]
Take a key of length \(L\) and all its interior intervals of lengths between \(L/4\) and \(L/2\), using the single site for \(L=1\). There are at least \(c L^2\), each with weight at least \(c_t L^{t-2}\). Each word so obtained has height \(j\le h\) since the derivative of a factor is a factor of the full run list and the original input was one digit.

A word of height \(j\) determines the phase of the last \(j\) integrations at its terminal cut and the location of the cut in the word. The terminal is a singleton or a gap. At a gap take the digit just to the right. It exists within the intermediate expansion since a gap has a letter on either side at the first inverse step. Thus the corresponding site lies in the tile after the first \(h-j\) integrations. To specify it, give the key of those integrations and one position in the output. This costs at most \(U_{h-j}(1)\) choices. With the intermediate tile now given, the last \(j\) entering colors at its beginning are recovered from those at the indicated site, by the successive phase permutations. This also locates the word inside the final tile. At \(j=0\) the same count simply specifies a site. Summing these multiplicity bounds proves (5).

If \(t>1\), strict increase gives \(a(t)>a(1)\). By (2) on the upper side, \(V_j(t)\le\exp(j a(t)+o(j))\). In (5) the terms \(h-j\ge\epsilon h\) are exponentially negligible relative to \(U_h(t)=\exp(h a(t)+o(h))\). Indeed the two errors in using the growth rates at indices bounded by \(h\) are uniformly \(o(h)\). Some \(j\ge(1-\epsilon)h\) therefore has
\[
             \log V_j(t)\ge h a(t)-\epsilon h a(1)-o(h).
\]
Use (4) and send \(\epsilon\) to zero. This proves (1) for \(t>1\). The normalized logs of \(V_h\) are equi-Lipschitz in \(t\), by \(1\le |v|\le3\cdot2^h\). Taking \(t\) down to 1 proves the endpoint.

For the second comparison in (3), choose \(1<r<r_-\) with \(t\log r>a(1)\). Each tile of length \(L\ge2\) after any further \(k\) integrations has length at least \(c_r r^k L\). Indeed at least one in each three letters is 2 and the assertion for that seed follows from the definition of \(r_-\). A two-letter input with no 2 becomes a transition at the first step. At most two keys at a given positive height have length one, and at least one key has length at least two. Continuing the other keys injectively gives, also with \(j=0\) by a constant adjustment,
\[
              U_j(t)\le C_r' r^{-t(h-j)}U_h(t).
\]
By the upper estimate, the tail of (5) with \(h-j\ge m\) now costs at most
\(C U_h(t)\sum_{k\ge m}r^{-tk}U_k(1)\). Choose a fixed \(m\) making this less than half of \(U_h(t)\). The remaining terms are bounded by a constant times \(V_h(t)\) using (4).

For a small fully finite threshold, the 42 smooth words of length nine each have digit sum at least 13. This is checked by extending the two singletons one letter at a time, retaining a word if it has no triple and its trimmed derivative is already in the shorter lists. Splitting longer words into nines gives digit sum at least \((13/9)L-O(1)\). Uniform divergence of literal lengths from seed 2 yields \(r_-\ge13/9\). Since \(13^3>3\cdot9^3\) and \(a(1)\le\log3\), the second condition in (3) holds for all \(t\ge3\).

## 3. The short-key side at negative pressure

Let \(\ell_h\) be the shortest actual seed-2 length. There is a lower bound
\[
                     V_h(t)\ge c_t \ell_h^t .                     \tag{6}
\]
For large \(h\), choose a shortest tile. After the first \(k\) integrations with \(k\) a fixed sufficiently large integer, its intermediate word has length at least 12. It contains three distinct twos in order. Each produces a subtile of length at least \(\ell_{h-k}\ge2^{-k}\ell_h\), since a shortest key can always be continued. Start in the first such subtile and end in the third. All the resulting intervals have length comparable to \(\ell_h\) and contain the entire second subtile. The [reconstruction lemma](classical_complexity.md#5-a-bounded-number-of-reconstructions-at-one-height) gives height at least \(h-k-C\) and bounded multiplicity, with constants allowed to depend on \(k\). Indeed given the word, the key and position of the middle tile have boundedly many possibilities since its length is a positive fraction of the word. Its position fixes the interval in this one chosen occurrence. Height is at most \(h\) by containment. There are at least \(c\ell_h^2\) intervals. Apply (4) across this bounded height range to prove (6).

At fixed \(h\), take one occurrence of every seed-2 key and group them by length \(R\le L<2R\), with \(R=2^m\). At most four in a group can begin before site \(4R\), by disjointness. When \(t<0\) the total weight \(L^t\) of exceptions over all groups is at most \(C_t\ell_h^t\), covered by (6). Each other key supplies at least \(c R^2\) containing intervals of lengths from \(3R\) through \(4R\), by varying the start and end. At given \(h\) the same reconstruction lemma bounds their multiplicity by an absolute constant and puts their heights at least \(h-C\). The length ranges across groups have bounded overlap. Thus
\[
             B_h(t)\le C_t\sum_{j\ge\max(0,h-C)} V_j(t)
                         \qquad(t<0).                            \tag{7}
\]
If \(b(t)<0\), submultiplicativity up to a constant gives \(B_{h+k}(t)\le C_t B_h(t)B_k(t)\) for \(h\ge3\). Use the upper estimate in (2) to absorb a tail \(j\ge h+m\) in (7), since \(\sum B_k(t)\) converges. Equation (4) finishes the first comparison in (3).

## 4. A fixed-time entropy argument for every \(t\le0\)

This argument gives the lower estimates in (2) even when (7) diverges. It uses the [variational law formula](law_pressure.md) and the [common tree of choices](counting_restart.md#1-information-available-in-one-expansion). We give the details of the charging argument because stopping at a prescribed height differs from stopping at a prescribed length.

Choose a stationary distribution \(\pi\) on horizontal laws attaining
\[
               b(t)=h_\pm(\pi)+t\chi(\pi).
\]
Generate a path of \(h\) integrations in stationarity, conditionally choosing a pair of complementary child laws first and then a side with the prescribed probabilities. For coincident laws use two equiprobable labels. Let \(G\) be the product of the mean digits of the \(h\) input row laws along this path, so \(E\log G=h\chi(\pi)\). At the root use a row sampled conditional on digit 2, and generate all branches simultaneously, using opposite entering colors for the two sides at any split. Freeze all randomness except the choices of sides in a tree \(\mathcal T\). The conditional entropy of the chosen path given this tree, averaged over trees, is \(h h_\pm(\pi)\) by the chain rule. The path determines a key injectively given the tree.

Conditional on the law path, the bottom row is the law at a typical \(h\)-cut, conditioned on the ancestral digit 2. Without this conditioning its tile length has mean \(G\). Conditioning increases probabilities and expectations of nonnegative variables by at most three. Write \(L\) for the actual length and \(\Delta=\log(G/L)\). Consequently \(E\Delta^-\le3\), where the superscript denotes the negative part.

Choose a length uniformly from \(2L,\ldots,3L-1\) and independently start the window uniformly from the \(L\) sites up to and including the beginning of this tile. The resulting word \(v\) is in the language and covers the tile. By bounded reconstruction, \(H=H(v)\ge h-C\) and \(v,\mathcal T,h\) recover the path, length and offset with bounded ambiguity. Thus, with Shannon entropy \({\cal H}\) in nats,
\[
       {\cal H}(v)+(t-2)E\log|v|
                \ge h h_\pm(\pi)+t E\log L-C_t
                =h b(t)-t E\Delta-C_t .                          \tag{8}
\]
Indeed one can first condition on the tree for the entropy lower bound, and the two uniform choices give \(2E\log L\).

For every fixed \(B>0\),
\[
  E(H-h)^+\le B^{-1}E\Delta^++C_B,\qquad
  E(H-h)^+\le C\log(2+h).                                         \tag{9}
\]
To verify these bounds first restrict \(L\) to one dyadic interval \([R,2R)\). On \(H\ge h+u\) there are at least \(c(4/3)^u\) level-\(h\) cuts within distance \(6R\) of the starting cut of the tile. Indeed after \(h\) derivatives the surviving interval in the parent has height at least \(u\), hence at least \(c(4/3)^u\) letters by the [minimum length estimate](coverage.md#3-how-far-the-code-list-is-needed) or the no-triple bound iterated from a fixed large height. Its cuts lie within the window. Under the law at a typical cut, have each cut with tile length at least \(R\) send one unit to every cut within \(6R\). Each cut receives at most 13 units by disjointness. Translation invariance under the next cut equates the expected incoming and outgoing sums, by adding over relative cut indices. This bounds the probability in this band by \(C(3/4)^u\), even after the factor three for conditioning. The argument is conditional on the law path.

There are \(O(1+h)\) bands in total, proving the second estimate of (9) by summing the tail, capped at one. For the first, restrict to \(-u\le\Delta\le Bu\) to use only \(O(1+(1+B)u)\) bands relative to \(G\). The event \(\Delta<-u\) has probability at most \(3 e^{-u}\). The remaining probabilities \(\Pr(\Delta>Bu)\) sum over \(u\ge1\) to at most \(B^{-1}E\Delta^+\). This proves (9).

Finally, decompose the left side of (8) by \(H\). The entropy of \(H\) is at most \(C+E(H-h)^+\), by comparison with a geometric law starting at \(h-C\). At each height \(j\), the conditional entropy plus the conditional mean of \((t-2)\log|v|\) is at most \(\log V_j(t)\), by nonnegativity of relative entropy. Use (4) to obtain
\[
      \log V_h(t)\ \ge\ h b(t)-t E\Delta-C_t'-C_t' E(H-h)^+ .
\]
For \(t<0\) take \(B>C_t'/|t|\) in (9) and use \(E\Delta^-\le3\). For \(t=0\) use the logarithmic bound. This completes (2) and (1).

All these results transfer to \(K=1W\). For upper estimates the same assignments apply there, with the one additional permanently singleton key at the origin. It does not enter the seed-2 sum and adds at most one to \(U_h(t)\). For lower estimates every factor of \(W\) remains present.
