# Two counts with a randomly chosen local height

17 December 2026 · Proposed proof for review

In the fixed word \(W=221121\ldots\) choose a start \(x\) uniformly in the first \(D_N=2\cdot3^N\) digits. Let \(q=3/2\), \(K=1W\). At height \(h\), read forward from a start until the \(h\)-th trimmed run derivative first leaves one digit, or until \(\lfloor 6q^h\rfloor\) digits have been read, whichever comes first. A trimmed derivative lists the run lengths, deleting a run of length one at either end. See the [example](single_count.md). Include the chosen start itself in both counts below.

* Let \(M\) count matches of the height-\(N\) string among all \(D_N\) starts.
* Independently choose a uniform integer \(h\) between \(\lceil N/6\rceil\) and \(\lfloor N/3\rfloor\), inclusive. Let \(J\) count matches of the height-\(h\) string in the aligned block of \(D_h\) starts containing \(x\).

Only the starting sites are restricted. The strings can continue beyond the block. Randomizing the height means that probabilities or averages are computed over all pairs \((x,h)\). Data from one height alone need not suffice for the new test.

**Theorem.** Choose integers \(m=m_N\ge0\) and deterministic bounds \(B=B_N\ge1,\ A=A_N\ge1\). If
\[
    \Pr\{M>B\text{ or }J>A\}\to0,\qquad
    \boxed{\quad \frac{B(m+1)}N(1+\log B+\log A)\to0,\quad}       \tag{1}
\]
then for any \(\ell=o(q^m)\), the distributions of all length-\(\ell\) words in the first \(n\) starts of \(W\) or \(K\) converge in total variation to the canonical distributions. This holds uniformly for \(D_N/3\le n\le D_N\). At \(m=0\) the same hypotheses give ordinary digit half-density. All asymptotic hypotheses on the counts in the actual word are open.

For example if both counts divided by \(N^a\) are tight, \(0<a<1\), the conclusion applies whenever \(\log(\ell+1)=o(N^{1-a}/\log N)\). To see this take \(m\) on a strictly intermediate scale between \(\log(\ell+1)\) and \(N^{1-a}/\log N\), and take \(A,B\) to be \(N^a\) times a slowly diverging factor. With both counts tight one gets all \(\log\ell=o(N)\). The [fixed-height proof](two_blocks.md) already gives this last conclusion with just \(h=\lfloor N/3\rfloor\). Here even the global count can grow, and we need no separate hypothesis on the lengths of abstract tiles.

The key is to follow one particular letter as more colors are read. We compare the next few bits of its local type to fair bits, measuring the error at the sampled letter. Changing the local height lets many of these comparisons use **the very same initial word and letter** in the uniform experiment.

## 1. The two probability laws inside a tile

Use the [shifted tiles](single_count.md) on the positive sites of \(W\). They are nested intervals with endpoints \(P^i(j)\), where \(P(j)=\sum_{t<j}W_t-1\), \(j\ge1\). At one integration the colors alternate on successive input letters. With entering color \(c\), send a 1 to \(3-c\) and a 2 to \((3-c)c\). A type gives the seed digit and the entering colors in order. A slot specifies a type and a marked output position. Each depth-\(i\) slot determines its stopped string, and each has three refinements one level higher. At a uniform slot the marked digit is fair and the successive trits going up to the seed are independent uniform choices of only child of 1, first child of 2 or second child of 2. Indeed each choice recovers the parent digit and the position in its image, and passing a preceding word permutes entering colors. These facts apply to abstract slots whether or not they occur in \(W\).

Set \(k=\lfloor N/3\rfloor,\ b=N-k\). At a tested height \(h\) consider one complete tile \(T\) of depth \(b+h\). Undo \(h\) integrations. This gives a word of \(a\) letters, each generating a depth-\(h\) tile inside \(T\). Choose one of these \(a\) letters uniformly. Its type \(v\), of \(h+1\) bits beginning with the letter, has a distribution \(p\) specific to \(T\). Let \(P_*\) denote fair independent bits. Put
\[
  X_i(v)=L_i(v)/q^i,\quad Z=E_p X_h=\frac{|T|}{a q^h},\quad
  r(v)=2^{h+1}p(v).
\]
Here \(L_i\) is the letter's image length after \(i\) integrations. \(X_i\) is known after \(i\) bits, before seeing the last orientation, and \(X_0=1\). The pair of possible next lengths sums to three times the present length. Thus \(X_i\) is a mean-one martingale under \(P_*\).

If the **site** is uniform in \(T\), the chosen letter has type law \(\widetilde p=pX_h/Z\). The reference law for a uniform abstract height-\(h\) slot is \(Q=P_* X_h\). In particular
\[
       \frac{\widetilde p(v)}{Q(v)}
          =\frac{r(v)}Z=\frac{D_h c_v}{|T|},                     \tag{2}
\]
where \(c_v=a p(v)\). Under either site sampling rule, given the type, every output offset is equally likely.

## 2. One test for each final block of bits

Write \(d=m+1\). Number bits from 0. For \(m\le i\le h\), keep the first \(i-m\) bits \(u\), then read the block \(z\) at indices \(i-m,\ldots,i\). All quantities below are on prefixes of \(v\) that have positive \(p\)-probability. Let
\[
 \begin{aligned}
  r_i&=2^d p(z\mid u),&
  Y_i&=X_i/X_{i-m},\\
  \mu_i&=E_p(Y_i\mid u),&
  \Lambda_i&=r_i/\mu_i .
 \end{aligned}                                                     \tag{3}
\]
Use \(\mu_i=1\) when \(m=0\), and set it to one also at null prefixes for tests under a different law. Write \(T_i\) for \(T\) with its last \(h-i\) integrations undone. These prefix probabilities are precisely the counts from the same \(a\) letters in \(T_i\).

At a uniform site of \(T_i\), conditional on \(u\), the law of \(z\) is \(p(z\mid u)Y_i/\mu_i\). Compare it to fair bits weighted by \(Y_i\), a probability by the martingale identity. The density ratio is exactly \(\Lambda_i\). Choosing a uniform output offset under this latter law gives the uniform depth-\(m\) slot distribution. Indeed after \(i-m\) integrations the word is fixed up to a fair orientation. For each letter in it, the remaining \(m\) colors entering that letter are fair independent bits, by the permutation property. Counting all output sites adds precisely the weight proportional to \(Y_i\). This also works for \(i=m\), when the first randomized bit gives the seed.

Write \(\delta_m(T)\) for the total variation distance of its depth-\(m\) slot distribution from uniform. For \(0<\eta\le1/4\) call index \(i\) marked when
\[
                    \Lambda_i>(1+\eta)/(1-\eta).
\]
Taking the positive excess of the two conditional probabilities, then averaging over \(u\) at \(i=h\), gives
\[
               \delta_m(T)\le 2\eta+\widetilde p\{h\text{ marked}\}. \tag{4}
\]
In fact total variation is the expectation of \((1-1/\Lambda_i)_+\) under the first law, which costs at most \(2\eta\) off the marked set. The comparison allows every conditional prefix to give a different event.

## 3. A bound along the path of the selected letter

Count only indices in
\[
                I_h=\{i:m\le i\le h,\ i\equiv h\bmod d\}.
\]
Their blocks of bits are disjoint. Let \(C_h\) count marked indices there. For \(R,U\ge1,\ L>0\) we claim that within every \(T\)
\[
 \boxed{\quad
   \widetilde p\{r/Z\le R,\ X_h\le U,\ C_h>2L\}
      \le 2U\sqrt{R/Z}\ \exp(-\eta^2L/64).
       \quad}                                                       \tag{5}
\]
Two different errors can give a mark. We bound the number of each.

**The conditional probability is too high.** Let \(C^+\) count indices with \(r_i>1+\eta\). On the block after a given prefix write \(s_z=p(z\mid u),\ f_z=2^{-d}\). Then
\[
   \sum_z\sqrt{s_z f_z}
    =1-\tfrac12\sum_z(\sqrt{s_z}-\sqrt{f_z})^2
    \le 1-\frac{\eta^2}{18}\sum_{s_z>(1+\eta)f_z}s_z,
\]
since \(1-1/\sqrt{1+\eta}\ge\eta/3\). Multiplying the summands on that set by \(e^{\eta^2/64}\) leaves the sum at most one. Apply this conditionally in each block under \(p\), using the factor \(r_i^{-1/2}\) times the exponential for a counted index. Treat any leftover initial bits as one block without the exponential. The conditional ratios multiply to the entire ratio \(r\). Thus
\[
                   E_p\big[e^{\eta^2 C^+/64}/\sqrt r\big]\le1 .
\]
On \(r\le RZ,\ X_h\le U\), multiplying by the site weight costs at most \(U/Z\). This gives \(U\sqrt{R/Z}\exp(-\eta^2 L/64)\) for the first tail.

**The normalization is too low.** Let \(C^-\) count indices where \(\mu_i<1-\eta\). This choice is known before reading the block. Multiply over just these indices, with empty products equal to one, and put
\[
                   F=\prod Y_i/\mu_i,\qquad G=\prod 1/Y_i .
\]
Conditioning before each block gives \(E_p F=1\). Also \(E_Q G=1\), since the density of \(Q\) on the first \(i\) bits relative to fair bits is \(X_i\), and on the first \(i-m\) bits is \(X_{i-m}\). In particular the last orientation in the block need not affect \(Y_i\). These identities use disjoint blocks and permit dependence between their tests.

Let \(E=\{r/Z\le R,\ X_h\le U\}\). Under the site law, Cauchy–Schwarz gives
\[
 E_{\widetilde p}[\mathbf1_E\sqrt{FG}]
 \le \sqrt{(U/Z)E_p F\cdot R E_Q G}=\sqrt{UR/Z}.
\]
But \(FG=\prod 1/\mu_i\ge(1-\eta)^{-C^-}\). This bounds the second tail by \(\sqrt{UR/Z}\exp(-\eta L/2)\). Either \(C^+\) or \(C^-\) exceeds \(L\) when \(C_h>2L\). This proves (5).

## 4. Using one common upper endpoint

Let \(Q_{b+h}\) denote the uniform law on all slots of depth \(b+h\). Given the outer type \(T\), the chosen letter has law \(\widetilde p\) on types inside that tile. Moreover
\[
      E_{Q_{b+h}}[1/Z]=1.                                         \tag{6}
\]
Indeed the type weight relative to fair bits is \(|T|/q^{b+h}\). Dividing by \(Z\) leaves \(a/q^b\), again of mean one. Thus averaging (5) costs at most \(2U\sqrt R\exp(-\eta^2 L/64)\).

Use a single string of \(b+k=N\) independent uniform trits, listed from the mark up. At each height \(h\) use its **last** \(b+h\) trits with any marked digit. The event
\[
                G_h=\{h\text{ marked and }C_h\le2L\}
\]
does not depend on that digit. Changing it complements the last output, flipping the final orientation for all letters in the sample. This just renames the last bit in the last comparison and preserves all the counts and ratios.

On one residue class modulo \(d\), take the largest height \(h\) where \(G_h\) holds, if one exists. At every smaller tested height \(i\) of this class the suffix of the trits moves the mark up by \(h-i\) levels. Its tile is \(T_i\), up to the irrelevant final orientation. Because **\(b\) stays fixed**, the \(a\) upper letters are the very same, and the ancestor of the mark at their level is the same particular letter. Its distribution of type prefixes over those \(a\) letters is exactly the projection used in (3). Therefore each \(G_i\) at these heights, including \(G_h\), uses a different marked index in \(C_h\). There are at most \(2L\) of them. With \(H\) the number of tested heights, taking expectations gives
\[
                 \frac1H\sum_h Q_{b+h}(G_h)\le \frac{2Ld}H.        \tag{7}
\]
In this argument an index can be marked without the enclosing precursor having a large total variation error. What matters is the conditional test at the selected letter.

## 5. From the two actual counts to the required cutoffs

For any fixed \(h\) consider all complete depth-\((b+h)\) tiles in the actual sample, omitting site zero. Their complement costs at most \((1+2^N)/D_N\). The fraction of sites with \(M\le B\) in **any** set of depth-\((b+h)\) slots is at most \(B\) times its uniform probability. Indeed every depth-\(N\) slot has at most \(B\) such sites, and each smaller slot has exactly \(3^{N-b-h}\) refinements. This proves the required comparison even when only a subset of the sites in a tile is used. It also allows the global strings to be uncapped.

First drop the sites with \(M>B\) or \(J>A\). Among the others we bound the cost of failing \(r/Z\le R\) or \(X_h\le U\).

1. A tile with \(|T|<D_h\) costs at most \(B D_h/q^{b+h}\) in total, by the uniform slot comparison and the weighting by length. This is at most \(B D_k/q^N\). In any longer tile, each offset of type \(v\) occurs \(c_v\) times. These sites have the same local string and meet at most \(2+|T|/D_h\) blocks. In each block at most \(A\) such sites can have \(J\le A\). By (2), where \(r/Z>R\) the fraction with \(J\le A\) is at most \(3A/R\). This argument conditions first on the tile and type, with the site uniform before the exclusions.
2. Let \(0\le j\le h\) be an integer. A depth-\(h\) tile with \(X_h>U\) has length greater than \(U q^h\) and consists of at most \(2^j\) depth-\((h-j)\) tiles. The last \(\lfloor6q^h\rfloor\) sites of each of the latter together cost at most \(6\cdot 2^j/U\) as a fraction of the larger tile. Elsewhere in it a depth-\((h-j)\) slot already determines all the capped letters. The uncapped height-\(h\) string reaches at least to the end of the larger tile by the [endpoint formula](single_count.md). Thus in each block at most \(D_{h-j}\) such labels occur, so the fraction of the full sample in this part with \(J\le A\) is at most \(A3^{-j}\).

The second estimate applies to complete small tiles inside each retained outer tile, even if an aligned block cuts through one of them. In particular it requires no comparison of abstract length moments.

## 6. The finite bound and the limit

Let \(\Delta_{N,m}\) be the maximum, over \(0\le n\le D_N\) and all sets of depth-\(m\) slots, of the absolute difference between the count in the first \(n\) sites and \(n\) times the uniform probability, divided by \(D_N\). Assign site zero any slot. Assume \(m\le\lceil N/6\rceil\le k\) and \(j\le\lceil N/6\rceil\). The preceding estimates give
\[
 \begin{aligned}
 \Delta_{N,m}\le{}&
 \frac{1+2^N}{D_N}+2\eta+\Pr\{M>B\text{ or }J>A\}\\
 &+\frac{B D_k}{q^N}+\frac{3A}R+\frac{6\cdot2^j}U+A3^{-j}\\
 &+ B\left(\frac{2Ld}{H}+2U\sqrt R\,e^{-\eta^2L/64}\right).
 \end{aligned}                                                     \tag{8}
\]
Indeed for each \(h\) decompose the shorter prefix into complete tiles of depth \(b+h\) plus the exceptional endpoints. Bound the sum of the errors on the complete tiles by (4). Count its marked sites in the **whole** sample, using §5, then the global comparison on the remaining marked sites. The ones with \(C_h\le2L\) use (7), the others use (5) and (6). Average over \(h\). The bound does not depend on the prefix length or event.

Under (1) choose \(s\to\infty\) so slowly that \(Bd(1+\log B+\log A+s)/N\to0\). For fixed \(\eta\) take
\[
 \begin{aligned}
  j&=\lceil(\log A+s)/\log 3\rceil,&
  U&=2^j e^s,& R&=Ae^s,\\
  L&=64\eta^{-2}\big(\log(2BU\sqrt R)+s\big).
 \end{aligned}
\]
All the bounds on the indices hold eventually, \(H\) is of order \(N\), and \(D_k/q^N\) tends to zero exponentially since \(3^{1/3}<q\). Thus the upper limit of (8) is at most \(2\eta\). Let \(\eta\) decrease to zero.

Dividing by \(n\) for \(D_N/3\le n\le D_N\) costs at most a factor of three. A uniform slot of depth \(m\) determines the next \(\ell\) letters within its tile except in a set of probability at most \((\ell-1)/q^m\), counting the last \(\ell-1\) possible offsets. Couple equal slots to the [canonical forward distribution](two_blocks.md) and use this bound for the exceptional set. Site zero costs at most \(1/n\). Omitting the final \(\ell-1\) starts or restoring the initial 1 to form \(K\) has vanishing effect. For the digit alone at depth zero there are no exceptional offsets.

The [finite check](verify_marked_letter.py) tests the shifted projections, the randomization in §2, the likelihood identities in §3 and the simultaneous counting in §4 on small examples. The result concerns what estimates on observed counts would imply. None of the finite calculations gives (1).
