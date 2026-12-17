# Seven prefixes per address and four addresses per prefix

17 December 2026 · Proposed proof for review

Let \(V_j\) be the shortest ordinary prefix at the mark whose trimmed derivative height is \(j\). Let \(U_n=(k,o)\) give the enclosing depth-\(n\) tile, by its key and the offset in it. A key consists of the seed and the \(n\) entering colors, starting at the top. Use \(n\ge0\).

**Theorem 1.** Over all marked bilateral smooth rows, at most **seven** different \(V_{n+1}\) occur for any one \(U_n\), and at most **four** different \(U_n\) occur for any one \(V_{n+1}\). Both bounds are best possible even in \(W=221121\ldots\), already at \(n=5\).

In particular for any sampling law, including an empirical distribution on a finite list of sites, the Rényi entropies of every order \(0\le p\le\infty\) satisfy
\[
       -\log4\le H_p(V_{n+1})-H_p(U_n)\le\log7 .                     \tag{1}
\]
For a stationary law the **entire distribution** of \(U_n\) can be recovered from that of \(V_{n+1}\). In particular
\[
                  0\le H_\infty(V_{n+1})-H_\infty(U_n)\le\log2 .    \tag{2}
\]
See [the variational formula](height_variation.md) for an application to pressure. We give an exact change of sampling rule below.

## 1. Two cut conventions

Consider the \(n\) successive integrations from the top to the row being read. Write \(S(i)\) for the left endpoint of the run of the digit at index \(i\) of the current row, so \(S(i+1)-S(i)\) is the value of that digit. Also put
\[
                   P(i)=S(i)-1,\qquad Q(i)=S(i-1)+2.
\]
Superscripts denote successive applications, using the correct map at each level. If \(x\) is our starting position, let \(r,p\) be the unique indices satisfying
\[
      S^n(r)\le x<S^n(r+1),\qquad P^n(p)\le x<P^n(p+1).
\]
Write \(k_i\) for the ordinary key at top index \(i\), using the colors of the runs beginning at the successive ordinary cuts. Let \(a,b\) be the digits at \(p,p+1\), and define
\[
    L(k_i)=S^n(i+1)-S^n(i),\quad
    \widetilde L(k_i)=P^n(i+1)-P^n(i),\quad
    U_n^-=(k_p,x-P^n(p)).
\]

The shifted length is indeed a function of the key. The word between \(P^j(i)\) and \(S^j(i)\) starts empty. To update it, integrate its letters with the final cut color specified by the key, then prepend one letter of the opposite color to the initial run at the left cut. The starting color follows by alternating backwards through the known number of letters. This determines \(S^n(i)-P^n(i)\) from just the colors. At \(i+1\) the colors are obtained from those at \(i\) by the parities of the successive literal tile lengths starting at \(i\). Thus we know both corrections and the ordinary width. This is the [one-site change of cut](shifted_clocks.md#4-exact-invariance-under-one-site-changes-of-cut) in a row with arbitrary initial orientation.

**Theorem 2.** The observed word \(V_{n+1}\) and the pair \((U_n^-,b)\) determine each other. Its interval is
\[
                              [x,Q^n(p+2)).                         \tag{3}
\]

Indeed from the left the first retained run index \(f(x)\) of a ray satisfies \(f(x)\ge i\) exactly when \(x\ge S(i)-1\). A site immediately before the run is dropped if exposed alone. From the right the last retained index is at least \(i-1\) exactly when the exclusive right endpoint is at least \(S(i-1)+2\). This requires a full double or a singleton with one subsequent letter. These are the [endpoint tests](suffix_repeats.md#1-where-a-trimmed-derivative-starts) on a nonempty retained interval. For one step, retaining a prescribed nonempty consecutive list is equivalent to satisfying both outer tests. Iterate them to retain two letters after \(n\) steps. The first is at \(p\), and reaching \(p+1\) first occurs at the right endpoint in (3). Each intermediate retained interval then contains at least two letters. This is just the first time that height \(n+1\) is reached. The \(n\)-th derivative is exactly \(ab\), by strict increase of the right thresholds.

To recover the key from the word, differentiate \(n\) times, remembering the color of the first retained run and whether a left singleton was dropped. Bring a cut starting at the beginning of \(ab\) back down. At a step with retained word \(w\) and current gap \(d\) from its beginning, the entering color is the recorded color flipped if \(d\) is odd. The next gap is the sum of the first \(d\) digits of \(w\) plus the left singleton flag. The result is \(S^n(p)-x\). The correction found above gives \(x-P^n(p)\).

Conversely begin with \(ab\). At each step integrate the current interval with the specified entering color at the tracked ordinary cut. Prepend the one guaranteed opposite letter at the left end and append the one opposite letter at the right end exactly when the last parent digit is 1. This implements \(P\) at the left, \(Q\) at the right. The result is the common interval \([P^n(p),Q^n(p+2))\), from which the specified offset deletes the initial part. This proves Theorem 2.

## 2. The bounded numbers of choices

Every three consecutive digits sum to at least four. Thus \(P^n(i)\ge S^n(i-3)\), since the gap of at least three survives each integration and subtraction of one. Also \(P^n(i)\le S^n(i)\). Hence
\[
                             p-3\le r\le p .
\]
Given \(U_n\), add the four letters after the seed at \(r\). The five-letter word and the colors specify all its ordinary cuts and keys relative to \(S^n(r)\). They also specify all the shifted cuts there by the corrections above. We can locate \(p\), read \(b\) and obtain (3). Conversely given \(V_{n+1}\), add the three letters immediately before \(ab\). The combined word and the colors at \(p\) give all the cuts and keys by transport to the left. For each integration use the parity of the already known left part to transport the color. Locate \(r\) using the recovered gap \(S^n(p)-x\).

A smooth word of length five has no triple and cannot alternate throughout, since the trimmed derivative of an alternating five is \(111\). Among the remaining fourteen possibilities, seven have each given first digit. Three have each of the suffixes \(11,22\) and four have each of \(12,21\). This proves both bounds. The proof includes the initial positions in \(W\) or \(K=1W\). For any finite height, extend the top row to the left in the full smooth space and integrate with the prescribed colors, keeping cut zero. The right part and all its ordinary tile boundaries are unchanged.

Here are witnesses at **zero-based** starts in \(W\). Encode digit \(d\) by \(d-1\) and store the seed in the low bit followed by the five colors in increasing bit order.

* Positions \(426,508,1000,1367,1822,4904,6183\) all have address \((59,13)\) and seven distinct \(V_6\).
* Positions \(22,893,2176,3251\) all give \(V_6={\tt 212211211212212211212212112112212211}\), with addresses \((46,0),(49,7),(11,4),(12,5)\) respectively.

The [integer verifier](verify_stopping.py) reads those eleven prefixes directly, differentiates all shorter lengths and finds the addresses by ordinary run boundaries. Its extended checks also enumerate 39,364 shortest prefixes through height 9 and compare both cut conventions at 78,579 marked sites on finite circular hierarchies.

## 3. Probabilities

For (1) refine each partition to the joint one. Splitting cells into at most \(m\) parts increases Rényi entropy by between zero and \(\log m\), by the power-mean inequality or the Shannon chain rule. Moreover for any probability \(\xi\),
\[
 \Pr_\xi\!\left\{\left|\log\xi(V_{n+1})-\log\xi(U_n)\right|>u\right\}
                         \le 11e^{-u}.
\]
For example, for each address, at most seven word probabilities can be smaller than its probability by the indicated factor and intersect it. Sum the intersection probabilities, then do the reverse comparison. Thus for one probability on hierarchies the two information values differ by \(O(\log(n+2))\) almost surely simultaneously over all \(n\).

Suppose now \(\xi\) is horizontally stationary. Let \(q_{k,b}\) be the probability of the key and its next top letter at a typical ordinary \(n\)-cut. Write \(q_k=\sum_b q_{k,b}\), \(G=\sum_k q_k L(k)\). By counting ordinary sites the cut intensity is \(1/G\). For each fixed key the shift from its ordinary cut to its shifted cut is deterministic, so these intensities are unchanged for each key and next letter. Consequently
\[
   \xi(U_n=(k,o))=\frac{q_k}{G},\qquad
   \xi\{U_n^-=(k,s),\,b\}=\frac{q_{k,b}}{G}
\]
for *every* \(0\le o<L(k)\), \(0\le s<\widetilde L(k)\). In particular
\[
 \frac1G=\sum_{v:\,s(v)=0}\xi[v]
        =E_\xi\frac1{\widetilde L(k(V_{n+1}))}.
\]
The first sum is over the stopping words of height \(n+1\) with shifted offset zero. Reading those masses alone and summing over \(b\) gives the entire ordinary address distribution, repeated once for each ordinary offset. The largest cell of \(U_n^-\) has the same mass as the largest cell of \(U_n\), and adding \(b\) divides each cell into at most two, proving (2). No assertion of equal Shannon entropies is needed.
