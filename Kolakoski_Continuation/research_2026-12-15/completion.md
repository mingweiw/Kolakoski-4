# An exact reduction to bispecial words

16 December 2026 · Proposed proof for review

All extensions here are in the full smooth language. A bispecial word admits both letters separately on its left and both letters separately on its right. This definition allows a bispecial word to be absent from \(W\). Use the notation for counts and signed counts in [parity of ordinary factors](word_parity.md).

## Completion without a change of probability

Every nonempty smooth \(v\) occurs inside a unique bispecial word \(B=xvy\) with \(p_B=p_v\). The position of \(v\) inside \(B\) is unique as well. All occurrences of \(v\) must carry these same flanks whenever they fit.

To see existence use the one-letter words and the empty word as seeds. The two longest padded primitives of a word \(u\) start and end with a singleton and integrate the letters of \(u\) as the full interior runs. Those of the empty word are \(12,21\). In a smooth word of length at least two, a double at either end forces its next extension on that side. With a singleton at the end the two extensions append, respectively, 1 and 2 at the corresponding end of the derivative. The other end obeys the same rule. This proves that the bispecial words of length at least two are exactly the longest padded primitives of bispecial words, and that their probability is divided by three at each step.

Inductively complete \(Dv\). Integrate its completion with the color chosen to reproduce \(v\), using a site of the adjacent run for each trimmed singleton of \(v\). This is possible also at the two edges by the padding. The resulting bispecial word contains \(v\) with equal probability. If \(Dv\) is empty the assertion follows directly from \(v=12\) or \(21\).

A word with the required equal probability gives a unique left context of each length up to \(|x|\) and a unique right context up to \(|y|\), by positivity and consistency of \(\rho\). Longer contexts cannot be unique since \(B\) branches at both ends. This fixes both lengths and every letter in the completion. In particular \(v\) occurs just once inside \(B\). If it began earlier in \(B\) its forced left context would determine the letter just before \(B\), since any left extension of \(B\) supplies that letter. This contradicts left branching. A later occurrence similarly contradicts right branching.

## Only one possible missing start

Let \(r=|x|\). Two starts of \(v\) at distance \(p\le r\) would put an earlier copy inside \(B\) at offset \(r-p\). Indeed any part of the forced left flank that fits before the second start must agree with \(x\). Thus at most one start lies in \([0,r)\), and all later starts are exactly the starts of \(B\) shifted by \(r\). Write \(t=(n-r)_+\). Then
\[
       C_v(n)=C_B(t)+e,\qquad L_v(n)=(-1)^r L_B(t)+e',
       \qquad 0\le e\le1,\quad |e'|=e.
\]
The cylinders for \(v\) at shifts \(0,\ldots,r\) are disjoint, so \((r+1)p_v\le1\). In particular restricting either normalized supremum from the parity note to bispecial words costs at most one, including the centering change in \(D_*\) since \(|e-(n-t)p_v|\le1\).

For \(P\) there is an exact formula. Retain the bispecial words and the right-special prefixes of \(W\). Their supremum equals the unrestricted one. With no initial occurrence this follows by shifting back \(r\) places. If \(v\) first occurs at \(j<r\) and \(n>j\), take \(u=B[r-j:]\). The prefix \(W[:|u|]\) equals \(u\) by the forced flanks and \(u\) is right-special as a suffix of \(B\). Since all its occurrences correspond to those of \(v\) at offsets at least \(j\), \(|L_u(n-j)|=|L_v(n)|\) and \(p_u=p_v\). The smaller cutoff can only increase the ratio. A separate [rule for extremal counts](class_counts.md) gives an exact formula for \(D_*\).

## Enumeration using run boundaries

The right-special nonempty prefixes of \(W\) have lengths
\[
  a_0=1,\qquad a_{h+1}=S(a_h)+1.
\]
In fact every such longer prefix begins with the initial 22, ends in one site of a new run, and its derivative is a shorter right-special prefix. Conversely integrating that shorter prefix from the beginning and adding the next site produces a new one. Its probability is \(1/(2\cdot3^h)\) at level \(h\). Its starts arise by applying \(S(i)\) successively \(h\) times to the sites of 2, retaining even input sites at each step. Start zero is always present.

For the longest primitive of an occurrence at \(i\) of a bispecial word, use
\[
                    G(i)=S(i)-1 \qquad(i\ge1).
\]
Exactly one of the two primitives occurs at \(G(i)\), selected by the parity of \(i\). Every start of a primitive is obtained this way, including the case of an empty seed. A word at height \(h\ge1\) therefore corresponds to a seed \(\emptyset,1,2\) and the code
\[
             Z_h(i)=(i,G(i),\ldots,G^{h-1}(i))\pmod2.
\]
Its starts are \(G^h(i)\) over positive \(i\) with that code and the chosen seed at \(i\). The sign to add is the next parity bit, in the form \((-1)^{G^h(i)}\).

This gives a linear number of visits for a search through \(X\). Process roots \(1\le i<X\) in order. At each successive height until \(G^h(i)\ge X\), update the signed counters for its code and both seed choices. For a given code the sites are received in increasing order. The signed numerator can only change at a start and the denominator is increasing, so test at the start plus one. Apply the same rule to prefixes. The fixed root \(G(1)=1\) needs to be included only through the last height reached by \(i=2\). Higher levels contribute at most one to the ratio. The supremum is at least one by arbitrarily long prefixes at \(n=1\). For \(i\ge2\), \(G(i)>i\), and for \(i\ge12\), \(G(i)\ge5i/4\) by the triple bound. The total number of positive-root visits below \(X\) is \(O(X)\), by summing the geometric tail after the first few heights. With dictionary counters this counts operations on words of \(O(\log X)\) bits.

No array of long raw factors or conjecture on the recurrence of \(W\) is needed. The time assertion concerns the number of visits. A dictionary implementation must also account for its own lookup costs.
