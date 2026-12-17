# Reflection and the half-turn on an odd circle

17 December 2026 · Proposed proof

At any height \(3\le h\le 2j\) in the [odd circle](odd_circles.md), the keys occur in groups of four of equal multiplicity, **apart from twelve exceptional keys in six pairs**. Exactly two of the exceptional pairs have odd counts. Their identities at all heights depend on just one bit from the preceding circle. The conclusion applies even at heights where nearly all counts are zero.

This helps to interpret the [two sets of missing words](circle_gaps.md). At height 28 of round 23 the eight absent keys form two whole groups of four.

## 1. Two involutions

Number letters from zero. Let \(T=T_{j,h}\) be the number of sites in the row \(h\) levels above \(w_j\) before periodic repetition. At height \(2j\) it is \(2^j\). Step down by expanding each letter to its run starting in color 1 at site zero of each row. At position \(p\) record
\[
         k=a-1+\sum_{i=1}^h(c_i-1)2^i ,
\]
where \(a\) is the seed and \(c_i\) is the entering color of the \(i\)-th expansion of its tile. Write \(C(k)\) for the number of occurrences, and \(g_a\) for transport of all \(h\) colors across the seed. In these formulas \(\bar c\) interchanges 1 and 2 in each coordinate, and \(\oplus\) adds bitwise modulo two.

**For \(2\le h\le 2j\)** define
\[
         R(a,c)=(a,\overline{g_a(c)}),\qquad
         Fk=k\oplus(3\cdot2^{h-1}).
\]
The first transformation reverses every expanded tile. The first color of a reversed list of complete runs is the last color used, the opposite of the outgoing color. This proves the formula inductively, and proves \(R^2=1\). Flips of the last two colors commute with \(g_a\). In fact the lengths whose parities toggle these colors are independent of both entering values. So \(F,R\) commute.

On the sites of the upper row these operations have particularly simple realizations,
\[
           R:p\longmapsto-p,\qquad
           F:p\longmapsto p+T/2\pmod T.                      \tag{1}
\]
For reflection start on the constant top row. Each row starts with a 1 and is symmetric under \(p\mapsto-p\). Indeed at a descent the input has even length, reflected runs have the same color, and run zero has one site fixed at zero. This argument transports the whole interval descending from an upper site to the reflected interval with reversed orientation. Thus the entering record changes by \(R\).

At height \(2j\) a half-turn advances by \(2^{j-1}\) ones. The low \(2j-2\) colors return, since they produce one full \(w_{j-1}\). The next two colors toggle, since the length and digit sum of \(w_{j-1}\) are odd. This gives \(F\) at the seam and hence everywhere by commutation. From height \(h\ge3\) descend once. Paired sites have the same seed and the same first color, and hence identical runs. The half sections have equal expanded length. Corresponding children again differ in the last two colors, also for the second site of a double by commutation. This proves (1) at all stated heights.

## 2. The exceptional pairs

Write \(\ell_i\) for the successive tile lengths from this seed, \(\ell_0=1\). Reversal fixes a key if and only if \(\ell_0,\ldots,\ell_{h-1}\) are all odd. As long as these lengths stay odd the tile is a singleton, because its only possible lengths at the next step are 1 and 2. This requires the seed and first \(h-2\) colors all equal to 1. The four possibilities form two \(F\)-pairs with representatives \(0,2^{h-1}\).

For \(h\ge3\), \(FR\) fixes a key if and only if \(\ell_0,\ldots,\ell_{h-3}\) are odd and the next two are even. The first departure from length one produces \(22\), of digit sum four. All choices of the remaining three colors work. This gives eight keys, with representatives
\[
               (1,3,5,7)\cdot 2^{h-3}.
\]
The coefficient is applied separately to each entry. For \(h=2\) there are no \(FR\)-fixed keys since \(\ell_0=1\). No key is fixed by \(F\). Every other orbit has size four, proving the multiplicity assertion.

For \(R\)-fixed keys only the sites \(0,T/2\) can contribute odd multiplicity. Their keys are 0 and \(F0\). All other sites with the same key pair off. Hence the two representative counts have parities \((1,0)\), even for \(h=2\).

For \(h\ge3\) one has \(4\mid T\). This follows from \(T_{j,2r}=2^r n_{j-r}\) and \(T_{j,2r-1}=2^r a_{j-r}\), where \(n_i,a_i\) are the length and digit sum of \(w_i\). The fixed sites of \(FR\) are \(T/4,3T/4\). Their keys are exchanged by \(F\). The representative parities in the displayed order are
\[
       (0,1-\epsilon_j,0,\epsilon_j),\qquad
       \epsilon_j=\left(\frac{a_{j-1}-n_{j-1}}{2}-1\right)\bmod 2.     \tag{2}
\]

To prove (2), start at height \(2j\) after \(2^{j-2}\) copies of 1. The first \(2j-4\) colors have returned and the next two are 2, by the same argument used for the half-turn. Write \(u=w_{j-2}\), \(z=I_1(u)\), \(P=I_1(z)\). The last two bits of this quarter record are \(|P|\) and \(A(P)\) modulo two. Here \(A\) is digit sum. Their xor is \(\#_2(P)\bmod 2\). The representative with highest bit zero therefore has coefficient \(3+4(\#_2(P)\bmod 2)\).

By the [palindrome property](orbit_palindromes.md), \(u\) is a 1 and an even palindrome. Thus \(z\) is a 1 followed by an even word whose reversal is its complement, since the paired run indices have opposite parities. Also \(w_{j-1}=P\,I_2(\bar z)\). The number of twos in \(P\) is the sum of the digits of \(z\) at odd sites. The number in \(I_2(\bar z)\) is the sum of the digits of \(\bar z\) at even sites. The site zero adds two and all other terms pair by reversal. Consequently
\[
         a_{j-1}-n_{j-1}=2+2\#_2(P).
\]
Finally at every height \(h\ge4\) this pair has seed 1. Its two singleton children are again fixed sites of \(FR\) by (1), and their keys are the parent keys shifted right by one bit. This propagates (2) down to height three.

## 3. Consequences

* At heights \(h\ge3\) complete coverage requires \(T\ge2^{h+1}+8\). Each of the eight exceptional keys of even multiplicity must occur at least twice. At \(h=2\) the correction is two.
* For \(h\ge2\), put \(t=n_j/(2\cdot3^h)\). The [largest relative error](tree_windows.md) through height \(h\) is at least \((1-\operatorname{dist}(t,\mathbb Z))/t\). A count of each parity has to be represented, and the farther of the two parity lattices is at precisely this distance before division by \(t\).
* If the twelve exceptional keys are present, every missing key is in a four-element orbit. A single absent key then forces three more, and at least one absent word for each. Equality of the four key counts does not require equality of their shortest word lengths.

The [check](verify_axes.py) reads actual cyclic runs through round eight, tests both maps on 349,456 keys, checks the parity formula and tests the resulting restrictions on the larger census. The [reverse traversal](tree_missing.cpp) also reports all six representative counts at its larger heights. The arguments use the deterministic circle and its chosen seam. They do not transfer these multiplicities to the initial segment of \(K\).
