# A single tree controls both discrepancies

16 December 2026 · Proposed proof for review

Let \(\mathcal B_2\) consist of the singleton 2 and the complete binary tree obtained from it by taking both longest padded primitives at every stage. At height \(h\) it has \(2^h\) words, each of canonical probability \(p_h=1/(2\cdot3^h)\). Write \(D_2(X),P_2(X)\) for the [two normalized tests](word_parity.md) restricted to this tree. Then at the **same cutoff**
\[
 \boxed{\quad D_*(X)\le 3+(4+\sqrt3)D_2(X),\qquad
               P(X)\le 3+(4+\sqrt3)P_2(X).\quad}                    \tag{1}
\]
No hypothesis about the digit mean, recurrence, or the relative sizes of expansion lengths is needed.

Thus cancellation just on this tree suffices at any power or logarithmic rate for the normalized parity problem. In particular \(P_2(X)=X^{o(1)}\) would imply \(n^{1/2+o(1)}\) as an upper bound for the digit discrepancy and the optimal exponent for ordinary windows. Conversely \(D_*(X)=X^{o(1)}\) would give this parity bound. These estimates are open. The zero-height test itself concerns alternating counts at the twos.

## 1. The shift by one in the address

Use \(G(i)=S(i)-1\) for \(i\ge1\) and label a parity by \(b(i)=1+(i\bmod2)\), the color of the last site of the preceding run. For this note write \(Z_h(i)\) with these labels for \(i,G(i),\ldots,G^{h-1}(i)\), as in the [completion theorem](completion.md).

As \(i\) advances by one, the list advances by a permutation \(T_x\) with \(x=W[i]\). At height zero the permutations are the identity, and at higher levels
\[
        T_1(cz)=\bar c\, T_c z,\qquad
        T_2(cz)=\bar c\, T_{\bar c}T_c z,\qquad \bar c=3-c .       \tag{2}
\]
Indeed \(G(i+1)-G(i)=x\). The strip of sites from \(G(i)\) to just before \(G(i+1)\) contains \(c\), followed by \(\bar c\) only in the double case. Apply induction on the suffix of the list. Both permutations preserve the tree of prefixes. This is also the transformation of the [left margin](class_counts.md).

Use \(T\) for pushforward of arrays on labels. On arrays of signed counts, push a sign forward by following the permutation **one level farther**. A site of label \(z\) and sign \((-1)^{G^h(i)}\) splits according to the next label 1 or 2. The permutation on the extra level either preserves the two children or exchanges them, with the choice depending only on \(z\). Thus the signed pushforward is a signed permutation. In both versions sup norms are preserved.

## 2. Two identities at a common physical endpoint

Fix \(n\ge1,\ h\ge1\), and choose \(t\) least positive with \(G^h(t)\ge n\). Use the positive input indices \(1\le i<t\). For the three seed choices empty, 1 and 2, the physical starts of the corresponding bispecial words in \([0,n)\) are exactly \(G^h(i)\) for these indices with the required seed and label.

Separate the first label \(c\) from the remaining \(h-1\) labels. Let \(M^c\) denote the arrays of counts with that first label, and \(Y^c\) those with the additional requirement \(W[i]=2\). Thus the empty seed gives \(M^c\), seed 2 gives \(Y^c\) and seed 1 gives \(M^c-Y^c\). Write \(Y'\) for the seed 2 array at height \(h-1\), still using the physical cutoff \(n\). Use either ordinary counts throughout or signed counts throughout. Then
\[
 \begin{aligned}
   Y' &= M^2+T_1Y^1+e,\\
   M^1&= T_2(M^2-Y^2)+T_1T_2Y^2+f .                              \tag{3}
 \end{aligned}
\]
For both ordinary and signed counts
\[
                 \|e\|_1+\|f\|_1\le 1+1_{\{h=1\}}.                  \tag{4}
\]

For the first line take the strips in (2). Their union is \([1,G(t))\) since \(G(1)=1\). A 2 is either the first site of a strip of initial color 2, or the second of a strip of initial color 1 and length two. The latter advances the suffix by \(T_1\), including the action on the extra sign if required. In the height \(h-1\) count we need indices \(j\) with \(G^{h-1}(j)<n\). Among positive indices these differ from \([1,G(t))\) by at most its final site, since for \(t>1\) the last strip has at most two sites and \(G^h(t-1)<n\). At \(h=1\) also restore the initial 2 at zero. The two possible corrections have opposite directions for unsigned counts. If \(t=1\), the strips are empty and there is just the possible site zero.

For the second line advance each input with first label 2 using (2). The resulting list includes exactly the indices with first label 1 up to the exit of the interval, since the first input 1 has label 2. The exit contributes only if \(t\) is even. Meanwhile any final site omitted in the first line is \(G(t)-1=S(t)-2\) in a final double of index \(t-1\). This site is a 2 only if \(t\) is odd. Thus at most one of the two final corrections is present. Only \(h=1\) can add an initial correction. This proves (4). The [literal verification](verify_tree.py) tests both equations at every change of the underlying counts.

## 3. The constants

Put \(p=p_h\) and \(r=\sqrt{1+np}\). The empty-seed cells have expected count \(2np\), those of seed 2 have expected count \(np\), and the previous-height cells of seed 2 have expected count \(3np\). These constants satisfy both unsigned equations (3) without errors. For signed counts compare to zero.

Let \(A\) be \(D_2(X)\) or \(P_2(X)\). For \(n\le X\) the errors of \(Y^c,Y'\) are at most \(Ar,\sqrt3 Ar\), respectively. Hence the successive errors of \(M^2,M^1\) are bounded by
\[
         (1+\sqrt3)Ar+2,\qquad (3+\sqrt3)Ar+2.
\]
For seed 1 add \(Ar\). The empty-seed normalizer is at least \(r\). This proves the estimate for bispecial words of positive height. The singleton 1 follows by subtracting the singleton 2 from the total count or the alternating sum of the whole interval. Passing to all factors costs at most one by [completion](completion.md), proving (1).

The proof works for fixed heights alone. Thus \(L_v(n)=o(n)\) for every \(v\in\mathcal B_2\) is equivalent to canonical frequencies for all ordinary words. To see sufficiency use (3) in its signed form and then [the parity transfer](word_parity.md). Necessity uses the two padded children of each test word.
