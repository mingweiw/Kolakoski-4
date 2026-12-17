# Exact extremal counts inside one bispecial class

16 December 2026 · Proposed proof for review

Use the [completion theorem](completion.md). For each nonempty bispecial \(B\) set
\[
 R=R(B)=\max\{r:p_{B[r:]}=p_B\},\qquad Q=B[R:].
\]
The suffixes \(B[r:]\) with \(0\le r\le R\) represent every possible start set in the class, since extending a word to the right within its completion costs no occurrences. A start of \(B[r:]\) at \(j\ge0\) is equivalent to a start of \(Q\) at \(j+R-r\), by the forced left flank of \(Q\). Consecutive starts of \(Q\) are separated by more than \(R\), by uniqueness in the completion.

Hence all the class counts at any fixed \(n\) differ by at most one. The maximizing and minimizing suffixes can be chosen **once for all cutoffs**.

* If \(Q\) has no start in \([0,R)\), use \(B\) for the maximum and \(Q\) for the minimum.
* If \(Q\) has a start at \(\zeta<R\), let \(a=R-\zeta\). The prefix \(B[a:]\) of \(W\) maximizes the count and \(B[a-1:]\) minimizes it.

In fact with \(x=R-r\), the count is
\[
 C_Q(n)+\#(Q\text{ starts in }[n,n+x))-\#(Q\text{ starts in }[0,x)).
\]
The first correction is nondecreasing and is zero or one. The second is either identically zero or jumps from zero to one at \(x=\zeta+1\). In the latter case values up to \(\zeta\) are nondecreasing and at least \(C_Q(n)\), and the remaining values are nondecreasing and at most \(C_Q(n)\). Both corrections together change the value by at most one across any two choices of \(x\).

## Computing the two suffixes

If \(B'\) is a longest padded primitive of nonempty \(B\), then
\[
 R(B')=1+\sum_{i<R(B)} B[i]-1_{\{B[R(B)]=1\}} .
\]
The shortest suffix of \(B'\) with unchanged probability must have a derivative which is a suffix of \(B\) with probability \(p_B\). Make this derivative \(Q\). Start at its first full run if the run is double, and one site earlier if it has length one. Moving farther right would delete that run. For a one-letter seed and the primitives \(12,21\), use \(R=0\).

The exception with \(a>0\) occurs precisely for the completions of the right-special prefixes of length greater than one. Starting from seed 2 and offset zero, integrate the current prefix from color 2 and include the next site. This selects the primitive whose initial padding letter is \(1+(a\bmod2)\), with new offset
\[
                         a'=1+\sum_{i<a} B[i].
\]
Since the prefix always starts with 2, this recurrence and induction give \(a=R\), so \(\zeta=0\) in every exceptional class of \(W\).

## Searching for the normalized count error

Use one as the initial supremum for [\(D_*(X)\)](word_parity.md), approached by arbitrarily long prefixes with \(n=1\). With \(d=1/p_v\) and count \(c\), the squared score is
\[
                            (cd-n)^2/(d(d+n)).
\]
For excess, test just after each start of the maximizing representatives, among the bispecial words and the right-special prefixes. For deficit, when \(d\ge X\) the score is less than one. For every remaining class shift each bispecial start to the right by \(R\) in the first case or \(a-1\) in the second. There is no extra initial start for either of these two minimizing suffixes. Test just before each shifted start, and at \(X\), including classes with no visits. These tests suffice because \((c-y)/\sqrt{1+y}\) decreases with \(y\ge0\).

The total lengths of the bispecial words through \(3^h\le X\) are \(O(X)\). At a fixed level and seed type use both singleton colors together, or use the empty seed. If there are \(m\) words of total length \(L\), their children have total length \(3L+4m\), by complement symmetry. Therefore tabulating the shifts by explicit expansion still fits the linear visit bound for parity. Beyond these levels only excess needs testing. All these reductions apply whether or not every smooth factor occurs in \(W\).

## A short table for all margins

In fact all shifts to depth \(h\) can be tabulated in \(O(2^h)\) operations. For \(B\ne\emptyset\) let \(J(B)=B[:R+1]\). To lift to the padded child with initial digit \(b\), first place \(b\), integrate \(J(B)\) starting with \(3-b\), and drop the last site. This yields \(J(B')\) by the recursion above. Read each input digit \(x\) with a current color \(b\). Emit \(b\), followed by \(3-b\) only when \(x=2\). Flip the current color after the digit. The transferred site between successive runs makes this exactly the required operation.

Cascade these machines in order of the padding choices. At each depth record the emitted length and final vector of colors for each initial vector and each input 1 or 2. Given the preceding depth, the top color emits one or two digits and the remaining machines can process them in one or two table lookups. For a singleton seed the length from one input is \(R+1\). For an empty seed use its first padding digit as the one input at depth one less since \(J(12)=1,\ J(21)=2\).

## Initial 1 in the classical sequence

For \(K=1W\), a bispecial word has the sites for \(W\) shifted by one, with an additional initial occurrence just for \(1,12,1221\). Indeed the right-special prefixes of \(K\) are \(1\) and \(1A_h\), where \(A_h\) are the nonempty right-special prefixes of \(W\) in increasing length. Trimming both ends proves the list, including \(1A_0=12\). For \(h\ge1\), all occurrences of \(A_h\) in \(W\) begin with 22. The preceding digit in \(K\) is always 1, even at the initial site, so \(1A_h\) in \(K\) has precisely the starts of \(A_h\) in \(W\) and the same probability. Its completion offset is \(R-1\), which is zero at \(h=1\) and positive thereafter. To see this last inequality, the first two offsets for \(A_h\) are 1 and 2 and the recurrence is strictly increasing.

Thus for \(K\) an exceptional class of height at least two uses shift \(R-2\) for its minimizing suffix. All other classes use \(R\). For \(W\) the exceptional classes use \(R-1\) and all others \(R\). These rules include the correction to the initial count when shifting starts in the three classes with a bispecial prefix of \(K\).
