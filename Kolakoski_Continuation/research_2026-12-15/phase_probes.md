# How many entering lists determine the two sums?

16 December 2026 · Proposed proof for review

Let \(p,q\) be positive integers of opposite parity. A black box takes a list of \(h\) entering colors and returns the list of **exiting** colors after the same unknown input word has passed through the \(h\) run decoders. There is no restriction on the length or smoothness of the input. We ask about the sum \(A\) of its digits and the alternating sum \(B\), with initial plus sign.

**Theorem.** At height \(h=2r,\ r\ge1\), the minimum worst-case number of queries for finding the indicated residues modulo \(2^r\) is
\[
      \boxed{\begin{array}{ll}
        A\text{ alone or }B\text{ alone} & 2^{r-1},\\
        A\text{ and }B & 3\cdot 2^{r-2}-1\quad (r\ge2).
        \end{array}}
\]
One query recovers both at \(r=1\). The lower bounds hold even with adaptive queries of arbitrary finite depths. The upper bounds use prescribed sets at height \(2r\). More generally, for precisions \(u,v\ge2\) bits in either order, with \(u\ge v\), the cost is \(2^{u-1}+2^{v-2}-1\). The lower precision costs nothing extra if it is only one bit.

The [last-level code](phase_code.md) gives the different cost of identifying the whole permutation. The [sampling theorem](phase_erasure.md) treats random sets of probes. The [motion calculation](phase_motion.md) gives a geometric explanation for the cost of just one sum.

| Height | Either sum | Both sums | Entire permutation |
|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 |
| 4 | 2 | 2 | 2 |
| 6 | 4 | 5 | 6 |
| 8 | 8 | 11 | 22 |
| 10 | 16 | 23 | 86 |
| 20 | 512 | 767 | 87,382 |

## 1. A direct upper bound

Use the [group coordinates and section rule](phase_group.md), in text order. Write \(s=p+q,\ d=p-q\). Both are odd. Let \(e\) record the flip at the root, and let subscripts denote sections at the corresponding **input** prefixes. The flip \(e_w\) can be read by comparing the next input and output bit of any tested list extending \(w\). We have
\[
 \begin{aligned}
  A&\equiv B\equiv e_0=e_1\pmod2,\\
  sA&=A_0+A_1,\qquad dB=A_0-A_1=sA-2A_1,\\
  s^2 A&=2(A_{00}+A_{10})-sd\,e_0,\\
  sd B&=2(A_{00}-A_{11})-sd\,e_0 .
 \end{aligned}                                                     \tag{1}
\]
The last line follows by subtracting \(2A_{11}=sA_1-dB_1\) from \(2A_{00}=sA_0+dB_0\) and using \(B_0+B_1=s e_0\). Division by odd integers is unambiguous at any binary precision.

To read \(A\) to \(u\) bits, branch on the bits \(1,3,\ldots,2u-3\) numbered from one. Set the other input bits to zero. The first line of (1) is the base case and the third line is the induction, reading two grandchildren to \(u-1\) bits. To read \(B\) instead at \(u\ge2\), keep the same rule except that bit 2 equals bit 1, by the last line. For either choice the all-zero list occurs.

Given one sum to \(u\) bits we can recover the other to \(v\le u\) bits by reading \(A_0\) to \(v-1\) bits since \(2A_0=sA+dB\). For \(v\ge2\) this needs \(2^{v-2}\) lists beginning with zero, varying bits \(2,4,\ldots,2v-4\). Exactly one is already available. This gives all the upper bounds.

For example, at height six use lists with first three bits \(000,001,100,101\), followed by zeros, for \(A\bmod8\). Add \(010\) followed by zeros for both sums. Testing the alternative four with prefixes \(000,001,110,111\) recovers \(B\bmod8\).

## 2. Which errors are consistent with given probes?

In the closed group consider the pointwise stabilizer of the tested lists. Its image in the coordinates
\[
                          (X,Y)=(sA,dB)
\]
will be denoted \(L\). We use the subgroup with zero root flip, a requirement automatic for any nonempty set of lists of positive length. With no tests either flip is available independently of the pair. The pair set is then all 2-adic pairs congruent modulo 2, by the [coordinate theorem](phase_group.md#3-how-much-rotation-is-invisible-at-finite-depth).

These pairs describe the exact ambiguity. If \(g,g'\) give identical answers then \(g'g^{-1}\) fixes the lists. The two sums of this element are the differences of the sums since \(e(g')=e(g)\). Conversely a stabilizer element can be put before \(g\). For an adaptive lower bound follow the transcript of the identity. Every competing action at the finitely many depths and precisions used there can be realized by a **finite positive word**. Indeed take the image at a depth covering all queries and at least twice the requested precision. In the generated finite group inverse generators are positive powers. A nonempty identity word can be used as well.

The possible lattices \(L\) are of two forms, using divisibility in \(\mathbb Z_2\).
\[
 \begin{aligned}
 R(i,j)&=\{2^i\mid X,\ 2^j\mid Y\},\\
 D(i,j,\epsilon)&=\{2^i\mid X,Y,\ X\equiv\epsilon Y\bmod 2^j\},
         \qquad i<j,\quad\epsilon\in\{1,-1\}.
 \end{aligned}                                                     \tag{2}
\]
For \(j=i+1\) the signs give the same lattice. The initial state is \(D(0,1,+)\), obtained also at depth one even with tests. The rectangles that occur are \(R(1,1)\) and ones with \(i,j\ge2\). All noninitial diagonal states have \(i\ge1\).

Here is the entire recursion. Split the tested lists by their first bit. For a nonempty set at height at least two, both section flips are zero since they agree and at least one is tested. Let the two child lattices be \(L_0,L_1\). Then
\[
    L=\{(x+y,x-y):(x,t)\in L_0,\ (y,-t)\in L_1
                                  \text{ for some }t\}.            \tag{3}
\]
Indeed the two section alternating sums must be opposite, which is the only condition besides equal flips by the exact section theorem. The actual child coordinates are scaled by \(s,d\), but using \(x=sA_0,y=sA_1,t=dB_0\) scales **both** parent coordinates by \(s\). Multiplying a lattice by a common odd unit leaves it unchanged. For an entirely empty probe set retain the initial state instead of using (3).

If \(x,y\) range independently through multiples of \(2^a,2^b\), (3) gives a \(D\) with indices \(\min(a,b),\max(a,b)+1\). This follows by solving \(2x=X+Y,\ 2y=X-Y\). We list the cases.

* For two rectangles the independent exponents are their first indices.
* With \(R(i,j)\) and \(D(b,c,\epsilon)\), the independent exponents are \(i\) and \(\min(c,\max(b,j))\). Indeed \(t\) runs through the multiples of \(2^{\max(b,j)}\).
* For two diagonals with indices \((b,c),(a,f)\), reorder so \(b\le a\). If \(c\le a\), the exponents are independently \(c,a\). If \(c>a\), put \(m=\min(c,f)\). The pair \(x,y\) consists of multiples of \(2^a\) congruent up to a prescribed sign modulo \(2^m\). This condition suffices by the two congruences on \(t\), since their moduli are nested. We obtain \(R(a+1,m)\) or its transpose.

In the last case \(a=0\) forces the two initial states and gives \(R(1,1)\). These rules prove the claimed classification by induction. Signs affect which coordinate has the larger precision in a rectangle.

## 3. A cost that cannot increase under merging

Assign the following costs.
\[
 \begin{array}{c|c}
  D(0,1,+)&0\\
  R(1,1)&1\\
  R(i,j),\ i,j\ge2&2^{\max(i,j)-1}+2^{\min(i,j)-2}-1\\
  D(b,c,\epsilon),\ b\ge1&2^{c-2}+2^{b-1}-1
 \end{array}                                                       \tag{4}
\]
We claim that the cost is at most the number of tested lists. The state \(R(1,1)\) requires at least one actual test. For the other noninitial states it suffices to show the cost at a merge is at most the sum of the two costs.

When the two ranges are independent the parent cost is \(2^{a-1}+2^{b-1}-1\) for the two exponents \(a,b\ge1\). Two rectangles pay this since each pays at least \(2^{i-1}\) for first exponent \(i\). For a rectangle \(R(i,j)\) and a noninitial diagonal \(D(b,c,\epsilon)\) let \(w=\min(c,\max(b,j))\). If \(w=b\), the diagonal pays at least \(2^{b-1}\). Otherwise \(j,c\ge w\), and \(w\ge2\). The rectangle pays at least \(2^{i-1}+2^{j-2}-1\) and the diagonal pays at least \(2^{c-2}\). With the initial diagonal the second exponent is one, already covered by the rectangle's bound. For two diagonals with \(c\le a\) the one with larger first index pays at least \(2^a-1\), sufficient for both exponents \(c,a\).

Finally the rectangle from \(c>a\ge1\) costs \(2^{m-1}+2^{a-1}-1\). Both child diagonals pay at least \(2^{m-2}\) and the one with first index \(a\) pays at least \(2^{a-1}-1\) in addition. This proves the claim.

To know \(A\) to \(u\) bits requires first index at least \(u\) for either type in (2). For \(B\) it is the second index in a rectangle and the first in a diagonal. Such a lattice costs at least \(2^{u-1}\). For the joint requirement \(u\ge v\ge2\), a rectangle costs at least \(2^{u-1}+2^{v-2}-1\) and a diagonal costs at least \(2^u-1\). Together with §1 this proves the theorem.

For the finite checks see [verify_probes.py](verify_probes.py). They use the literal input permutations at small depths. The independent random sampling calculation uses (3) with no floating point arithmetic.
