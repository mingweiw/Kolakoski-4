# Identification of a decoder permutation and the code of its last bit

16 December 2026 · Proposed proof for review

Use the [entering-list experiment](phase_probes.md) for any pair of positive digits of opposite parity. In the group at height \(h\), write \(b_h\) for its base-two log order and \(k_h=b_h-b_{h-1}\), taking \(b_0=0\). Thus \(b_h=\lceil(2^h+3h)/6\rceil\) for \(h\ge1\) by the [group theorem](phase_group.md).

**Theorem.** The minimum number of entering lists at height \(h\) whose images determine the entire permutation is exactly \(k_h\). This is the base size of the finite permutation group. The minimum number of lists moved by any nonidentity is \(2,4,8,8\) at heights one through four, then **16 at every greater height**.

We give a binary linear code of dimension \(k_h\) describing the ambiguity left by the preceding height. A set of lists determines the entire permutation if and only if it determines this codeword. In particular a set of \(k_h\) such lists can be chosen without knowing any answers.

## 1. The new binary coordinate

Write \(S_j\) for the pointwise stabilizer at depth \(j\) in the closed group. An element of \(S_{h-1}/S_h\) can only toggle the final bit. Its effect is a binary function on lists of length \(h-1\). Products add the functions over \(\mathbb F_2\), so they form a linear code \(C_h\) with dimension \(k_h\). We retain repetitions in its coordinates for now.

For such an element define a bit \(z_h\) by the following formulas with reduction modulo two.
\[
 z_1=e,\qquad z_{2r}=A/2^{r-1},\qquad
 z_{2r+1}=(A-B)/2^r\quad(r\ge1).
\]
They are well defined and onto by the [stabilizer images](phase_group.md#3-how-much-rotation-is-invisible-at-finite-depth). At even height the two sums give the same new bit relative to \(S_{2r-1}\). At odd height it is an agreement condition that was previously unavailable.

At height one both bits are possible. At height two the code consists of the two constant functions and \(z_2\) is the constant. For higher levels split a codeword in two at the first input bit.
\[
 \begin{array}{c|c|c}
     h &\text{admissible halves }u,v\in C_{h-1}& z_h(u,v)\\ \hline
     \text{odd} & z_{h-1}(u)=z_{h-1}(v)& z_{h-1}(u)\\
     \text{even}& \text{all pairs}& z_{h-1}(u)+z_{h-1}(v)
 \end{array}                                                       \tag{1}
\]
Indeed the two sections, fixing the preceding level, must have opposite alternating sums. If \(h=2r+1\), the residues of these sums modulo \(2^r\) are \(2^{r-1}\) times the respective bits, so equality of the bits is necessary. It suffices by the freedom to change a lift by \(S_{2r}\). Write \(a,b\) for the two section digit sums, \(s=p+q,\ d=p-q\). Then
\[
                 sd(A-B)=-2q a+2p b.
\]
Since one digit is odd and \(a,b\) have the same bit at index \(r-1\), this gives the stated parent bit. At \(h=2r\ge4\) the alternating sums already vanish modulo \(2^{r-1}\), sufficient to adjust their lifts. Now \(sA=a+b\) and the two opposite alternating sums cancel, giving the sum of the bits. This proves (1). In particular \(C_3\) also consists just of constants.

## 2. Recovering the permutation

A family of queries is a family of coordinates for the code, by removing the last input bit. If the coordinate restrictions are not injective then a nonzero word of the code has zero observations. It is realized by an element of \(S_{h-1}\) fixing all queries. This also proves the lower bound \(k_h\) on the identity transcript of any adaptive procedure at this height.

For the converse, any \(u\in C_{h-1}\) gives \((u,u)\in C_h\) by (1) and by direct inspection at two. This duplicates at the **first** bit. To pass from depth \(h-1\) to depth \(h\) for the same queries, we need duplication at the **last** bit as well. Here are the details. Let \(D\) duplicate every individual coordinate. Then
\[
                     D C_{h-1}\subseteq C_h .                     \tag{2}
\]
For this to hold at odd height, the duplicated halves must have matching new bits. In fact \(z_h(Du)=0\) for \(h\ge4\) and \(u\in C_{h-1}\). At four, \(C_3\) is constant and the two equal bits add to zero. At higher heights apply this assertion to the two halves and use (1). For heights two and three (2) just uses constant functions.

Thus an injective test on \(C_h\) projects to an injective test on \(C_{h-1}\). Inductively any group element fixing all the tested lists must fix their truncations and hence the entire previous level. It now belongs to the kernel whose code is being tested, so is the identity. Applied to the quotient of two competing actions this proves the converse. Every rank-\(k_h\) binary generator matrix has \(k_h\) independent columns, proving attainability.

At \(h\ge3\), group all lists into \(2^{h-3}\) blocks according to their first \(h-3\) bits. Inside a block the last-level toggle is common by \(C_3\). On four such blocks \(C_5\) is the even-weight code. At height six a single such \(C_5\) can be used and the other half set to zero. Above that point placement requires the coordinate \(z\) to vanish when the parent rule is odd. We specify below precisely which pairs can be placed at every depth.

## 3. Smallest supports

Count the weight of a word of \(C_h,\ h\ge3\), in the \(2^{h-3}\) blocks just defined. Each block contributes eight moved lists. At heights three and four a single block is possible. At five at least two are needed. For all \(h\ge5\), two suffice by taking the pair of adjacent blocks in a \(C_4\) corresponding to the constant toggle. It has \(z_4=0\), so can be placed independently in any single subtree by (1). There can never be fewer than two since some restriction to height five has nonzero weight. If the action first differs from the identity at a smaller height \(j\), every moved list there accounts for \(2^{h-j}\) moved lists at height \(h\). The minimum degrees in the theorem follow.

For precision, if \(w_h\) denotes the smallest block weight with \(z_h=1\), then
\[
        w_3=1,\qquad w_{2r}=w_{2r-1},\qquad
        w_{2r+1}=2w_{2r}\quad(r\ge2).
\]
This follows directly from (1). At height five two blocks in the same half have \(z_5=0\), two in opposite halves have \(z_5=1\). At six a weight-two word is supported in one half and inherits its bit. At seven the two halves cannot both have nonzero weight and must have matching bits. Thus from seven on the weight-two words are precisely pairs of adjacent blocks sharing a length-\((h-4)\) prefix. At five and six they are all pairs in a common group of four. The placement rule is important if a sample has holes in several subtrees.

## 4. The new bit when the previous level is known

Suppose a representative of the actual action through \(h-1\) is known. A lift can be chosen and its effect removed on the output. We want the bit \(z_h\) of the remaining kernel element. Sample every height-\(h\) list independently with probability \(p_0\). Call a set successful if all consistent codewords have the same bit. Write \(P_h\) for the probability of success.

For a pair of unconstrained halves the sum is known if and only if both bits are known. If the bits must agree, either one suffices, and if neither is known, both possible common values occur. Thus
\[
 \begin{aligned}
   P_3&=1-(1-p_0)^8,\qquad
   P_{2r}=P_{2r-1}^2,\qquad
   P_{2r+1}=1-(1-P_{2r})^2\quad(r\ge2).
 \end{aligned}
\]
Passing between even heights iterates \(f(x)=(2x-x^2)^2\), starting at
\(P_4=(1-(1-p_0)^8)^2\). The interior fixed point is \(\xi=(3-\sqrt5)/2\), with \(f(x)<x\) below it and \(f(x)>x\) above it in the open unit interval. Thus the threshold is
\[
                p_* =1-((\sqrt5-1)/2)^{1/4}
                         =0.1133482206878\ldots .
\]
Below it the probabilities tend to zero and above it to one. At equality the even probabilities are \(\xi\) and the odd ones \(\sqrt{\xi}\) from height three on. Without the previous level, the [threshold is strictly higher](phase_erasure.md). Knowing only the code dimensions or the probability of meeting each block would miss that difference.

[verify_probes.py](verify_probes.py) checks the codes against the two input generators and checks the support and recursion calculations at small heights.
