# Palindromes and the distinguished maximal orbits

16 December 2026

This note gives proposed proofs of **both orbit conjectures** in Bobby Shen, [*The Kolakoski Sequence and Related Questions About Orbits*, arXiv:1702.08156v2](https://arxiv.org/abs/1702.08156v2), Conjectures 3.4 and 3.7. We use the arXiv numbering. The paper appeared under the title *The Kolakoski sequence and related conjectures about orbits*. See also [MacAulay, Theorem 3](https://arxiv.org/abs/2605.14234v1) on the number of maximal cycles in the positive case. The point here is to specify **which starting lists** have a maximal orbit. The arguments do not depend on the [group equality](phase_group.md) or a computer search.

For an alphabet \(p,q\), \(g_x\) denotes the permutation of entering colors obtained by reading the single digit \(x\). The first color \(c\) switches to the other one, and the remaining list is acted on by \(g_c^x\). The depth-zero action is trivial. This recursion makes sense for negative and zero integers too, exactly as in Shen's Definition 3.6. In all formulas below \(p\) is odd, \(q\) is even and products act **in reading order**.

**Main conclusions.** At every depth \(h\ge1\) the following lists have period exactly \(2^{\lceil h/2\rceil}\) under \(g_p\).

* For \(p=1\), the two constant lists, for every even integer \(q\).
* For \(p=-1\), the two alternating lists, for every even integer \(q\), including nonpositive values.

For \(h=2j-1\) these give the required periods \(2^j\) in the two conjectures. A third result below supplies a distinguished pair of lists for every odd \(p\). The letters \(p,q\) label the two input bits even when a symbol is negative. The periods concern repeated application of **one permutation**. These are not assertions about the frequency of words along the classical sequence.

## 1. A short proof of the positive odd-expansion conjecture

Take \(p=1\) and \(q>0\) even. Write \(I\) for integration by alternating runs starting with 1. Set
\[
                       W_0=1,\qquad W_{j+1}=I^2(W_j W_j).
\]
At every \(j\), \(W_j\) is a **1 followed by an even-length palindrome**. Indeed if \(W=1P\) has this form, then \(WW=1(P1P)\) is a 1 followed by an odd-length palindrome. Integrating a word of the latter form gives a 1 followed by a palindrome. The first 1 gives a single 1, and the remaining run lengths are an odd-length palindrome, so reflected runs have the same color and length.

The first integration has length \(2\sum W\), which is even. Consequently its tail is still an odd-length palindrome, so the argument applies a second time. Since \(|W|\) is odd, corresponding runs for the two copies of \(W\) in \(I(WW)\) have opposite colors. Thus
\[
                  |I^2(WW)|=(1+q)\sum W ,
\]
which is odd because the sum of the digits of \(P\) is even. This closes the induction.

In fact \(W_j=I^{2j}(1^{\,2^j})\). At all stages strictly before \(2j\), that expansion has even length. To check both facts together, start at \(j=0\) and concatenate two copies of the input for \(j\). Through the first \(2j\) integrations the copies remain identical, because the input length of each copy at every step is even. The output is \(W_jW_j\), and the next integration again has even length. The last one gives \(W_{j+1}\). This proves the odd lengths in Shen's Proposition 3.5 for all \(j\).

The same calculation gives the period directly. Reading \(2^j\) copies of 1 fixes the first \(2j\) initially 1 colors and flips the next one. At the first color the period is two. At each successive odd depth the flip just found forces a doubling from the preceding pair of depths, and the even depths are fixed by the same doubled power. This proves the claim for the all-1 list. The argument below includes both lists and the signed cases.

## 2. The signed word operation

Write \(a=g_p,\ b=g_q\), and index the two colors by \(0,1\) in order \(p,q\). Use formal words on \(a,b,a^{-1},b^{-1}\) without reducing them. A palindrome means that the list of **signed letters** agrees with its reversal. Define \(e(W)\) to be its length modulo two and \(\pi(W)\) the parity of the number of \(a\)'s and \(a^{-1}\)'s together. Then \(e(W)\) gives the root flip.

Let \(W_i\) be the section word at first bit \(i\), and put \(f_0=a,f_1=b\). Scan \(W\), toggling the current bit after every letter. At bit \(c\) a positive letter \(g_x\) writes \(f_c^x\) on the remaining levels, with \(x\) the actual symbol \(p\) or \(q\). A negative letter \(g_x^{-1}\) writes \(f_{1-c}^{-x}\), by inverting the recursion. A power here denotes a string of identical signed letters, empty for exponent zero. Three facts follow:

1. \(e(W_i)=\pi(W)\) at either input bit.
2. If \(P\) is an odd-length palindrome, each \(P_i\) is a palindrome. Reflected letters are read at the same current bit and write the same constant block.
3. For every odd-length word \(W\), \((W^2)_0\) has even length and \(\pi((W^2)_0)=\pi(W)\). Indeed corresponding letters of the copies see opposite bits. Together they write \(|x|\) copies of each generator, with the appropriate signs.

These statements also give the period upper bound without positivity. For any word \(V\), \(V^2\) fixes the first two bits of every address by fact 1. Its sections there are again signed words, so induction on the remaining depth gives the general upper bound \(2^{\lceil h/2\rceil}\).

## 3. A distinguished ray for every odd first digit

Put \(r=(p-1)/2\). For a finite list \(z\), use \(z\cdot W\) for its image under a word \(W\). Define lists recursively by
\[
        z_0=\varnothing,\qquad z_h=0\,(z_{h-1}\cdot a^{-r}).        \tag{1}
\]
These are nested prefixes since all the permutations commute with truncation. Let \(J\) flip every bit. Direct induction on depth from the recursion gives \(J a J=a^{-1}\) and \(J b J=b^{-1}\). At input \(i\) the section of the conjugate of \(g_x\) is the inverse \(x\)-th power of the generator at the opposite bit, which is the section of \(g_x^{-1}\). Thus \(J W^{-1}J\) is represented by the **reversal** of any signed word \(W\).

The lists in (1) satisfy
\[
                            z_h\cdot a=Jz_h .                      \tag{2}
\]
Indeed the tail after applying \(a\) is \(z_{h-1}\cdot a^{p-r}=z_{h-1}\cdot a^{r+1}\), equal to the complement of \(z_{h-1}\cdot a^{-r}\) by induction. For \(p=1\), (1) gives constant zeros. For \(p=-1\) it gives zero followed by the complement of the preceding list, hence the alternating list starting at zero.

**Stronger theorem.** For every even-length signed palindrome \(P\), including the empty one, \(z_h\) has maximal period under \(aP\). The complementary list \(Jz_h\) has maximal period under the reversed word \(Pa\).

Here the order in the second assertion matters. For example with \(p=1,q=2\) the word \(abb\) has periods 16 and 8 at the two constant lists of depth seven. The claim for the generator itself is symmetric.

**Proof.** The operation of passing to the section at 0 and changing the starting list from the tail in (1) to \(z_{h-1}\) sends a root-fixing word \(V\) to
\[
                       V^*=a^{-r} V_0 a^r .                        \tag{3}
\]
This preserves the period of the specified list, now at one level less. If \(V=aS\) with \(S\) an odd-length palindrome, then
\[
             V^*=a^{-r}a^p S_1 a^r=a\,(a^r S_1 a^r).
\]
The parenthesis is a palindrome by fact 2, also when \(r<0\).

Start with \(W=aP\) from the theorem. It has \(e(W)=\pi(W)=1\). Its square is \(a(PaP)\), with \(PaP\) an odd-length palindrome. Apply (3) to the square. The result \(V=(W^2)^*\) has the form \(aS\) with \(S\) palindromic. By fact 3 and the two outside powers of \(a\), \(e(V)=0\) and \(\pi(V)=1\). Thus \(S\) has odd length. Apply (3) once more. The result \(V^*\) is \(a\) followed by a palindrome and has odd length by fact 1, so the palindrome has even length. We are back in the initial class at depth \(h-2\).

The first step cost a factor of exactly two in the period because \(W\) flips the first bit. The second word \(V\) fixed that bit and required no further power. The periods at depths zero and one are 1 and 2. Induction gives \(2^{\lceil h/2\rceil}\) for all depths. The statement for \(Pa\) follows by reversal and \(J\), since a permutation and its inverse have the same orbits. This proves the theorem and the two specified orbit claims.

## 4. Locating both maximal cycles

For the single generator \(a\) the ray (1) is the unique infinite solution of \(z\cdot a=Jz\). In fact \(aJ\) fixes the first bit and has sections \(a^p J,b^p J\). The latter two are conjugates of \(aJ,bJ\) by the respective \(r\)-th powers because \(p=2r+1\). The sections of \(bJ\) are \(a^q J,b^q J\), both flipping the root since \(q\) is even. Thus \(bJ\) has no fixed point at depth at least two. The number of fixed addresses for \(aJ\) is 2 at depth one, 4 at depth two, and unchanged thereafter.

At depth \(h\ge2\), flipping either of the final two bits commutes with every generator. The last bit is immediate. For the penultimate bit use fact 1 for the corresponding section, whose new last-bit flip is the same at either penultimate input. Both bit flips commute with \(J\) too. Thus the four fixed addresses of \(aJ\) are precisely the four extensions of \(z_{h-2}\), proving uniqueness on the infinite tree.

At odd depth \(h\ge3\) all four are of maximal period and meet **two distinct** maximal cycles. The last-bit flip stays within the cycle because the period doubles from depth \(h-1\). The penultimate flip sends it to the other cycle because the period from \(h-2\) to \(h-1\) did not double. In detail a power returning the common length-\((h-2)\) prefix must be a multiple of its period and therefore fixes its length-\((h-1)\) lift as well. This excludes reaching the other penultimate bit that way.

For completeness, for any signed word \(V\) at odd depth \(h\ge3\) there are exactly two maximal cycles if \(e(V)=\pi(V)=1\), and none otherwise. This is the signed analogue of [MacAulay's count](https://arxiv.org/abs/2605.14234v1). In \(V^2\) the four sections at two bits have common root flip \(e(V)\pi(V)\). For odd \(e\) this follows from fact 3 with either initial bit, and for even \(e\) the first sections are squares. Thus the stated condition is necessary by the upper bound one level lower on root-fixing elements at odd depth. At depth three it gives four cycles of length two for \(V^2\) and hence two of length four for \(V\). At larger odd depth the two first sections of \(V^2\) each have even length and odd \(\pi\). For any such section the two next sections have opposite \(\pi\), since together they write \(|x|\) copies of each generator per signed letter. Thus exactly two of the four grandchildren have both required parities. Induction gives four maximal cycles of \(V^2\), paired into two for \(V\). This also locates the cycles through the four extensions for the whole family \(aP\).

## Reproduction

~~~sh
python3 -B verify_orbits.py --extended
~~~

[The verifier](verify_orbits.py) builds the permutations independently by powering cycles, including negative and zero exponents. It checks 4,432 cases of the period and cycle claims with signed palindromes, including selected depths through 16, and does literal double integration for three positive alphabets. The universal statements use the proofs above. The recursion here does not claim that arbitrary long signed words have a short representation or that a long input word in the classical sequence behaves like a power of \(a\).
