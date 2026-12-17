# Infinite maximal orbits at successive rotations

16 December 2026 · Proposed proof and finite tests

At a fixed odd depth the number of longest cycles of a decoder is known. Which of their prefixes persist to **all** further depths? There is one coherent orbit on these surviving lists. Its dependence on the cut of a circle gives a lower bound from the actual Kolakoski word.

## 1. A forced bit after every free bit

Let \(g\) be a product of run decoders, possibly with inverse letters, for an odd and an even symbol in that order. We use bits \(0,1\) for their respective colors and products in reading order. The flips of the first two bits are constants \(e,\pi\), respectively the parities of word length and of the number of occurrences of the odd generator, with either sign. The proof also works for the [closed group](phase_group.md), by projection. Write \(T(g)\) for the set of infinite lists whose period at **every** depth \(h\) is the maximum possible \(2^{\lceil h/2\rceil}\). Let \(T_r(g)\) be its projection on the first \(2r\) bits.

**Theorem 1.** The set is nonempty exactly when \(e=\pi=1\). In that case it has the following properties.

* In order, each odd-numbered bit is free and the next bit equals that free bit xor a label determined by the preceding complete pairs. Thus there is one label in \(\{0,1\}\) at every vertex of a binary tree. In particular \(|T_r|=2^r\).
* On the allowed prefixes of any given length there is just one cycle. On the inverse limit the action is conjugate to addition of 1 on the 2-adic integers.
* For each \(r\ge0\), the allowed prefixes of length \(2r\) are exactly the projections of the longest cycles at depth \(2r+3\), where the required period is \(2^{r+2}\). The extra bits are necessary in this test. For example, the four two-bit lists all reach maximal period through depth three, but only two are extendible indefinitely.

**Proof.** The [two-bit section calculation](orbit_palindromes.md#4-locating-both-maximal-cycles) shows that period four at depth three requires \(e=\pi=1\). Suppose this holds. Squaring \(g\) fixes the first pair, and all four sections there have root flip 1. For each first bit, exactly one second bit gives a section whose next flip is also 1. Indeed the intervening first section of \(g^2\) has even length and odd generator parity, so the two next generator parities are opposite.

For an infinite maximal list its suffix must be maximal for that section, since the first pair costs a factor exactly two in the period. The converse also holds. Thus one may choose the first bit freely, take the unique admissible second bit and iterate the procedure without end. The two admissible pairs are complementary, since \(g\) flips both bits and preserves the set. The same applies at every later choice. This proves the label rule. The analogous induction with base depth three shows that a period \(2^{r+2}\) at depth \(2r+3\) forces exactly those first \(r\) choices of pairs. Each permitted prefix extends to such a list.

The number of permitted prefixes at depth \(h\) is \(2^{\lceil h/2\rceil}\), its own period, proving transitivity. From any chosen origin list, label an allowed prefix by its time of arrival modulo that period. Reduction of these times commutes with truncation. This yields the claimed conjugacy.

## 2. Moving the mark

For a positive word \(U\) of odd length and odd digit sum use \(T(U)=T(g_U)\) on the ordinary alphabet \(1,2\). Starting the circle at site \(p\) gives the rotation \(U^{(p)}\). Put \(T_p=T(U^{(p)})\). Then
\[
         T_p=T_0\,g_{U[0:p]},\qquad
         f(T_p)=f(T_0)+\#_2(U[0:p])\pmod2,                         \tag{1}
\]
where \(f(T)\) is the root label. This follows by conjugation, since the xor of the two first bits changes just when the digit read is 2. A rotation by any number of whole periods preserves the set. In particular, for \(U=w_j\) from [the odd circles](odd_circles.md) one has \(f(T_0)=0\), since the constant zero list survives by the palindrome theorem. The constant one list is guaranteed at the **reversed word**, which is the rotation by one site in this case. The two lists need not survive at the same seam.

There is an exact relation to the next circle. If \(c,d\) is an admissible pair of colors, the section of \(g_U^2\) there is the decoder of
\[
                    V=I_d I_c(UU).
\]
The suffix tree after that pair is \(T(V)\). The complementary first pair uses the second copy of \(U\) as the initial copy, so its \(V\) is a rotation of the first \(V\). Both have odd length and odd digit sum. When \(U=w_j\) and \(c=d=1\) in **digit** notation, the next circle is \(w_{j+1}\).

## 3. An all-later lower bound from the classical sequence

Write \(R_j(r)\) for the number of different trees truncated to \(r\) pairs among the \(n_j\) rotations of \(w_j\), and \(R_j\) for the corresponding number without truncation. For the classical word \(K=1W\), let \(\theta(p)\) be the list of entering colors at the cut \(p\), in bit notation. Because \(K=I_1(K)\),
\[
       \theta(p)=(p,S_K(p),S_K^2(p),\ldots)\bmod2,\qquad
       \theta(S_K(p))=\operatorname{shift}\theta(p).
\]
The zero list belongs to \(T(w_j)\). Therefore for \(p\le m_{2j}\), the common prefix length in the [match calculation](odd_circles.md#2-where-the-prefix-ends), the list \(\theta(p)\) belongs to \(T_p\). One simply reads the common prefix up to \(p\) in (1).

**Theorem 2.** Among cuts with \(S_K(p)\le m_{2j}\) the number of different keys consisting of \(K_p\) followed by the first \(2r+1\) colors of \(\theta(p)\) is at most
\[
                              4\,R_j(r)^2 .                         \tag{2}
\]
The bound \(4R_j^2\) holds for infinite keys on the same cuts.

Indeed \(p\le S_K(p)\), so the list is in \(T_p\) and its shift is in \(T_{S_K(p)}\). Once the first bit is known the two trees force all later bits alternately. The first tree forces bit 2, the second forces bit 3, and so on. Allowing both initial bits and both seed digits gives (2). This argument uses two specified rotations, without assuming that the order of the rotations is random.

For \(p=i+1\) the key in digit notation is just the [key of \(W\) at \(i\)](finite_keys.md), by \(S_K(i+1)=1+S_W(i)\). The [height-33 census](data/types.csv) finds 10,859,669,901 different keys, using fewer than \(2^{34}\) complete driver positions in the [raw scan](data/global.csv). For every such position \(p=i+1\) one has \(S_K(p)\le2^{35}\). Since \(m_{58}=43,007,031,458>2^{35}\) and the matches only increase, we obtain the finite-input consequence
\[
              \boxed{\quad R_j\ \ge\ R_j(16)\ \ge\ 52,105
                                 \qquad\text{for all }j\ge29.\quad}
\]
The ceiling is taken after dividing the number of different keys by four and taking its square root. This is an all-later bound, not an extrapolation from small circles.

Also, **if the classical word is nonmorphic, then \(R_j\to\infty\)**. Otherwise some fixed bound would hold along a subsequence. Every finite initial segment of the list of infinite keys eventually lies in the range of (2), so there would be only finitely many infinite keys in the entire word, implying morphicity by [the substitution criterion](finite_keys.md). The argument gives no converse.

## 4. How different are nearby rotations?

For the tenth circle, with 2,631,063 sites, these are the [complete counts](data/rotation_trees.csv).

| Pairs | Different trees | Largest number of marks sharing one tree | Marks unique at this resolution |
|---:|---:|---:|---:|
| 1 | 2 | 1,315,738 | 0 |
| 2 | 8 | 331,573 | 0 |
| 3 | 128 | 20,922 | 0 |
| 4 | 32,768 | 127 | 0 |
| 5 | 2,629,466 | 2 | 2,627,869 |
| 6 | 2,631,063 | 1 | 2,631,063 |

Thus the first four rows use **every** possible binary labeling of the indicated tree. With five pairs exactly 1,597 pairs of sites remain tied. With six pairs every rotation is distinguished. The six-pair conclusion holds through the **twelfth** circle, including all 53,281,191 marks there. There can be at most \(2^{2^r-1}\) different labelings at resolution \(r\), regardless of circle length, so a fixed resolution cannot suffice indefinitely.

[The enumerator](rotation_trees.cpp) starts at the constant zero ray and records its successive returns after whole turns. The first \(2^{s-1}\) iterates contain every choice of the first \(s-1\) free bits exactly once. At each such input store the xor of bits \(2s-1,2s\), in a slot indexed by those earlier free bits. This produces a lossless 127-bit record through seven pairs. Transporting the iterates by the next digit gives the record at the next cut. Sorting the records yields all seven resolutions including multiplicities.

[A separate check](rotation_replay.cpp) starts instead with \(2^j\) ones and integrates \(2j\) times. It computes a symmetric sum modulo \(2^{64}\) of the 64 actual lists projected to 12 bits at each rotation, using a different recursion for the permutations. Equal sets necessarily give equal sums. Finding as many different sums as there are sites therefore proves distinctness, with no assumption about the chance of a hash collision. The [lower bounds](data/rotation_replay.csv) use this direction alone.

[The Python checks](verify_rotations.py) compare literal sets of lists through 14 bits at 37,108 marks in extended mode. For the first three circles they also recompute all maximal cycles of the rotated permutation at depth 17 at each mark independently. They test the projection and conjugacy rules on 1,092 short signed words. The infinite statements above use the proofs, not these examples.
