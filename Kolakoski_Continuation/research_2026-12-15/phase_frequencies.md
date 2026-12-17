# A single phase distribution determines all ordinary word frequencies

15 December 2026

At a driver position \(i\) in \(W=221121\ldots\) consider the list of parities
\[
                   i,\ S(i),\ \ldots,\ S^{h-1}(i)\pmod 2 ,
       \qquad S(i)=\sum_{j<i}W_j .
\]
Code an even parity as color 2 and an odd parity as color 1. Write \(\theta_h(i)\) for the resulting list. Fix **any one** nonnegative weight vector \((w_1,w_2)\ne(0,0)\). The observed probability on the lists is
\[
         Q_h(n)=\frac{\sum_{i<n} w_{W_i}\,\delta_{\theta_h(i)}}
                           {\sum_{i<n}w_{W_i}} .
\]

**Theorem.** The following equivalences hold for the prescribed word.

1. Every finite word has an ordinary frequency if and only if \(Q_h(n)\) converges for every fixed \(h\).
2. Every finite word has its **canonical** frequency if and only if \(Q_h(n)\) tends to the uniform distribution for every fixed \(h\).

Thus one can use the parities alone. Or one can keep just the positions carrying a 1. Or just the positions carrying a 2. Only **one** such test is needed. In the conditional tests even the proportion of positions retained is unnecessary. All limits here run through all positive integers \(n\). Neither convergence assertion for the classical word is established here. A common assumption of convergence is unnecessary for the finite identities in the proof.

For **canonical** frequencies the same weights can be used on prefixes of length \(2^N\) alone. See the [weighted](sparse_clocks.md) and [unweighted](plain_clocks.md) proofs.

## 1. The first two parities and the digit

Write \(p_n=\#_2(W[0:n])/n\), \(x_n=2p_n-1\), \(\lambda_n=1+p_n=S(n)/n\) and \(\Delta(n)=nx_n\). Every cluster value of \(p_n\) lies in \([1/3,2/3]\), since there are no triples. Prefix endpoints of the form \(S(n)\) or \(S^2(n)\) have gaps at most 2 or 4. Moving by a bounded number of letters changes any fixed normalized count by \(o(1)\).

Suppose the observed distributions converge. Use \(\sigma(2)=1,\ \sigma(1)=-1\). If \(w_1\ne w_2\), let \(b\) be the limiting observed mean of the sign of the first color. Since \(\Delta(S(n))=\sum_{i<n}(-1)^i W_i\), we have
\[
        x_{S(n)} =
        b\frac{w_1(1-p_n)+w_2p_n}{(w_2-w_1)(1+p_n)}+o(1).       \tag{1}
\]
The alternating sum restricted to the twos has absolute value at most \(n\min(p_n,1-p_n)+1\). Therefore \(|b|\le |w_2-w_1|/(w_1+w_2)\). As a function of \(x_n\) the main term in (1) has derivative of magnitude at most
\[
          \frac{|w_2-2w_1|}{2(w_1+w_2)(1+p_n)^2}
                            \le \frac9{16}
\]
on the cluster interval. The diameter of the cluster set of \(x_n\) is consequently zero.

For equal weights let \(b\) be the limiting mean of the product of the first two signs. The exact identity, for \(n\ge1\), is
\[
 2\Delta(S^2(n))=
    \sum_{i<n}(-1)^{i+S(i)}+1-(2-((n-1)\bmod 2))(-1)^{S(n)}.   \tag{2}
\]
Indeed group \(\sum_{j<S(n)}(-1)^j W_j\) by runs. A double cancels. For a singleton use
\(2(-1)^{S(i)}{\bf1}_{W_i=1}=(-1)^{S(i)}-(-1)^{S(i+1)}\) and telescope. It follows that
\[
               x_{S^2(n)}=\frac{b}{2\lambda_n\lambda_{S(n)}}+o(1).
\]
As a function of \(x_n,x_{S(n)}\) the main term is Lipschitz with constant at most \(1/2\) in the maximum norm, even using only \(\lambda\ge1\). Again the cluster diameter is zero. In both cases \(b=0\) forces \(p_n\to1/2\). In particular (2) by itself gives an exact two-parity equivalent for ordinary half-density.

## 2. Two permutations and two transitivity facts

On color strings of any fixed finite height let \(U=T_1,V=T_2\) be the permutations of the entering colors produced by reading one digit. They act on a string \(c y\) by
\[
                     T_a(c y)=(3-c)\,T_c^a y .                 \tag{3}
\]
At height zero both are the identity. Use the same letters for their actions by pushforward on signed measures. Composition of permutations below is from right to left.

**Lemma.** At every finite height \(U,V\) act transitively. At height at least two, \(U^2,V^2\) preserve each of the four initial pairs and act transitively on the rest of the string within each pair.

For the first assertion, the map \(V^{-1}U\) preserves the top letter and acts there by \(T_c^{-1}\) on the suffix. Conjugating by \(U\) also supplies the opposite letter's permutation up to conjugation by \(T_c\). The top letter can be switched, so induction gives transitivity.

For the second assertion, after fixing the first letter, the sections of \(U^2,V^2\) are respectively \(VU,V^2 U^2\) on sheet 1 and \(UV,U^2 V^2\) on sheet 2. All four products preserve the next bit. At the second letter \(e\), the section of \(VU\) is \(T_{3-e}^2T_e\), and that of \(UV\) is \(T_{3-e}T_e^2\). Thus in the two generators on the remaining suffix the letter-count parities of the first section are \((1,0)\) or \((0,1)\). Those of the second section are \((1,1)\), since the section of a square of \(U\) uses one of each generator and that of a square of \(V\) uses two of each.

These two sections generate the entire group on the remaining suffix. Indeed finite binary tree automorphisms form a 2-group. In a finite 2-group every proper subgroup is contained in the kernel of a homomorphism onto the two-element group. To see this, take a maximal proper subgroup. Its action on the cosets by left multiplication has an even number of fixed cosets since there is one and all other orbit sizes are even. The normalizer therefore strictly contains it, so it is normal and the quotient has order two by maximality. No nonzero homomorphism can kill both sections because the two parity vectors are independent. This proves the lemma.

A useful consequence for a signed measure \(z\) on the strings is
\[
                     Uz=-z,\quad V^2z=z
       \quad\Longrightarrow\quad
       z\in\operatorname{span}\{\sigma_1,\sigma_2\}.            \tag{4}
\]
Here a sign is a density with respect to uniform probability at the indicated coordinate, and unavailable coordinates are omitted. Indeed \(U^2z=z\) too, so the density depends only on the first two colors, and \(U\) flips both. In that two-dimensional sign span \(V\) negates the first and fixes the second.

## 3. Conservation and integration

At the uniform driver index \(i<n\) write \(F_{a,h}\) for the **subprobability** of the color list of length \(h\) with seed digit \(a\), and \(M_h=F_{1,h}+F_{2,h}\). A prime means use the output endpoint \(S(n)\) in the same word. At height \(h+1\) denote restriction to first color \(c\), followed by deleting that color, by a superscript \(c\). The following equations use total variation errors \(O(1/n)\) at most:
\[
 \begin{aligned}
   (I-U)F_{1,h}+(I-V)F_{2,h}&=O(1/n),\\
   \lambda_n F'_{c,h}&=M_{h+1}^c+T_c F_{2,h+1}^c,\\
   \lambda_n(I-T_c)F'_{c,h}&=M_{h+1}^c-M_{h+1}^{3-c}+O(1/n).
 \end{aligned}                                                 \tag{5}
\]
The first line cancels entries against exits along the prefix. The second is exact. A run of color \(c\) contributes its first child with the remaining colors, and a double contributes another with those colors advanced by \(T_c\). For the third line subtract the advance of the second line from itself, and recognize the entries on the opposite first-color sheet from the exit rule (3).

## 4. Recovering the joint laws

Take any two sequences of long prefixes. For each include the preceding endpoints obtained twice by rounding down under \(S^{-1}\). Pass to subsequences on which all the fixed-height joint laws converge along these three times. We have two chains of limit laws obeying (5) with no errors and common \(\lambda=\lim\lambda_n\). Subtract one chain from the other. At every time and height write \(X,Y\) for the differences of \(F_1,F_2\), respectively. Both have total mass zero. By convergence of \(Q_h(n)\) and of \(p_n\),
\[
            w_1 X+w_2 Y=0,\qquad
            (I-U)X+(I-V)Y=0 .                                  \tag{6}
\]
We show that at the last time \(X=Y=0\).

**Two positive, distinct weights.** Put \(r=w_1/w_2\), so \((I-U)X=r(I-V)X\). The three vectors \(X,UX,VX\) are collinear and have equal Euclidean norm. If \(X\ne VX\) this gives three distinct points of a sphere on one line, impossible. Thus both permutations fix \(X\). By transitivity and zero mass \(X=0\), hence \(Y=0\).

**Two equal positive weights.** The total difference vanishes on both sheets at the preceding time. By the last line of (5) the two differences at the last time are invariant under \(U,V\), respectively. They sum to zero, so once more transitivity suffices.

**Only digit 2 observed.** We have \(Y=0\). By the second line of (5) with \(c=2\), the preceding \(X\) vanishes on its first-color-2 sheet. It is \(U\)-invariant by (6). Since \(U\) switches the sheets it vanishes entirely. Applying (5) gives the same result at the last time.

**Only digit 1 observed.** Now \(X=0\). Take one step with input height \(h+1\). Write \(z=Y^1\) and \(v=Y^2\) for the two restrictions. Invariance of \(Y\) under \(V\) and the second line of (5) give
\[
 v=U^2 z,\quad z=V^2v,\qquad
             (I+U)z=0,\qquad \lambda Y'_h=(I+V)v.
\]
Therefore \(v=z\) and (4) applies. The output \(Y'_h\) is a multiple of the second-coordinate sign only, or zero if that coordinate is absent. In the next integration its two restrictions have only a first-coordinate sign and \(I+V\) kills them. Applying these steps from height \(h+2\) proves vanishing at height \(h\) at the last time.

All joint laws consequently converge. If the observations tend to uniformity, compare any limit chain with the constant chain in which both seed measures are half the uniform law. By Section 1 the common multiplier is \(3/2\), so the same proof gives uniform joint laws.

## 5. From keys to raw words and back

For a fixed smooth word \(v\) with height \(h\), the number of occurrences wholly in the prefix of length \(S^h(n)\) differs by \(O(1)\) from its number of compatible driver cuts in \([0,n)\). This follows from the [cut lemma](coverage.md). Each compatible cut away from the ends gives one occurrence, the offsets being fixed by \(v\). Distinct cuts give distinct starting positions. The terminal cut of any occurrence is uniquely read off by trimming. For an empty terminal add the two seed counts at that phase. For a singleton use only the corresponding seed.

Now \(S^h(n)/n\to\lambda^h\) at every fixed height and the endpoints have bounded gaps. Thus convergence of joint laws gives all word frequencies. With uniform joint laws, the limit at \(v\) is
\[
              (2\lambda)^{-h}2^{-{\bf1}_{s\ne0}}
                        =3^{-h}2^{-{\bf1}_{s\ne0}},
\]
the [canonical probability](renyi.md), where \(s\) is its terminal seed.

Conversely if all word frequencies exist, the digit mean converges. Every specified seed and color list is the intrinsic code of some smooth word by the construction in the cut lemma. Use this word in the same count comparison to get convergence of that joint cell. If the frequencies are canonical, its limiting cut probability is \(2^{-h-1}\). Taking any of the indicated weighted marginals proves the two equivalences. Adding the first 1 to pass to \(K\) makes no difference to the limits.

The [finite checks](phase_coverage.py) verify the permutation actions, the two iterations in the singleton-only case, the endpoint identity, and the transfer equations directly on short prefixes.
