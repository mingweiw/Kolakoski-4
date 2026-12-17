# A renewal law for the phases of a uniformly sampled group element

16 December 2026

Consider the [closed group of run decoders](phase_group.md) for any positive \(p,q\) of opposite parity. Choose **one** element \(g\) with Haar probability. At depth \(n\) this means a uniform element of the finite generated group, with the same choice projected to all shorter depths. In particular it is not the law of a driver chosen uniformly from smooth words. The results below describe the permutations allowed by the decoder, without the restriction to a smooth driver.

For a fixed list of entering colors let \(D_n\) be the binary logarithm of its period at depth \(n\). Truncate the same list successively and use \(D_0=0\).

**Theorem.** The joint law of all increments \(D_n-D_{n-1}\) is obtained by concatenating independent choices
\[
            \boxed{\qquad 0\quad\text{or}\quad 10
                                     \quad\text{with equal probabilities}.\qquad} \tag{1}
\]
In particular \(D_n/n\to1/3\) almost surely. At a fixed color list the asymptotic variance per level is \(2/27\). The statement about the joint law is for a single list. Periods on different lists can be highly dependent.

The same exponent and a normal limit hold for the empirical distribution over all lists for almost every single group element. Sampling cycles instead gives a different exponent. See [cycle counts](haar_cycles.md) for that result and [shortest periods](haar_minimum.md) for the opposite extreme.

The [random tuple calculation](haar_words.md) bounds fixed lists for general reduced words on several independent elements, including elements with particular prescribed coordinates.

## 1. Haar sections with prescribed data

Use the [group coordinates](phase_group.md) \(s=p+q,\ d=p-q\), and write
\[
              K(g)=(e(g),A(g),B(g))=(e,a,b).
\]
The image consists of \(e\in\{0,1\}\) and \(a,b\in\mathbb Z_2\) with \(a\equiv b\bmod2\). Here the ring is the 2-adic integers. All references to uniformity in it mean uniform residues at every finite binary precision. Given the three coordinates, use Haar probability on the specified coset of \(C=\ker K\). Denote that conditional law by \(P_{e,a,b}\), defined for **every** admissible triple. Denote by \(T_{e,a}\) the law that leaves \(b\) uniform subject to its parity, by \(U_e\) the law that also leaves \(a\) uniform, and by \(U\) the full law. These really are the indicated disintegrations since the product rule on triples adds \(a\) and adds \(b\) up to a sign, with the flip acting by addition modulo two.

Under \(P_{e,a,b}\) the respective sections \(x,y\) have coordinates
\[
 \begin{array}{c|ccc}
          &e&A&B\\\hline
 x &\ell&r&c\\
 y &\ell&t&s\ell-c
 \end{array}
 \quad
 \ell=a\bmod2,\qquad r=(sa+db)/2,\qquad t=(sa-db)/2 .              \tag{2}
\]
Here \(c\) is uniform subject to \(c\equiv r\bmod2\). Given \(c\), the two sections are **independent** with their indicated conditional Haar laws.

To prove this, (5) of the group theorem gives exactly these possibilities. Left multiplication by a root-fixing element with sections of respective coordinates \((0,0,2z),(0,0,-2z)\) translates \(c\) by \(2z\) while preserving the parent data. All such elements exist by that same theorem. At a fixed \(c\), the independently placed copies of \(C\) in the two sections act transitively on the fiber. Haar invariance gives the assertion, or equivalently one can disintegrate by these closed subgroups in stages.

## 2. Following a single list

When \(e=0\), the first bit remains in place and the residual action on its tail is its section \(x\) or \(y\). The increment of \(D\) is zero. When \(e=1\), the first bit alternates, and the residual action on the chosen tail after a first return is \(xy\) or \(yx\). The increment is one. This product fixes the next bit and its conditional law at its own triple is again Haar, since the inputs in (2) are independent given their triples and \(C\) is normal. For \(xy\) the new triple is
\[
              (0,sa,b'),\qquad
              b'=\begin{cases}0&\ell=0,\\2c-s&\ell=1.\end{cases}   \tag{3}
\]
The reverse order negates \(b'\).

Starting from \(U_0\), either section has law \(U\) by surjectivity of projection. Starting from \(U_1\), the two sections still have the same joint law as under \(U_0\), since multiplying by the root flip on the right changes only the parent flip. The product in (3) under \(U_1\) is a half-and-half mixture of the following laws:
\[
           P_{0,a',0}\text{ with }a'\text{ uniform even},
         \qquad T_{0,a'}\text{ with }a'\text{ uniform odd}.          \tag{4}
\]
Indeed \(a'=sa\). Given \(a\), \(r\) is uniform and hence \(c\) is uniform on the whole ring. Thus when \(\ell=1\), \(2c-s\) is uniform odd.

Taking either section once more from the first law of (4) gives \(U_0\). In fact \(sa'/2\) is uniform, and the section has a free alternating sum subject to parity by (2). From the second law it gives \(U_1\) since \((sa'\pm d b')/2\) is uniform. Thus from \(U_1\) one observes \(10\) and the action after those two bits has returned to \(U\). From \(U_0\) one observes \(0\) and it has returned to \(U\) after one bit. At each restart the list remaining is fixed. This proves (1), including independence, by induction on the number of completed blocks.

The renewal reward per block is \(R=0,1\) with duration \(L=1+R\). The speed is \(ER/EL=1/3\) and \(E(R-L/3)^2/EL=2/27\). The same constants follow from the exact two-term generating function in the next note.

## 3. Uniform restart from an arbitrary triple

A useful extra fact is that **at most seven bits** are needed to recover the unconditional law from any fixed triple, by taking mixtures of paths of possibly different durations. More precisely one can partition the experiment into outcomes each specifying a consumed finite string of increments, with the residual group element of law \(U\) conditional on that outcome. The partition can be chosen using the disintegrations above. Do not condition on the entire original triple sequence along the path, which would give more information.

* From \(U_e\) this takes at most two bits, as just proved.
* From \(T_{0,a}\), either section has law \(U_\ell\) since \(b\) is uniform subject to parity. This costs one bit followed by at most two more.
* From \(T_{1,a}\), first read \(10\). If \(a\) is even, (3) and (2) give \(T_{0,s^2 a/2}\) after those two bits. If \(a\) is odd they give \(U_1\) because \(b'\) is uniform odd. The total is at most five.
* From \(P_{0,a,b}\), use one bit to reach \(T_{\ell,r}\) or \(T_{\ell,t}\). From \(P_{1,a,b}\), use two bits to reach a mixture of \(T_{\ell,a''}\) by (3) and (2). The last mixture may depend on the prescribed input bits. This proves the seven-bit bound.

For the use with events on a uniform random list the same conclusions hold by averaging. In particular, uniformly over starting triples, the mean number of depth-\(n\) lists that are fixed is bounded. For \(n\ge3\) that mean has the particularly simple form
\[
       8\,{\bf1}_{\mathcal D}(e,a,b),\qquad
       \mathcal D=\{e=0,\ a\equiv0\bmod2,\ r\equiv0\bmod2\}.        \tag{5}
\]
Indeed the first three bits all remain fixed exactly on this set. If \(a\) is even, \(r,t\) have the same parity. On \(\mathcal D\) either first section has law \(T_{0,r}\) or \(T_{0,t}\), its indicated next section has law \(U_0\), and the next one has law \(U\). A fixed list of length \(j\) survives the remaining levels with probability \(2^{-j}\) by (1).

## 4. Recording all the cycles

Organize the cycles by projection to the previous depth, starting with the single empty cycle. For a cycle choose one representative list. The associated permutation on the remaining bits is the section there of the power making one turn around the cycle. In its two possible cases:

* A root-fixing permutation gives two child cycles of the same length, with first-return permutations \(x,y\).
* A root swap gives one child cycle of twice the length, with first-return permutation \(xy\) using child 0 as the representative.

This describes all cycles because projecting a cycle gives a cycle and each list has two possible lifts. Condition on the triples of the residual permutations, revealing these from above down through one generation at a time. Conditional on the triples through the current generation, the residual permutations there are independent with laws \(P_{e,a,b}\). This follows from (2) in the first case and the product rule (3) in the second, inductively. Descendant subtrees of distinct cycles can therefore be treated independently **after** conditioning. The triples themselves need not be independent.

For example there are at least \(2^{\lfloor n/2\rfloor}\) cycles at level \(n\), since a doubling always forces a nondoubling at the next step. This elementary growth gives useful lower-tail bounds once applied together with the uniform restart.

[verify_haar.py](verify_haar.py) checks the complete joint increment laws, the conditional fixed-count calculation and the finite order polynomials by exact enumeration at small depths.
