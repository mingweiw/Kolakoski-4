# A twelve-letter presentation would exclude every recurrent suffix

16 December 2026 · Proposed proof for review

Let \(W=221121\ldots\) be the two-start Kolakoski word and \(K=1W\). Write \(u^R\) for reversal. We use the same two [finite interval estimates](fixed_cost.md) and allow the same arbitrary final output morphism as in the [twelve-letter bound](twelve.md).

**Theorem.** If any substitution on at most twelve letters generates either word, all of the following must hold.

* There are exactly twelve letters. After taking a power there is one initial letter \(a\) with image \(a v\), where \(v\) is a nonempty word on the other eleven letters. Those letters form a primitive substitution among themselves.
* The bilateral hull \(X_W\) is minimal and uniquely ergodic. The ordinary digit mean exists and is an irrational algebraic integer. There is a finite upper bound on lengths \(|u|\) such that **both \(u\) and \(u^R\)** occur anywhere in the one-sided \(W\).
* **No suffix of \(W\) or \(K\) is recurrent.** In fact for all sufficiently large \(y\), every block \(W[p:y]\) with \(0\le p\le y/6\) has no later copy, at any distance.
* At all sufficiently high substitution levels, the eleven long output blocks all go from the same infinite phase back to itself. This phase is independent of the level. Their eleven vectors of key counts are linearly independent.

Thus unbounded reversed pairs, recurrence of even one suffix, or failure of convergence of the digit frequency would each raise the lower bound to **thirteen**. We do not know that any of these sufficient conditions holds. The distinction between the bilateral hull, which only sees words extending arbitrarily far in both directions, and the original one-sided word is essential.

## 1. A factorization for reversal

Use the notation and [cycle formula](cycle_rank.md) for a minimal support with \(s=1\). The finite directed phase graph has an edge \(x=a v\) from \(v\) to \(v g_a\), and its integration map \(M\) counts the children of \(x\). The endomorphism on the eventual image of the cycle space is \(T\), of dimension \(b\). Write \(\epsilon=1\) when the key \(B=1^\infty\) occurs and 0 otherwise. Then \(\operatorname{tr}T=1+\epsilon\). Put \(A=2^\infty\).

Suppose the set of keys is closed under the involution \(R(a v)=a J(vg_a)\), where \(J\) complements a phase. We will also use the following sufficient test for this closure. If even one key and its reversal occur, expand both. If one is \(B\), use [the loop argument](cycle_rank.md#3-reversal-and-the-two-possible-loop-counts). Otherwise they grow, and arbitrary long expanded words in the minimal support contain every key. Reversal of the expansion reverses the keys in order and applies \(R\) to each, proving closure.

Let \(T_+,T_-\) be the restrictions to the two eigenspaces of \(R\), with dimensions \(b_+,b_-\). Write
\[
                  P_\pm(z)=\det(I-zT_\pm).
\]
These are integral polynomials. The positive eigenvalue \(r\) belongs to \(T_+\), by symmetrizing the positive edge probability vector. We claim
\[
   \boxed{\quad P_-(z)\equiv (1-z)^{1-\epsilon} P_+(z)\pmod2,\qquad
              P_+(z)=\prod_{j\ge1}(1-z^j)^{n_j},\
                    n_j\in\mathbb Z_{\ge0}.\quad}                 \tag{1}
\]
The product is a formal power series identity.

Write \(H_\pm\) for the two determinants on the full edge space and \(L_\pm\) for those of the shift \(\sigma\) of lists on the vertex space, split there by \(J\). The boundary of a reversed edge is **minus** \(J\) of its boundary. The image of the boundary map is the zero-sum space, removing one eigenvalue 1 from the positive vertex part. Hence
\[
             H_+=P_+ L_-,\qquad H_-=P_- L_+/(1-z).
\]
On interchanged pairs of basis elements, sums and differences give matrices that agree modulo two. There are no fixed vertices of \(J\), and the only possible fixed edge of \(R\) is \(B\), which maps to itself alone. Pass first to the quotient by its invariant line if present. Thus \(L_+\equiv L_-\) and \(H_+\equiv(1-z)^\epsilon H_-\), proving the congruence by cancellation.

For the product, form the directed graph on keys with one arrow per child choice. Take its quotient by \(R\), which reverses the child order, retaining the multiplicity of arrows from a fixed representative to each target orbit. Its determinant is \(H_+\), using orbit averages as the basis. Its primitive directed circuits give an Euler product for \(H_+\), by the trace calculation. Here circuits are taken up to cyclic rotation and may revisit a vertex.

Every primitive cycle of the vertex shift gives an all-first circuit of the same length on keys. Indeed its successive phase lists themselves occur as first child keys, and shift rotates them. These circuits project to **distinct primitive circuits** of the same lengths in the quotient. To check this, away from \(B\) any given quotient circuit with chosen arrows has one lift per initial representative, possibly ending at the other representative. The two are exchanged by \(R\). An all-first circuit containing a 2 has an all-last partner, different as an arrow path at that 2. If its projection had a shorter period, shifting the lift by this period would give itself or its partner. The first contradicts primitivity, the second contradicts the first choice at a 2. The same reasoning rules out two different all-first cycles projecting to one. The exceptional \(B\) loop is a sink and is counted once.

For two vertex cycles of length \(j\) exchanged by \(J\), these first circuits supply \((1-z^j)^2\) in \(H_+\), against \(1-z^j\) in \(L_-\). For a single vertex cycle preserved by \(J\), its length is \(2j\) and \(J\) rotates it by \(j\) sites. The first circuit supplies \(1-z^{2j}\), against \(1+z^j\) in \(L_-\). Both divisions leave \(1-z^j\). Transient vertices contribute no factor to \(L_-\). All unused quotient circuits retain nonnegative multiplicities. This proves (1).

## 2. The first two counts

Write \(m_j\) for the primitive counts on \(T\) in the [cycle formula](cycle_rank.md#2-a-trace-identity-with-nonnegative-counts). Even before assuming reversal closure,
\[
             m_2\le2,\qquad m_2>0\ \Longrightarrow\
                             R\text{ preserves the key set}.
\]
Under reversal closure one has
\[
                n_1=\epsilon+m_2,\qquad
                \operatorname{tr}T_-=1-m_2 .                     \tag{2}
\]

Indeed \(m_2\) counts primitive two-step circuits using a second child. Two steps both from digit 2 cannot both be second choices, since then the exit phase is \(B\), giving a loop. If one is first and the other second there is at most one circuit, by uniqueness from the prescribed cyclic digits and choices. Reversal exchanges the two keys by that same uniqueness. The other possibility uses digits 1 and 2 and both last choices. The exits are the two alternating lists, and reversing either key gives a key present as a first child from the opposite alternating cut, as in the [two-step argument](cycle_rank.md#4-a-two-cycle-with-an-extra-loop). Again there is at most one circuit. Conversely, if an alternating vertex occurs, both do. Under reversal closure, their all-first cycle gives the alternating all-last cycle.

To compute the trace, the boundary quotient gives
\[
         \operatorname{tr}(RT)=
         \operatorname{tr}(RM)+\#\{v:\sigma v=Jv\}-1 .
\]
In the first count a key has a child equal to its reversal. The digit stays the same. For digit 1 the resulting two-step all-first cycle forces \(B\). For digit 2 these are exactly the two marked points of the mixed-choice circuit above, if present. The second count is two for the alternating cycle and zero otherwise. Thus \(\operatorname{tr}(RT)=\epsilon+2m_2-1\). Adding and subtracting from \(1+\epsilon\) gives (2).

## 3. The allowed junction terms

For an unrelated generating substitution use a primitive class of \(g\) growing letters together with \(\ell\) accessible bounded letters as in [the junction argument](junctions.md). We need two consequences.

1. For \(\ell\le1\) one has \(b\le g\), including for a cycle of two supports. This is the [short-cycle refinement](junctions.md#5-with-one-bounded-letter-there-is-no-extra-dimension).
2. For \(s=1\), if \(R\) preserves the key set, then
   \[
                            b_+\le g+\epsilon .                   \tag{3}
   \]
   If equality holds, the negative spectrum consists of a subset of \(-1,i,-i\), with no repetitions. If \(\epsilon=0\) and \(R\) does **not** preserve the key set, then \(b\le g\).

For 2, recall the formal differences in [§3 of that argument](junctions.md#3-the-persistent-central-words). The difference between \(122\) and \(221\) is antisymmetric, as are both alternating differences \(11212-21211\) and \(21121-12112\) with their prescribed phases. Indeed \(J\) exchanges the two end itineraries after complementing their colors, and the words in each pair are reversals. For the constant case the remaining vector, made from \(212\) minus the average of \(11221,12211\), is symmetric and is needed only for \(\epsilon=1\). The intersection of this formal space with the eventual cycle space has codimension at most \(g\) there. Its symmetric dimension is at most \(\epsilon\), proving (3). Equality puts the entire negative space in the intersection, giving the stated spectrum. In the absence of \(B\), any nonzero vector in the intersection would be antisymmetric. At least one key and its reversal would then occur, forcing reversal closure. This proves the last assertion too.

## 4. Small ranks

Apply [the integer test](twelve.md#2-three-small-exclusions) to \(P_+\), using (1) and the eigenvalue \(r\). To spell out conventions, the monic polynomial supplied to that test is \(x^hP_+(1/x)\) when bounding \(b_+\le h\), adding zero roots if necessary. The extra parity restriction in the table simply requires that the coefficients of \(P_+\) above the indicated degree be even. A dash means no restriction.

| \(h\) excluded | \(n_1\) | Maximum degree modulo 2 | Required \(n_2\) |
|---:|---:|---:|---:|
| 9 | 0 | — | — |
| 10 | 1 | — | — |
| 10 | 0 | 0 | 0 |
| 11 | 1 | 1 | 0 |
| 11 | 2 | 2 | — |
| 11 | 3 | 3 | — |
| 12 | 2 | 0 | — |

The second row is already part of the earlier test. Its rank-ten exclusion also works for \(n_1\ge2\) at the needed values 2 and 3 **without imposing any parity restriction**, as follows. For \(n_1=3\), the integer bound at \(z=4/7\) gives \(B_{10}(1-z)^3<1\). For \(n_1=2\) use the rank-ten loop test with two loops, omitting the reversal condition. Run the checks with

~~~sh
python3 -B rank_tests.py --arithmetic
~~~

The proof needs the interval \(r\in I_{28000}\) in these tests. The script without the flag also checks the height and precision of the corresponding summary row. The interval input is a separate [finite calculation](fixed_cost.md).

## 5. Counting twelve letters

Apply [the reduction to primitive classes](alphabet_size.md#why-a-small-alphabet-forces-linear-complexity) now with \(D\le12\). There is one cycle of ergodic laws. Each law uses a distinct primitive class at the common maximal rate, reaching only itself and bounded letters. Each support is minimal and uniquely ergodic. Indeed all sufficiently high outputs of the class have cylinder averages uniformly close to its law. Covering long factors by these outputs leaves only bounded gaps and end effects, so the same convergence holds throughout the support. In particular distinct supports are disjoint.

For cycle length \(s>1\) the initial letter is outside the chosen classes. With \(d\) the degree of \(r^s\) this gives \(10\le sd\le11\). As in [the original reduction](twelve.md#1-reduction-to-one-or-two-minimal-systems), the power tests leave only \(s=2,d=5\), since the first possible integral power is at least 18. At least one class has size exactly five, reaching at most one bounded letter. By §3 it gives \(b\le5\). The [two-step rank exclusion](twelve.md#4-counting-the-letters) rules this out.

Take \(s=1\). We have \(b\ge11\) from the original rank tests, and \(b\ge12\) for \(\epsilon=1\). For \(\epsilon=0\) the initial letter is outside the chosen class. Otherwise every prefix would occur in the support and the initial key \(A\) would force \(B\). Thus \(g+\ell\le11+\epsilon\).

Suppose first that reversal preserves the key set. For \(\ell\le1\) we have \(b\le11+\epsilon\). For \(\ell\ge2\) we have \(b_+\le9+2\epsilon\) by (3).

* If \(\epsilon=0\), §4 gives \(b_+\ge10\), excluding \(\ell\ge2\). Now \(b\le11\) and (1) forces \(b_-\ge1\). Thus \(b_+=10,\ b_-=1\). The rank-ten tests give \(n_1=0\), so \(m_2=0\). The only eigenvalue on the negative space is 1 by (2). Hence \(P_+\equiv1\bmod2\) and \(\operatorname{tr}(T_+^2)=1-1=0\), so \(n_2=0\). The third row of the table excludes this case.
* If \(\epsilon=1\), then \(1\le n_1\le3\), and \(b_+\ge11\). For \(\ell\ge2\) this forces \(b_+=11=g+1\). The negative space has the spectrum specified in §3. Its trace is either 0 or \(-1\). Thus \(n_1\) is 2 or 3. In the former case \(b_-\le2\), in the latter \(b_-\le3\). The parity condition (1) and rows five and six exclude both.
* Still with \(\epsilon=1\), take \(\ell\le1\), giving \(b\le12\). If \(b_-=0\), then \(n_1=2\) and \(P_+\equiv1\bmod2\), contrary to the last row. Otherwise \(b_+=11,\ b_-=1\). The cases \(n_1=2,3\) are again excluded. When \(n_1=1\), (2) gives \(m_2=0\) and the eigenvalue on the negative space is 1. Thus \(\operatorname{tr}(T_+^2)=2-1=1\), so \(n_2=0\). The fourth row now applies.

Reversal therefore does not preserve the key set. This forces \(\epsilon=0\), \(m_2=0\) and, by §3, \(11\le b\le g\le11\). There is one letter outside the class, the initial letter. There are no bounded letters.

## 6. From keys to the one-sided word

Let \(Y\) be the chosen minimal support. Every sufficiently late site of the original word has a key in \(Y\). To justify this assertion first consider the possibility that the initial letter occurs more than once in its own powered image. We rule this out before using the assertion.

If this letter repeats, every prefix repeats by expanding the two copies. In the powered presentation let \(c\ge2\) be its multiplicity and \(\alpha\) the maximal growth rate. The [small-alphabet reduction](alphabet_size.md#why-a-small-alphabet-forces-linear-complexity) gives \(c<\alpha\). Choose a determining length for the key at a site. Count occurrences of **all** words of this length that specify the initial key \(A\), including the initial word. None occurs in \(Y\). In \(K\) the added 1 changes this count by at most one.

Write \(F_n\) for the count in the \(n\)-th output of the initial letter. The outputs of class letters belong to the language of \(Y\). Hence
\[
                     c F_n\le F_{n+1}\le c F_n+O(1)
\]
by counting the fixed number of joins, and \(F_n\asymp c^n\). By [the prefix count for the class of \(A\)](linear_recurrence.md), the count in a prefix of length \(N\) is \(\asymp N^{\log \rho/\log r}\), where \(\rho\) is the internal radius of that class in the key substitution. Taking \(N\asymp\alpha^n\) gives
\[
                       \log \rho/\log r=\log c/\log\alpha .
\]
By [multiplicative dependence](finite_cycles.md) there are positive integers \(i,j\) with \(r^j=\alpha^i\). Thus \(\rho^j=c^i\). But \(1<\rho<r<2\), and \(\rho\) belongs to a primitive integer block since \(A\) has a loop. Every conjugate has the same modulus by the integral power, whereas primitivity permits no distinct conjugate of that modulus. This would make \(\rho\) an integer. This contradiction excludes \(c\ge2\).

The initial image is therefore \(a v\) as stated. Away from its initial finite output the word is the concatenation of the successive outputs of \(v\), a nonempty word of class letters. The constituent class blocks grow to infinity. Near either end of each sufficiently long block, the phase and digit are determined from the long side of that block, by [two-sided phase recovery](cycle_rank.md#1-edges-vertices-and-laws). Thus all sufficiently late keys do occur in \(Y\).

In fact **\(X_W=Y\)**. Every level-\(j\) expansion of a key in \(Y\) occurs in \(Y\), and their minimum length tends to infinity, since \(B\) is absent. When two such keys meet at a phase \(v\), all possible right keys at \(v\) have the same first child, namely \(v\) itself. The length of its expansion also tends to infinity. At any fixed test length choose \(j\) large enough for both assertions to exceed that length uniformly. A word crossing the join in the level-\(j\) expansion is legal in \(Y\), since the right key can be replaced by an allowed successor of the left key without changing the tested letters. All sufficiently late factors of the tested length occur inside or across these expansions. Every word of \(X_W\) occurs arbitrarily far from the origin, proving the equality. Unique ergodicity gives convergence of prefix means to \(r\), which is an algebraic integer strictly between 1 and 2.

If there were arbitrarily long reversed pairs, centering them and taking limits would put some row and its reversal in \(Y\). Minimality would give reversal invariance of \(Y\). This would preserve the key set under \(R\). Indeed integrate a marked row to any chosen depth, reverse the resulting row, then differentiate to recover the reversed parent. At every level the run on the right of the reversed cut uses the opposite color to the run on the right of the original exit cut. This gives the complemented exit phase through every finite depth, hence the key \(Rx\) for every key \(x\), a contradiction.

If any suffix were recurrent, the [left-extension argument](suffix_repeats.md) would make \(Q=W[1:]\) recurrent. A row of \(Y\) would have right ray \(Q\). By the [three possible extensions](tails.md#1-one-common-tail) it has left tail \(Q^R\), up to a finite center. Its two tails give arbitrarily long reversed pairs. Hence \(Q\) has a prefix that never recurs. The same left-extension argument rules out every later copy of \(W[p:y]\) in the stated range for all sufficiently large \(y\), first for \(p\ge1\), then by restriction for \(p=0\).

Finally fix a sufficiently high level of the primitive class. Its eleven block vectors span a space containing the eleven-dimensional eventual cycle space by [the block argument](junctions.md#1-a-graph-for-the-second-substitution). Therefore they are independent and each is itself a cycle. Every block begins and ends at the same phase. Legal adjacencies equate these phases throughout the class by primitivity. The phase at the next level is unchanged because each new block is a concatenation of the previous ones. This gives the final assertion.
