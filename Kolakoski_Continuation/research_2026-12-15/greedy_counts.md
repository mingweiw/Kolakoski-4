# How many words carry the mass of a biased law?

17 December 2026 · Proposed proof for review

Let \(\mu\) be invariant under horizontal shift and fixed by normalized run differentiation, with mean \(r\ne3/2\) and
\[
                    \sum_j A_j<\infty,\qquad
            A_j=E_\mu|m(T_j)-r|
\]
as in [the key theorem](greedy_keys.md). For a word \(w\) let \(\mu[w]\) be its probability at the origin. Write \(V_n=x[0:n]\) at a random origin and \(Z_n=n\mu[V_n]\).

**Theorem 1.** For every \(\epsilon>0\) there is a \(C_\epsilon<\infty\) such that, at each length \(n\), at most \(C_\epsilon n\) words suffice for probability \(1-\epsilon\). Equivalently,
\[
       \lim_{a\downarrow0}\sup_n\Pr\{Z_n<a\}=0,\qquad
                                      Z_n\le 14 .                 \tag{1}
\]
Consequently the Shannon entropy at length \(n\) is \((1+o(1))\log n\). For each fixed Rényi order \(p>1\) the entropy is \(\log n+O_p(1)\). These are statements about mass. They allow many more words of very small probability.

**Theorem 2.** If \(A_j=O(\rho^j)\) for \(0<\rho<1\), put
\[
                \eta=\frac{\log(1/\rho)}{\log(3/(r\rho^2))}.
\]
Then, uniformly in \(n\) and \(0<a\le1\),
\[
   \boxed{\qquad \Pr\{Z_n<a\}\le C a^\eta .\qquad}                  \tag{2}
\]
For every \(p>1-\eta\),
\[
      \sum_{|w|=n}\mu[w]^p\asymp_p n^{1-p},\qquad
              -\sum_{|w|=n}\mu[w]\log\mu[w]=\log n+O(1).          \tag{3}
\]
For almost every row, \(-\log\mu[V_n]=\log n+O(\log\log n)\). A power bound on the expected absolute error in ordinary block averages supplies an admissible \(\rho\) by [the block test](greedy_keys.md#1-an-ordinary-block-test).

## 1. Qualitative covering

Use the top-key law \(\pi\), the normalized lengths \(M_j=L_j/r^j\) and their \(L^1\) limit \(H\). A physical \(j\)-tile has the distribution of \(v_j(k)\) under \(M_j\pi\). The probability of crossing the right boundary of this tile in reading \(n\) sites from the mark is at most \((n-1)r^{-j}\) by cut intensity. For fixed \(\epsilon>0\), choose \(j=\lceil\log_r n\rceil+c\) with \(c\) a sufficiently large constant. The crossing probability is less than \(\epsilon/3\).

A fixed finite set \(F\) of atoms carries more than \(1-\epsilon/3\) of \(H\pi\). By (5) of [the key proof](greedy_keys.md) its \(M_j\pi\)-mass exceeds \(1-2\epsilon/3\) for large \(j\). Each \(k\in F\) has \(L_j(k)=O_k(r^j)\). Hence the \(n\)-windows inside these finitely many words give the desired \(O_\epsilon(n)\) cover. Enlarge the constant for any finitely many early lengths. To obtain the lower-tail statement in (1), the words of mass below \(a/n\) in this cover cost at most \(a C_\epsilon\), and the rest outside it cost at most \(\epsilon\). Conversely, at most \(n/a\) words have probability at least \(a/n\).

For the upper bound in (1), two equal words of length \(n\) at distance \(d>0\) require \(n<14d\) by the [bounded-power argument](macro_repeats.md#1-a-uniform-bound-on-powers). The argument holds in any bilateral smooth row, since at each step its run-length row also has no triple. Counting the density of starts gives \(\mu[w]\le14/n\).

Thus the Shannon entropy is at least \(\log n-\log14\). On the indicated cover the cost of identifying the word is at most \(\log(C_\epsilon n)\). On the exceptional portion it costs at most \(9\log n+O(1)\), by [the elementary count](log_spread.md#1-setup-and-scales) valid for all smooth rows. Add \(\log2\) to distinguish the two cases and then let \(\epsilon\) decrease. For \(p>1\) the upper estimate for the sum in (3) follows from the maximum mass and the lower from the cover at \(\epsilon=1/2\) by convexity. The Rényi entropy is the logarithm of this sum divided by \(1-p\).

## 2. Counting good words with a finite budget of colors

Assume exponential decay. Take \(t\ge1\), \(j\ge t\). Discard a key if there is a tie or a choice on the wrong side of \(3/2\) at any height \(i\) with \(t<i\le j\). The cost under \(H\pi\) is \(O(\rho^t)\) by (8) of the key theorem. Under \(M_j\pi\) it is still \(O(\rho^t)\) by (5) there. Discard also \(M_j>2M_t\), at cost at most
\[
              2 E_\pi |M_j-M_t|=O(\rho^t)
\]
under \(M_j\pi\). For every remaining key the first \(t\) colors and the seed specify all the way to \(j\), and \(L_j\le 2r^{j-t} L_t\). The sum of \(L_t\) over all \(2^{t+1}\) initial choices is \(2\cdot3^t\). Indeed at height one the sum is six. At every subsequent step, complementary outputs at the last color have common length and their digit sums add to three times this length. Summing their next two choices per word triples the total.

It follows that at most
\[
                           4 r^j(3/r)^t                            \tag{4}
\]
different length-\(n\) words are needed, up to probability \(O(\rho^t)+n r^{-j}\). When \(j\) would be smaller than \(t\), we must handle short windows too. We may increase \(\rho\) to \(1/r\) at the cost of a weaker exponent, or retain the original exponent by the argument below.

Take first \(j=\lceil\log_r(n\rho^{-t})\rceil\ge t\). The cover has size \(O(n(3/(r\rho))^t)\), so
\[
                   \Pr\{Z_n<a\}
             \ll \rho^t+a(3/(r\rho))^t .                           \tag{5}
\]
If \(j<t\), use every possible \(j\)-tile instead. There are at most \(2\cdot3^j\) available offsets over all the choices, and
\[
                 2\cdot3^j\le 2r^j(3/r)^t.
\]
In the degenerate case \(j=0\) the same bound holds. Only the boundary term \(n r^{-j}\) is lost. Thus (5) holds without restriction. Taking \(t\) within one of \(\log(1/a)/\log(3/(r\rho^2))\), with \(t\ge1\), proves (2).

## 3. Entropies and individual rows

For \(1-\eta<p<1\), use (2) to bound \(E Z_n^{p-1}\) uniformly by summing over dyadic intervals below one. The lower bound follows from \(Z_n\le14\). This proves (3) for these orders since
\[
         E Z_n^{p-1}=n^{p-1}\sum_{|w|=n}\mu[w]^p .
\]
The same tail estimate gives uniform integrability of \(\log Z_n\), proving the Shannon formula. Along \(n=2^k\), the probability of \(Z_n<k^{-2/\eta}\) is summable. For \(2^{k-1}<n\le2^k\), use \(\mu[V_n]\ge\mu[V_{2^k}]\). This proves the almost-sure statement together with (1).

The denominator in (2) involves the total length of **all** possible initial tiles. Counting each of their offsets allows for arbitrary internal dependence of the actual colors. A random independent color law is not needed.
