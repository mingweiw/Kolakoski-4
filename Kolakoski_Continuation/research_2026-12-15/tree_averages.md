# Expansion along a random maximal orbit

16 December 2026 · Proposed proof for review

Consider the binary tree of [maximal color lists](rotation_trees.md). In each pair the first bit is free. The second is the first bit xor a label at the vertex of earlier free choices. Write \(\mathcal T_f^{[j]}\) for its \(2^j\) lists of length \(2j\). For this note take **independent fair labels**. This is precisely the [maximal set of a Haar decoder](tree_conditioning.md) conditional on the two required parities.

Fix any nonempty word \(U\) on \(1,2\). Use each list in \(\mathcal T_f^{[j]}\) to integrate \(U\) through \(2j\) rows, in order, reading bits \(0,1\) as colors \(1,2\). Keep the resulting \(2^j\) words with multiplicities. Let \(N_j,D_j\) be the sums of their lengths and their excesses of twos over ones. The sampling rule below gives each **site** in this collection equal weight.

**Theorem 1.** Almost surely
\[
            N_j/(9/2)^j\longrightarrow Z\in(0,\infty),
       \qquad |D_j|/N_j=O(e^{-\delta j})                            \tag{1}
\]
for a constant \(\delta>0\). The length convergence is exponential too. For fair labels \(E Z=2 A(U)/3\), where \(A\) is digit sum. All positive and negative moments of \(Z\) are finite.

**Theorem 2.** Count a key at height \(h\) once per whole \(h\)-tile in the collection. It consists of its seed \(a\) and the \(h\) entering colors \(\omega\). Denote its count by \(C_{j,h}(a,\omega)\). Almost surely, for some \(\delta>0\),
\[
        \max_{0\le h\le 2\lfloor0.49998 j\rfloor}
        \max_{a,\omega}\left|\frac{2\cdot3^h C_{j,h}(a,\omega)}{N_j}-1\right|
                                 =O(e^{-\delta j}).                 \tag{2}
\]
A [word version](tree_windows.md) gives uniform relative estimates for all smooth words up to the same height, including rare ones.

One may prescribe any **fixed finite number of infinite rays** in advance, forcing the required labels along them and leaving the rest independent. The prescriptions must agree wherever they use a common vertex. Both theorems still hold, including the moment finiteness, with the formula for the expectation asserted only for the completely fair case. In particular one may require both constant color lists to survive. None of the statements selects an individual output word for a frequency conclusion.

## 1. Pairing the two children

For any current word \(v\) and label \(b\), the two child words are
\[
                I_{1+b}I_1(v),\qquad I_{2-b}I_2(v).
\]
Their lengths sum to \(3 A(v)\). Their combined excess is
\[
          (-1)^b Q(v),\qquad
          Q(v)=\sum_{\substack{p<|v|\\v_p=1}}(-1)^{\#_2(v[0:p])}.
\]
Indeed the first two integrals are complementary. Integrating each again with opposite starting colors gives a signed alternating sum of their digit differences. Contributions from double runs cancel, giving this formula as in [the odd-circle identity](odd_circles.md). No condition on the parity of \(v\) is needed.

Write \(v_u\) for the word belonging to the free prefix \(u\) of length \(m\). Consequently
\[
      N_{m+1}=\tfrac92 N_m+\tfrac32 D_m,\qquad
      D_{m+1}=\sum_{|u|=m}(-1)^{f(u)} Q(v_u).                       \tag{3}
\]
In particular \(N_{m+1}\) is known before revealing the labels in generation \(m\).

For the deterministic case \(U=1,\ \mathcal T_f=T(g_1)\), the \(2^j\) entering lists encountered in reading \(2^j\) copies of 1 starting at all ones are exactly the indicated set, by transitivity. The outputs in that order concatenate to the odd circle \(w_j\). Thus \(N_j=n_j\) and \(D_j=d_j\) there. The labels in that example are prescribed by the decoder and cannot be treated as independent.

## 2. No single branch is large

Use the [uniform length bounds](growth.md) \(l A_-^k\le L_k(2)\le u A_+^k\) at every entering list. Here we may take
\[
       A_-=1.499984389662743,\qquad A_+=1.500015600271525,\qquad
       \theta=2(A_-/A_+)^2>1.9999.
\]
At depth \(2m\) a seed 1 is dominated by seed 2 with the same input colors. Also, for each position in \(U\), half the lists expand it first into one or two copies of the digit 2 since the first choice is free. This supplies the lower bound from that point on, even for a singleton \(U\). For some uniform \(c,C>0\) and \(m\ge1\),
\[
  N_m\ge c|U|(2A_-^2)^m,\qquad
  M_m:=\max_{|u|=m}|v_u|\le C|U|A_+^{2m},\qquad
  M_m/N_m\le C\theta^{-m}.                                         \tag{4}
\]
An elementary version uses \(A_-=4/3,\ A_+=5/3\). The length \(L\) of a word without triples gives a next length between \((4L-2)/3\) and \((5L+2)/3\). Starting from seed 2 one has length at least three after a bounded number of integrations, so iteration about the lower fixed point 2 gives the lower bound. These elementary constants give \(\theta=32/25>1\), sufficient for Theorem 1 and a smaller growing range in Theorem 2.

## 3. Length and imbalance

Condition on all labels above generation \(m\). The unprescribed terms in (3) are independent centered signs times known coefficients and \(\sum_u Q(v_u)^2\le M_m N_m\). At most \(k\) terms are prescribed when \(k\) rays have been fixed. Their combined absolute value is at most \(k M_m\). By the exponential bound for independent signs and \(N_{m+1}\ge3N_m\),
\[
  \Pr\big\{|D_{m+1}|/N_{m+1}>\epsilon+Ck\theta^{-m}
                           \mid\text{earlier labels}\big\}
             \le 2\exp(-c\epsilon^2\theta^m).                       \tag{5}
\]
Taking \(\epsilon=e^{-\delta m}\) for small enough \(\delta>0\) proves the second assertion of (1) by summability. Now
\[
       \frac{N_{m+1}/(9/2)^{m+1}}{N_m/(9/2)^m}=1+D_m/(3N_m)
\]
lies in \([2/3,4/3]\). The absolute logarithms of these ratios have an exponentially small tail sum almost surely. This gives the first assertion and its rate.

For moment finiteness put \(X_m=|D_{m+1}|/N_{m+1}\). Equation (5) gives a uniform bound on \(E\exp(t\theta^{m/2} X_m)\) for each fixed \(t>0\), by integrating the Gaussian tail. With weights proportional to \(\theta^{-m/2}\), Jensen's inequality gives \(E\exp(t\sum_m X_m)<\infty\) for every \(t>0\). The absolute logarithms above are bounded by a constant times the corresponding imbalance ratios. This bounds all moments of the supremum of the normalized lengths and of their reciprocals. In the fair case the normalized lengths starting at \(j=1\) are a martingale for the information through generation \(j-2\), by (3). Uniform integrability gives \(EZ=N_1/(9/2)=2A(U)/3\).

## 4. Counting every key at once

Let \(r=\lfloor\alpha j\rfloor\), \(m=j-r\), with
\[
            0<\alpha<\frac{\log\theta}{\log(2\theta)}.              \tag{6}
\]
Take \(h=2r\). Conditional on the collection at generation \(m\) and the earlier labels, fix a seed \(a\) and suffix list \(\omega\) of this length. Each current branch \(u\) contributes some \(Y_u\) to its count. For a particular position \(p\) in \(v_u\), just one starting list would give entering colors \(\omega\) at \(p\), by invertibility of the move through \(v_u[0:p]\). Thus \(0\le Y_u\le |v_u|\). The required list belongs to a fair subtree with probability \(2^{-r}\). The random variables \(Y_u\) for different \(u\) are independent, even though the positions within a branch can be highly dependent.

Write \(N_{m,a}\) for the count of digit \(a\) across the current collection. In the fair case the conditional mean of the sum is \(\mu=2^{-r}N_{m,a}\). In the prescribed case discard at most \(k\) branches with prescribed descendants. The error in the sum or its mean is at most \(kM_m\). The sum of conditional variances of the remaining branches is at most \(M_m\mu\).

On \(N_{m,a}\ge N_m/4\), Bernstein's inequality at tolerance \(\epsilon\mu\), \(0<\epsilon<1\), gives a conditional failure probability at most
\[
                  2\exp\big(-c\epsilon^2\theta^m 2^{-r}\big)         \tag{7}
\]
apart from the stated deterministic error. That error divided by \(\mu\) is \(O(k2^r\theta^{-m})\). The exceptional case of a small \(N_{m,a}\) is controlled by (5). By (6), \(\theta^m 2^{-r}\) grows exponentially in \(j\). We may therefore take \(\epsilon=e^{-\delta j}\) with \(\delta>0\) sufficiently small and sum the probabilities even after a union bound over \(2\cdot4^r\) keys. By (5) the values \(N_{m,a}\) are \(N_m(1+O(e^{-\delta j}))/2\) for both seeds. This proves a common relative estimate on all counts.

The sum of the lengths over one copy of each height-\(h\) key is \(2\cdot 3^h\). Weight the estimates by these lengths and add to obtain the stated normalization \(N_j/(2\cdot3^h)\). Projecting a complete set of keys to height \(h-1\) gives three copies of each shorter key. Indeed both seeds and both first colors give three copies of either first output digit, and transport of the remaining colors to a chosen site is a permutation. The same relative errors therefore work at all smaller heights. Finally \(\alpha=0.49998\) satisfies (6) since \((1.9999)^{25001}>2^{24999}\). This proves (2).

The [checks](verify_tree_averages.py) include the elementary and height-33 arithmetic, the pairing and projection identities and an exhaustive small comparison with the actual odd circles. The measure-one assertions follow from the probability argument.
