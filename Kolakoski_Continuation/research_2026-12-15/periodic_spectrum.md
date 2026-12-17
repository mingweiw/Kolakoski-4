# Cyclic factors and the precise positions of the fair colors

16 December 2026 · Proposed proof for review

Use the [periodic balance setting](periodic_balance.md). Let \(y_i\) be rows of digits 1 and 2, each integrated to the next one, and suppose all interval errors from the respective means \(r_i\) are bounded by a common constant \(C\). Use a periodic family of horizontal laws \(\mu_i\) as constructed there, with
\[
       r_{i+t}=r_i,\qquad \mu_{i+t}=\mu_i,\qquad
       D\mu_{i+1}=\mu_i,\qquad
       \Lambda=\prod_{0\le i<t}r_i=a/b>1
\]
in lowest terms. Here \(D\) takes run lengths at a typical run start. The preceding theorem gives rational \(r_i\) and \(b=2^k\).

Decompose horizontally into ergodic probabilities. We may take a random two-sided chain of them \(e_i,\ i\in\mathbb Z\), with \(De_{i+1}=e_i\), marginal at time \(i\) the ergodic decomposition of \(\mu_i\), and distribution stationary under translation by \(t\). Indeed the differentiated component has the indicated mean \(r_i\) almost surely, so the start intensity \(1/r_i\) is the same for all components. The derivative thus takes the decomposition exactly to the preceding one. Taking the last component in any finite time interval and differentiating back gives consistent finite distributions.

Call an integration at \(i\) **fair** if the orientation conditional on the entire parent row is fair in the ergodic law \(e_{i+1}\) at a run start. The laws on the chain are held fixed in this definition. A mixture of two complementary orientations might be fair before this conditioning.

**Theorem.** Almost surely the following hold simultaneously at every time.

* Each \(e_i\) has a measurable cyclic factor of order \(a^n\) for every \(n\ge1\).
* There are **exactly \(k\) fair integrations per period**. At all other steps the parent row determines the color almost surely.
* If \(k>0\), write \(v_j=v_2(r_j)\) for the exponent of 2 in the rational mean. The greatest integer \(d_i\) for which \(e_i\) has a cyclic factor of order \(2^{d_i}\) is finite and determined by
\[
              d_i=1+\max_{1\le m\le t}\sum_{\ell=1}^m v_{i-\ell}.   \tag{1}
\]
The fair indices are exactly the zeros of this list. At each such index \(i\), necessarily \(v_i\ge0,\ r_{i+1}=3/2\). If \(v_i>0\), also \(r_{i+2}=3/2\).

In particular, the restriction by the count of transitions in the earlier theorem can be refined to a test using the order and the reduced fractions of the slopes. For an application to the classical word see [stationarity at repeated cuts](cut_stationarity.md).

## 1. Transfer of horizontal frequencies

For the ordinary shift \(T\) in component \(e_i\), let \(G_i\subseteq\mathbb R\) consist of the additive eigenfrequencies, so \(\alpha\in G_i\) if there is a measurable unit-modulus function \(f\) with \(f(Ty)=e^{2\pi\mathrm i\alpha}f(y)\) almost surely. This is an additive subgroup containing the integers. An eigenfrequency \(1/m\) is equivalent to a factor of rotation by 1 modulo \(m\), since \(f^m\) is constant by ergodicity.

At starts in \(e_{i+1}\), the return map acts on the parent and the entering color by shifting the parent and flipping the color. If \(1/2\in G_i\) the system splits into two invariant graphs and ergodicity selects one. Otherwise the fair product is ergodic and is the only lift. Indeed the difference of the two conditional color probabilities changes sign under \(T\), and the same even and odd splitting tests invariant functions under the product law. Thus a step is fair exactly when \(1/2\notin G_i\), and also exactly when \(e_{i+1}\) is invariant under complement. In either case the additive frequencies at the starts are
\[
                              G_i+\tfrac12\mathbb Z .
\]
For the graph this is just \(G_i\). For the product split an eigenfunction into its parts even and odd under exchange of the colors.

The time from one start to the next is the parent digit \(y_0\). Its difference from \(r_i\) is a bounded measurable coboundary. Indeed, set \(R_y(0)=0,\ R_y(n+1)-R_y(n)=y_n-r_i\), and \(f(y)=\inf_{n\in\mathbb Z}R_y(n)\). Then \(y_0=r_i+f(y)-f(Ty)\). Restricting an eigenfunction on the child to the starts, and removing the phase from this transfer, gives the exact identity
\[
                           r_i G_{i+1}=G_i+\tfrac12\mathbb Z .       \tag{2}
\]
For the converse, multiply a start eigenfunction of frequency \(r_i\alpha\) by \(\exp(-2\pi\mathrm i\alpha f(y))\) and extend it along each run by the site phases \(\exp(2\pi\mathrm i\alpha j)\). The last-to-first transition follows from the coboundary.

For a prime \(p\) define \(d_i(p)=\sup\{d\ge0:p^{-d}\in G_i,\ d\in\mathbb Z\}\), allowing infinity. These are measurable in the component. For instance the projection on a fixed frequency is tested on a countable dense set of cylinder functions by the mean ergodic theorem with a phase. From (2),
\[
             d_{i+1}(p)=\max(d_i(p),{\bf1}_{p=2})+v_p(r_i).         \tag{3}
\]
To check the arithmetic, every rational element of an additive group containing \(\mathbb Z\) supplies the inverse of its reduced denominator by Bézout's identity. Thus the greatest denominator exponent changes by exactly the indicated amount upon division by \(r_i\). Both groups in (2) after the corresponding rescaling contain the integers as needed.

For \(p\mid a\), a finite \(d_i(p)\) would grow by at least \(v_p(a)>0\) every \(t\) steps. It cannot have a stationary distribution on the finite values, since the finite-value event is preserved in both directions and the marginal would eventually give zero mass to each bounded interval. Thus \(d_i(p)=\infty\) almost surely. Combining the finitely many primes proves the first assertion.

## 2. An upper bound on the number of fair choices

Use \(d_i=d_i(2)\), and \(s_i={\bf1}_{d_i=0}\), the fair indicator. On the invariant event of finite \(d_i\), (3) gives
\[
                   d_{i+t}-d_i=v_2(\Lambda)+\sum_{j=i}^{i+t-1}s_j .
\]
The increment is bounded. Its expectation conditional on this event, when the event has positive mass, is zero by stationarity. To allow infinite means first truncate both variables at the same high level, then use dominated convergence on their difference. On the infinite-value event all \(s_j\) vanish. Consequently
\[
                        \mathbb E\sum_{j=0}^{t-1}s_j\le k .         \tag{4}
\]
When \(k=0\) this already proves the count. For \(k>0\) we must rule out the infinite-value event. The next information bound supplies precisely what is needed.

## 3. The reverse count by predicting the orientations

Use \(H=th\) integrations and the cost lemma of [the periodic balance proof](periodic_balance.md). We give the details needed for the change of conditioning. Sample the chain and then the bottom component \(e_H\) at an \(H\)-cut. In this notation it is the **row** which is sampled from the prescribed component conditional on a cut. The induced chain of marks has the same intensities \(1/P_i\) on each row \(i\), with \(P_i=\prod_{j<i}r_j\). The distribution is unchanged by moving to any other fixed top index \(n\). At row \(i\), the parent and its entering color have the ergodic start law from \(e_{i+1}\), conditioned on an \(i\)-cut in that parent. Averaging over chains gives the original periodic law at these cuts.

Take \(B=b^h\) consecutive top starts and the expanded intervals \(I_i(n)\) of \(L\) letters from each start. The integer offset records \(z_i\) in the cost lemma have arbitrarily small total entropy per step on average, conditional on the chain and the realized rows, when \(L\) is large. Indeed their average probability of being nonzero tends to zero under precisely the marginal just described. Use concavity as in that lemma. All entropy here is in bits, and once the chain and rows are fixed the only random variable is the uniform index \(n\).

At a fair step spend one bit. At any other step, conditional on the ergodic chain, predict the orientation at an ordinary parent site by seeing \(R\) letters to either side in the parent row. Use the most likely color in that cylinder of the start law. Its error \(p_R(e_{i+1})\) tends to zero on the graph steps by martingale convergence. Put the error equal to zero at fair steps. The averages over the chain tend to zero uniformly in \(i\) since the marginals are periodic.

To make a prediction at the beginning of \(I_i(n)\), take the majority of the predictions on its sites with both collars present, transporting each prediction back by alternating the color. Use a fixed tie convention. The word in \(I_i(n)\) suffices for this rule. For \(L\) large relative to \(R,C\), this interval has length at least \(P_iL/2\), by the interval estimate in the cost lemma. A wrong majority requires at least \(P_i L/8\) individual errors. Under the ordinary start law on the parent, a site belongs to at most \(L\) such intervals beginning at \(i\)-cuts. As these cuts have intensity \(1/P_i\), the probability of a wrong majority at a sampled cut is at most \(8p_R(e_{i+1})\). This avoids multiplying a small error by an unbounded inverse cut density.

Record a correction bit on graph steps. Its entropy cost, averaged over the chain, realized hierarchy and steps, tends to zero by concavity of binary entropy, choosing \(R\) and then \(L\) large. The record comprising the raw word, all the offsets and the indicated color data determines the words at every height. Take the offset resolution \(\epsilon\) smaller than the reciprocal of each slope denominator. Equal records therefore imply the exact relations \(d'_{i+1}=r_i d'_i\) for the displacements \(d'_i\) between the two starts. It follows that \(b^h\mid d'_0\), proving injectivity on these \(B\) starts. For any \(\eta>0\), with \(L\) fixed sufficiently large and all \(h\),
\[
               kh\le L+h\,\mathbb E\sum_{i=0}^{t-1}s_i+\eta th .
\]
First send \(h\to\infty\), then \(\eta\downarrow0\). This reverses (4). If \(k>0\), the finite-value event must have full probability, as its conditional mean count is exactly \(k\).

## 4. The deterministic schedule

For \(k>0\), unwind (3) backwards through \(lt\) steps. The initial term is \(d_{i-lt}-lk\), which tends to minus infinity in probability by stationarity and finiteness. All the terms from the intervening maxima have maximum equal to the right side of (1), since every additional whole period subtracts \(k\). Thus \(d_i\) equals (1) almost surely. Summing (3) round the period gives exactly \(k\) zeros.

At a zero, \(e_{i+1}\) is complement invariant and \(r_{i+1}=3/2\). From (3), \(d_{i+2}\ge0\) alone need not force \(d_{i+1}\ge1\), but bounded discrepancy in row \(i+1\) does. Its digit is cohomologous to \(3/2\), so the exponential of the transfer in §1 supplies a period-two factor. Hence \(d_{i+1}=1+v_i\ge1\).

If \(v_i>0\), the symmetric row \(i+1\) has a cyclic factor of order four. Complement commutes with shift and acts on this factor by adding a constant, since the difference of a factor coordinate and its complemented value is invariant. This constant is 0 or 2 by squaring the complement. The parity factor is therefore unchanged by complement. The graph lift to row \(i+2\) uses precisely this parity up to a constant, by ergodicity. Pairing a row and its complement with the same entering color, the sum of their two signed output imbalances over \(m\) complete runs is bounded by 3, by the alternating sum of the constant digit sum 3. Both output lengths are at least \(m\) and the two outputs have the same limiting mean \(r_{i+2}\). This forces \(r_{i+2}=3/2\).

The [cylinder calculation](periodic_cylinders.md) identifies a growth exponent from this count. None of these statements assumes that all ergodic laws of the classical language form a finite set.
