# How much does the endpoint tell us about the path?

17 December 2026 · Proposed proof for review

Fix a marked site \(i\) of any two-sided smooth row. Let \(S(i)\) be the start of the run produced by its digit under integration, and \(P(i)=S(i)-1\). Use successive maps in order when writing powers. Take \(n\) independently fair integration colors \(f\), specified at the **ordinary** cuts \(i,S(i),\ldots,S^{n-1}(i)\). Once the column is set, start a walk at \(i\) and choose either \(S\) or \(P\) independently and fairly at each step. Write \(X\) for the final position **relative to** \(S^n(i)\) and
\[
                  p_n^f(x)=\Pr\{X=x\mid f\}=2^{-n}m_f(x),
\]
where \(m_f(x)\) counts paths. There is no randomness in the column conditional on the starting row and \(f\).

**Theorem 1.** Let \(h\) be the [six-state entropy rate](walk_law.md), and \(\beta=h-\log2\). In natural logarithms
\[
 \begin{aligned}
             0.3706459&<\beta<0.3706536,\\
                  H(X\mid f)&=n\beta+O(1).
 \end{aligned}                                                       \tag{1}
\]
For every \(\epsilon>0\), the joint probability that
\[
                     |-\log p_n^f(X)-n\beta|>\epsilon n
\]
is exponentially small. Almost every infinite list of fair colors has the following property. For all sufficiently large \(n\) the exceptional path probability is exponentially small, and \(H(p_n^f)/n\to\beta\). In particular on almost every path for such a list
\[
             \frac1n \log m_f(X)\longrightarrow \log2-\beta .
\]
The centered information divided by \(\sqrt n\) also has a nondegenerate normal limit **under joint sampling** of colors and sides.

In bits this means the endpoint reveals about \(0.535\) of the one bit spent per step once the column is known. The remaining choices concern distinctions between paths that merged. See the later [uniform bounds](walk_limits.md) for all fixed columns. The estimate for typical color lists makes no assertion for the particular lists in \(W=22112122\ldots\).

## 1. Two descriptions of the outcome

The full profile \(m_f\) is independent of the starting row. The reachable interval is \([P^n(i),S^n(i)]\), ends included. The word on it with the right endpoint excluded starts empty at level zero. To update, integrate that word, using the color at the **right** cut to fix the orientation, then add a single letter at the left of color opposite the first run. For the weights, each site sends its count to two consecutive sites. The starts of these pairs differ by the letters of that word. This proves the assertion by induction and is the update in the [walk proof](cut_walk.md).

For a given path of sides, replacing the ordinary entering colors by colors \(c\) at the actually visited runs is a triangular bijection. Each flip is decided by the previous levels. Thus the two experiments, prescribing \(f\) independently of the sides or prescribing \(c\) independently of them, have the same joint law after changing coordinates. In particular we can take the starting ray with the stationary law \(\nu\) of the [preceding paper](walk_law.md), extending it to a row. The forward profile and its probabilities are unchanged. The terminal ray now has law \(\nu\) as well. Only a finite prefix of the starting ray is needed below.

Compare the records
\[
         Y=(f,X),\qquad A=(\text{terminal digit},T_1,\ldots,T_n).
\]
In \(A\) the trits are obtained by repeatedly taking the largest possible parent. This record gives exactly the [shifted address](stopping_test.md), consisting of the ordinary key at a top index \(p\) and the offset from \(P^n(p)\). The key is the digit at \(p\) and the colors at the successive **ordinary** cuts from \(p\). For a direct conversion, the trits determine the digits, sides and colors along the chosen ancestry. Relative to its current site, keep the word up to the ordinary cut from \(p\), excluding that cut. It starts empty. Its length gives the color flip from the chosen site to the ordinary cut. Integrate it and prepend the single guard for side one. At the end its length gives the displacement from \(S^n(p)\). The distance from \(P^n(p)\) to \(S^n(p)\) is known from the colors alone by the same update with all sides one. Conversely the key fixes the entire shifted tile and its subdivision.

**At most seven choices in either direction.** Here are the details.

* Given \(Y\), supply the first three digits of the starting ray. There are six possibilities. The greedy ancestor is one of \(i,i+1,i+2\). A larger one cannot reach this endpoint since sites at distance at least three remain separated, and a smaller one cannot be the largest ancestor. The supplied digits give all three keys, by integrating from \(i\). They also give their ordered shifted tiles and the offset of the observed site, hence \(A\).
* Given \(A\), supply the word \(v\) from \(i\) to just before \(p\). There are at most \(1+2+4=7\) choices. The ordinary colors at \(p\) are known. At each step flip that color according to the length of the current version of \(v\) to get the entering color at the other end. Integrate \(v\) using it. This recovers \(f\) and the distance between the two final ordinary cuts. Thus \(X\) is fixed.

It follows that the entropies of \(Y\) and \(A\) differ by at most \(\log7\). Since \(H(A)=nh+O(1)\) and \(H(Y)=n\log2+H(X\mid f)\), this proves (1).

There is also a useful comparison of the observed probabilities. Write \(I(U)=-\log\Pr\{U\}\) evaluated at the observed value. For any two jointly sampled records with at most \(d\) choices of either given the other,
\[
                    \Pr\{|I(U)-I(V)|>t\}\le 2d e^{-t}.               \tag{2}
\]
For instance \(I(U)-I(V)\le-\log\Pr\{U\mid V\}\), and at most \(d\) possible values have to be counted at each \(V\). For the corresponding sums of \(s\)-th powers of probabilities at any \(s>0\) the ratio is between \(d^{-|1-s|}\) and \(d^{|1-s|}\). Apply convexity or concavity to the splitting from each marginal to the joint distribution. The two-sided conclusion uses that both comparisons with the joint sum are in the same direction.

## 2. Independent pieces

Write \(q(w)=eM_wp/(16\cdot4^{|w|})\) for the probability of a trit word, summing over the independent digit. Start at hidden state 1. Read through the first occurrence of \(0202\), then begin a fresh search, using none of the completed piece. Every such occurrence puts the state back at 1. The successive pieces are independent with identical distribution. Their lengths \(L\) have exponential tails. Indeed, from every hidden state the probability of seeing the pattern after three preliminary trits is bounded below by a positive constant, by positivity of the three-step transition matrix. Test disjoint groups of seven.

If the first piece is \(w\), its information is \(R=-\log q(w)\). On completion of a piece the word probabilities factor exactly. On an unfinished piece of length \(k\) the remaining information lies between 0 and \(k\log4\) since \(q(v)\ge4^{-k}\) for every word \(v\) of that length. In particular \(R\le L\log4\). By the strong law and the entropy theorem
\[
                   h=\frac{E R}{E L}.
\]
For example, the maximum length among the first \(n+1\) pieces is \(O(\log n)\) almost surely, so an unfinished piece does not affect this limit.

The centered increments \(R-hL\) are independent over successive pieces, have mean zero and have exponential moments near zero. For either sign, an exponential Markov bound gives probability \(O(e^{-c_\epsilon n})\) of exceeding \(\epsilon n\) in the corresponding signed sum at any of the first \(n\) partial sums. In detail, choose the exponential parameter \(\delta>0\) small enough that the log moment is at most \(\delta\epsilon/2\), and sum the resulting bounds over the \(n\) possible indices. The probability of any piece of length above \(\epsilon n\) among the first \(n+1\) is exponentially small too. This proves exponential concentration for the trit information, hence for \(I(A)\) and by (2) for \(I(Y)=n\log2-\log p_n^f(X)\).

For almost every infinite \(f\), conditional error probabilities are eventually at most the square roots of the joint bounds. Apply Markov's inequality and Borel–Cantelli for each positive rational tolerance. This proves the conditional assertion and gives the entropy limit by \(0\le-\log p_n^f(X)\le n\log2\).

For the normal limit the variance per step is
\[
                    \sigma^2=\frac{E(R-hL)^2}{E L}>0 .
\]
The two possible first pieces \(00202\) and \(10202\) have the same length and probabilities \(2/4^5\) and \(1/4^5\). For the limit theorem first sum the centered increments through \(\lfloor n/E L\rfloor\). The number of completed pieces differs from this index by \(o(n)\) almost surely. By the maximal inequality for centered independent sums in both directions over a window of \(\delta n\) indices, the change divided by \(\sqrt n\) tends to zero in probability on sending \(\delta\) to zero. The residual and the error in (2) divided by \(\sqrt n\) tend to zero too. The ordinary central limit theorem now gives
\[
                   \frac{-\log p_n^f(X)-n\beta}{\sqrt n}
                                \ \Longrightarrow\ {\cal N}(0,\sigma^2).
\]

## 3. Extreme probabilities and the cost of specifying a tile

Let \(F_1=F_2=1\) be the Fibonacci numbers. For every \(n\ge1\)
\[
       \frac{F_{n+1}}{2\cdot4^n}
            \le\max_A \nu[A]\le\frac{3F_{n+1}}{2\cdot4^n}.             \tag{3}
\]
In fact, for a fixed address with top digit \(d\), condition on the possible word \(vd\) at the starting ray as in §1. For this choice of \(v\) at most one \(f,X\) is possible and at most \(F_{n+1}\) paths lead there by the [sharp path bound](walk_words.md). For each of the three possible lengths of \(v\) the probabilities of \(vd\) sum to \(1/2\) by complementation. This proves the upper bound. For the lower one use the single-start construction of that bound. The greedy top ancestor in the construction is the starting site itself, with digit 2. Given this digit and the prescribed colors, all the paths to that endpoint specify the same address. Indeed the endpoint is in the shifted tile of this digit and the construction of that tile depends only on its key. The profile is independent of the remaining letters. This gives the lower bound since the starting digit has probability \(1/2\).

If only the shifted tile key \(K_n\) in this address is specified, the same argument fixes \(f\) but allows every path. Thus
\[
               \max_k \nu\{K_n=k\}\le 3\cdot 2^{-n-1}.
\]
There are \(2^{n+1}\) possible keys. Their entropy is \((n+1)\log2+O(1)\) and their information divided by \(n\) tends to \(\log2\) almost surely, since the keys of probability below \(2^{-n}e^{-\epsilon n}\) together have mass at most \(2e^{-\epsilon n}\). The conditional information of the offset given its key therefore has almost sure rate \(\beta\).

See [simultaneous walks](walk_pressure.md) for the moments of the same profiles, including a finite matrix for every positive integer order. None of these results makes independent entering colors a valid replacement for the prescribed word in the ordinary density problem.
