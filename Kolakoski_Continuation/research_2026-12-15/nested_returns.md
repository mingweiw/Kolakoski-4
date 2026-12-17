# Independent choices inside repeated lifts

16 December 2026 · Proposed proof for review

Here is a finite constraint on an entire family of distances between equal words. It applies without an infinite substitution. The key bound controls the **sum** of the errors over many heights. There is no factor equal to the number of heights on the right.

Use \(W=221121\ldots,\ S(n)=\sum_{j<n} W_j\), with integer cuts starting at zero. Fix a prefix of length \(N\), a real slope \(r\), and let
\[
        E(n)=S(n)-rn,\qquad C=\max_{0\le n\le N} E(n)-\min_{0\le n\le N} E(n).
\]
Let \(P_N(m)\) count distinct words of length \(m\) entirely in this prefix.

**Theorem 1.** Suppose \(m\ge4,\ t\ge1,\ H\ge 4t\) are integers, \(S^H(m)\le N\), and
\[
                        m\,|r-3/2|>C.
\]
Put \(k=\lfloor H/(2t)\rfloor\), \(J=\lfloor H/2\rfloor\). There is a set \(\mathcal P\) of positions carrying the same length-\(m\) word, within an interval of length at most \(m2^t\), with
\[
              |\mathcal P|\ \ge\
              \frac{(4/3)^t(m-2)+3-m}{P_N(m)}.                     \tag{1}
\]
Their expansions are identical through \(J\) integrations. Their starting cuts have the same parity through height \(J-1\). More strongly, for
\[
            d_j=\max_{p\in\mathcal P} E(S^j(p))-
                           \min_{p\in\mathcal P} E(S^j(p)),
\]
one has
\[
               \boxed{\qquad \sum_{j=0}^{J-1}d_j\le HC/k\le 4tC .\qquad}       \tag{2}
\]
For instance, fix \(p_0=\min\mathcal P\). The integer vectors
\[
                 x(p)=(S^j(p)-S^j(p_0))_{0\le j\le J}
\]
have distinct first coordinates, are even up to the last coordinate, and obey
\[
                 |x_{j+1}(p)-r x_j(p)|\le d_j .
\]
The bounds \(d_j\) work simultaneously for **all** differences of vectors.

### Proof

Any two identical length-\(m\) words must have identical integrations whenever both images fit in the prefix. Otherwise the two images are complementary of length at least \(m\). Their means add to 3, contradicting \(m|r-3/2|>C\). This also proves equality of the starting parities. Reapply the argument as lengths never decrease.

Start with the prefix of length \(m\). Integrate it \(t\) times, and inside the result choose a most frequent length-\(m\) word, keeping all its starts as options. Now repeat inside the \(t\)-fold expansion of this chosen word, for \(k\) steps of \(t\) integrations each in total. At every stage the parent word, its subsequent lifts and the list of options inside it are the same for every earlier path of choices. Indeed every image used here lies in the corresponding expansion of the initial prefix. A length \(a\) integrates to at least \(a+\lfloor a/3\rfloor\ge 2+(4/3)(a-2)\) by absence of triples. There are therefore at least \((4/3)^t(m-2)+3-m\) possible starts before grouping by the word there. Each chosen list satisfies (1).

For stage \(i=1,\ldots,k\), let \(d_{i,j}\) be the range across its options at height \(j\) above that stage, using one representative occurrence of the parent. This range is the same for any parent occurrence reached by the earlier choices. To see this, subtract \(E\) at the start of that parent expansion. What remains at a chosen cut is the sum of the digits up to the cut minus \(r\) times the distance, entirely internal to the common expanded word.

Fix a total height \(v\le H-1\) and make the choices for all \(i\le k\) with \(it\le v\). The prefix deviation up to the final cut is exactly the sum of those internal deviations at respective heights \(v-it\). Each summand depends on just its own choice. Hence the range, obtained by maximizing and minimizing separately, is
\[
                    \sum_{\substack{1\le i\le k\\it\le v}} d_{i,v-it}\le C.
\]
Overlapping copies of a chosen word cause no problem. We need the separate paths to exist, and every path gives a cut. Sum over \(v=0,\ldots,H-1\) and keep \(0\le j<J\) in each stage. Since \(kt+J\le H\), some stage has \(\sum_{j<J} d_{i,j}\le HC/k\). Its list is the desired \(\mathcal P\).

## 2. A rank bound from the same sum

The span of all the vectors \(x(p)\) over the rationals has dimension \(D\) satisfying
\[
              D\log 2\le \log(1+Dm2^t)+2\sqrt D\sum_{j<J}d_j.       \tag{3}
\]
In particular \(D=O(\log m+t+t^2 C^2)\), uniformly in \(H\).

Here is a proof for a general family of integer vectors with nonnegative initial entries at most \(m2^t\) and successive errors bounded by \(d_j\). Choose \(D\) independent vectors and add a uniformly random subset of them, obtaining \(Y\). Every subset gives a distinct sum, hence the entropy is \(D\log2\). The first coordinate costs at most \(\log(1+Dm2^t)\). To estimate the next cost let \(Z\) be the difference of two conditionally independent samples of \(Y_{j+1}\) given \(Y_0,\ldots,Y_j\). The conditional entropy of \(Y_{j+1}\) is at most the unconditional entropy of \(Z\), by additionally revealing the second sample to recover the first. Moreover
\[
             \mathbb E Z^2
                \le 2\operatorname{Var}(Y_{j+1}-rY_j)
                \le Dd_j^2/2.
\]
The first bound is total variance, and the second uses the independent fair choices. An integer random variable with second moment \(\sigma^2>0\) has entropy at most
\[
    u\sigma^2+\log\sum_{a\in\mathbb Z}e^{-u a^2}
          \le u\sigma^2+2/u\qquad(u>0).
\]
Indeed compare with the normalized exponential weights and use \(\sum_{a\ge1}e^{-u a^2}\le 1/(e^u-1)\). Set \(u=\sqrt2/\sigma\). This gives a cost at most \(2\sqrt D\,d_j\), including the zero-variance case by inspection. Sum the costs to get (3).

## 3. Consequences for fitting a slope

For \(r\ne q=3/2\) take \(m=\max(4,\lfloor C/|r-q|\rfloor+1)\), \(t=\lceil 50\log(m+1)\rceil\). By the elementary count \(P_N(m)=O(m^9)\) from [the spread proof](log_spread.md), (1) gives at least \(m^5\) choices for sufficiently large \(m\). Each initial displacement is at most \(m^{O(1)}\).

On any subsequence on which \(C=o(\log\log N)\) for the best slope, [the separation estimate](reciprocal.md), §1, gives \(\log m\le\exp(O(C+1))=(\log N)^{o(1)}\), and \(m\to\infty\). Thus \(H=\lfloor(\log_2 N)/2\rfloor\) is admissible. There must be many distances with
\[
          J\asymp\log N,\qquad
          \log(1+x_0)+\sum_{j<J}|x_{j+1}-r x_j|
                  \ \le\ O((1+C)\log m)=(\log N)^{o(1)} .
\]
Even the dimension in (3) is at most \((\log N)^{o(1)}\). Taking \(t/\log m\to\infty\) slowly gives larger lists, retaining the last two subpower bounds.

A small span of many trajectories by itself gives no bound of the same size on the span of **their shifts**. The [reciprocal obstruction](reciprocal.md) gets around this distinction in a different family with smaller individual errors at every step. The present conclusion gives a bound on the sum, including the early steps. Combining both properties at a single short starting distance remains a question.

The [finite verifier](verify_nested.py) tests the range calculation on the actual integrations of \(W\), including examples obtained by grouping identical whole lifts directly. This last form of the calculation does not need a hypothesis on the slope.
