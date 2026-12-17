# A change test using all smooth words

17 December 2026 · Proposed proof for review

Let \(\mathcal L_n\) consist of **all** smooth words of length \(n\). In the [complexity theorem](complexity.md) their number is \(P(n)=n^{1+d+o(1)}\), with \(d\ge d_0=\log_q2\) and \(q=3/2\). For \(s>d\), give each nonempty smooth word \(w\) probability proportional to \(|w|^{-s-2}\). Choose a uniform site of the word and observe whether it differs from its successor, reading cyclically. Denote the probability of a change by \(c_s\).

**Theorem 1.** Write \(b=2q^{-d}\). Then
\[
 \boxed{\displaystyle
      q\liminf_{s\downarrow d}c_s-1\ \ge\
             \frac{(1-b)^2}{8b(d+2)}\ \ge\ 0.}                    \tag{1}
\]
In particular, a subsequential limit \(2/3\) forces the minimal exponent \(1+\log_q 2\). The [companion proof](bulk_windows.md) shows that along the same sequence of parameters **all** fixed window probabilities converge to the canonical values, with a growing-window version.

There is also a test that does not require choosing \(s\) or knowing the critical value in advance. Write \(c(n)\) for the change probability for a uniform word in \(\mathcal L_n\), followed by a uniform site. Then
\[
                  \limsup_{n\to\infty}c(n)\le 2/3
                  \quad\Longrightarrow\quad d=d_0 .
\]
Indeed \(c_s\) is a mixture of these \(c(n)\)'s in which every bounded set of lengths has vanishing probability in the limit. This remains true if one counts adjacent pairs only within the word. These are statements about the full language. The ordinary density of the distinguished sequence \(122112122\ldots\) remains open.

## 1. The two boundary terms

Call a word right special if both one-digit continuations are allowed. Write \(\mathcal R_n\) for these words, and \(\mathcal B_n\) for the strong words, those admitting all four pairs of enclosing digits. The subscript is the **length**, regardless of derivative height. Use the following laws on nonempty words.

| Set | Weight per word | Normalizer | Cyclic window law |
|---|---:|---:|---:|
| All smooth | \(n^{-s-2}\) | \(Z_L\) | \(\mu\) |
| Right special | \(n^{-s-1}\) | \(Z_R\) | \(\eta\) |
| Strong | \(n^{-s}\) | \(Z_B\) | \(\beta\) |

Let \(\pi\) denote the law of the **first** window of the right-special sample. The laws depend on \(s\) and window length \(k\). Read short words periodically. Reversal of a law is denoted by a check, as in \(\check\pi\). For fixed \(k\) we have
\[
\begin{aligned}
          Z_B&=s Z_R+O(1),& Z_R&=(s+1)Z_L+O(1),\\
          (s+1)\eta&=s\beta+\pi+O_k(1/Z_B),\\
          (s+2)\mu&=s\beta+\pi+\check\pi+O_k(1/Z_B).
\end{aligned}                                                       \tag{2}
\]
Errors for laws are in total variation. In particular two boundaries contribute to the change statistic, even as typical word lengths go to infinity.

Here are the counting details. A right-special word has either one or two left extensions which are right special. Their number is \(1+\mathbf 1_{\mathcal B}\) by the [extension identity](complexity.md), since there are no negative bispecial contributions. Every nonempty right-special word has a right-special suffix one letter shorter. Thus the two first differences of cardinalities from \(\mathcal L\) to \(\mathcal R\), and from \(\mathcal R\) to \(\mathcal B\), are exact.

For any set of \(k\)-digit windows, let \(F_A(n)\) count their occurrences **without** wrap-around summed over words in \(\mathcal A_n\). Write \(P_A(n)\) and \(Q_A(n)\) for first and final windows in the set, again counting only words of length at least \(k\). Deleting one letter, first on the left in the right-special tree and then on the right in the full language, gives
\[
\begin{aligned}
 F_R(n+1)-F_R(n)&=F_B(n)+P_R(n+1),\\
 F_L(n+1)-F_L(n)&=F_R(n)+Q_L(n+1),\\
 P_L(n+1)-P_L(n)&=P_R(n)\qquad(n\ge k). 
\end{aligned}                                                       \tag{3}
\]
Reversal gives the law of the final window in the full language.

To see (2), multiply a difference from \(n\) to \(n+1\) by \((n+1)^{-t}\) and sum. The coefficient of the original term is \(n^{-t}-(n+1)^{-t}=t n^{-t-1}+O(n^{-t-2})\), apart from the initial endpoint. Use \(t=s,s+1\) for the cardinalities respectively from right special to strong and from all to right special. For the three lines of (3) use \(s+1,s+2,s+1\). Replace \((n+1)^{-t}\) on the right of each by \(n^{-t}\) when the count has argument \(n\). These errors are summable uniformly near \(d\), since each has an extra inverse power of length. Indeed \(|\mathcal B_n|\) has convergent Dirichlet series at \(d+1\), and the cumulative counts give the same assertion for the other two laws one and two powers later. The count of windows per word is at most \(n\). Absolute convergence for \(s>d\) permits reindexing. For the last line start at \(n=k\), incurring at most \(k^{-s-1}P(k)\) at that endpoint. This also shows that the two **first** window laws for all and right special agree up to \(O_k(1/Z_B)\). Passing to cyclic windows costs \(O_k(1/Z_B)\). The strong normalizer differs by \(O(1)\) from the [shifted normalizer](dirichlet.md), and both diverge at \(d\).

## 2. The left endpoint of a right-special word

For a nonempty word of length \(n\), write
\[
 x(w)=\frac{\#_2(w)-\#_1(w)}{3n},\qquad
 m(w)=\frac{\sum_i w_i}{n}=q(1+x(w)),\qquad
 H_t(x)=\tfrac12((1+x)^{-t}+(1-x)^{-t}).
\]
Write \(E_R,E_B\) for expectations in the corresponding rows of the table. Set \(b_s=2q^{-s}\). For this section each law evaluated at \(C\) means the probability of unequal adjacent digits. The [strong-word recursion](dirichlet.md) gives
\[
    1=b_s E_B H_s(x)+O(1/Z_B),\qquad
    q\beta(C)=b_s E_B H_{s+1}(x)+O(1/Z_B).                          \tag{4}
\]
Here we have replaced \(n+4\) by \(n\) in both the weights and the bias. This costs \(O(1/Z_B)\) since the relative weight change and the absolute change in \(x\) are \(O(1/n)\).

We also have
\[
                   q\pi(C)= b_s E_R H_{s+1}(x)+O(1/Z_B).           \tag{5}
\]
In fact a right-special word of length at least two must end in a singleton run. Its derivative must be right special, since the two right extensions append the two possible digits to that derivative. Conversely for a nonempty right-special parent \(v\), integrate its runs with either first color. Adjoin a singleton on the right. On the left a singleton guard is compulsory if \(v_0=1\) and optional if \(v_0=2\). All these words are right special, are distinct and recover their parent. **For each color exactly one child starts with a change.** It has the left guard and its length is precisely \(n m(v)+2\). The words with empty derivative contribute \(O(1)\) to the unnormalized sum. Summing the two guarded weights, removing the bounded shift in length and averaging over the complementary parents proves (5).

## 3. Cancellation and positivity

Define
\[
                 J_s(x)=x H'_s(x)-2(H_s(x)-1),
\]
where the derivative is in \(x\). Subtract one in the normalized change test from (2) and insert (4)–(5). Since \(s(H_{s+1}-H_s)=x H'_s\), the result is
\[
 \boxed{\displaystyle
  (s+2)(q c_s-1)=b_s\big(E_B J_s(x)+
                              2E_R(H_{s+1}(x)-1)\big)+O(1/Z_B).}     \tag{6}
\]
The quadratic term of the strong-word expression cancels. The right-special expression still has a quadratic term.

For \(1\le s\le2,\ |x|\le1/3\), write \(H_s(x)=1+\sum_{j\ge1} a_j x^{2j}\). Every \(a_j\ge1\), by comparison to \(H_1\). Hence
\[
      J_s(x)=\sum_{j\ge2}(2j-2)a_j x^{2j}\ge 2x^4,\qquad
      H_s(x)-1\le H_2(x)-1\le4x^2 .
\]
We may use this \(s\)-range since \(1.7<d<1.71\). In particular \(E_B J_s\ge (E_B(H_s-1))^2/8\). Inserting (4) in (6) gives (1).

**Theorem 2.** Along any sequence \(s\downarrow d\), the following are equivalent.

* \(c_s\to 2/3\) in the full-language experiment.
* \(E_R x^2\to0\) for the right-special words.
* The full-language window laws converge in total variation to the canonical laws at every fixed length.

For the first implication use (6). The last implies the first by the canonical change probability. To see why the middle condition itself forces \(d=d_0\), sum over **all** children of each right-special parent. There are \(2v_0\) of them, with lengths \(n m(v)+O(1)\). Thus
\[
                    1=2 E_R\!\left[v_0 m(v)^{-s-1}\right]+O(1/Z_B).
\]
The first digit has expectation \(q\) by exchange symmetry. If \(E_R x^2\to0\), bounded convergence in probability gives \(1=2q^{-d}\). The [window argument](bulk_windows.md) now proves the remaining implication. Equality \(d=d_0\) alone has not been shown to imply the middle condition.

The [finite checks](verify_bulk.py) test (3), the right-special derivative enumeration, the boundary multiplicities and the numerical inequalities in the proof. No limit in either experiment is inferred from finite samples.
