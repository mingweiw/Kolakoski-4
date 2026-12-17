# Parities at powers of two, without weights

16 December 2026 · Proposed proof for review

Put \(W=221121\ldots\), \(q=3/2\), \(S(n)=\sum_{i<n}W_i\). For a fixed \(h\ge1\), record the lists
\[
                  \theta_h(i)=(i,S(i),\ldots,S^{h-1}(i))\pmod2
                    \qquad (0\le i<2^N).
\]

**Theorem.** Fix **any one** of the following sampling rules.

1. Keep every list.
2. Keep just the lists at positions carrying a 1.
3. Keep just the lists at positions carrying a 2.

Use the number retained as the denominator. The following statements are equivalent.

* For every fixed \(h\), the empirical distribution of the retained lists tends to uniform as \(N\to\infty\).
* Every finite word has its canonical ordinary frequency in \(W\).

No estimate on the number retained is required. Even the digit density follows from the test. The word-frequency conclusion is unchanged in \(K=1W\). The phase tests here are on \(W\).

More generally use any increasing integer sequence \(n_N\) with \(n_{N+1}/n_N\to b>1\) and \(\log q/\log b\) irrational. The dyadic case satisfies this since 3 is not a power of 2 and no positive power of 3 is a power of 2. For tests at **all** prefix lengths see [phase reconstruction](phase_frequencies.md). For the weights 1 and 2 at geometric lengths see [the weighted calculation](sparse_clocks.md). The new issue here is that a uniform unweighted marginal at one endpoint still allows strong dependence between its phases and its digits.

The limiting counts remain open. We give the proof of the equivalence, then the current finite comparison.

## 1. Two ways of counting a digit

Encode an even parity as color 2, an odd parity as 1. At length \(t\) define
\[
   F_h(t;a,v)=2^{h+1}\#\{i<t: W_i=a,\ \theta_h(i)=v\},
   \qquad a=1,2,\quad v\in\{1,2\}^h .
\]
Include \(h=0\) with the empty list. The mean entry is \(t\). Write \(T_a\) for the permutation advancing a list on reading \(a\), so \(T_a(c v)=(3-c)T_c^a v\). Indeed the next run uses the other color, and in the meantime \(a\) copies of \(c\) have been read at the next level.

We use an auxiliary count. Fix a digit \(a\), let \(c=3-a\), and set
\[
 H_h(t;c,v)= F_h(t;a,T_a^{-1}v)
       + F_h(t;a,T_a^{-1}T_c^{-1}v)-F_h(t;c,v).                    \tag{1}
\]
Here the rightmost permutation acts first. Every \(c\) in a segment except possibly its first two letters follows either \(a\) or \(ac\). In the first case charge it to the first term and in the second to the second term. Each term is charged at most once per supporting position. Thus for \(s\le t\),
\[
                  H_h(t;c,v)\ge H_h(s;c,v)-2^{h+2}.              \tag{2}
\]
The same inequality holds with zero error for \(F_h\). We will always take long-prefix limits at fixed \(h\).

At height zero the two entries of \(H\), in some order, are
\[
                    t+3\Delta(t),\qquad t-3\Delta(t),
             \quad \Delta(t)=\#_2-\#_1\text{ in }W[0:t].            \tag{3}
\]
At an arbitrary height, if all entries for \(a\) equal \(C\), a value \(z\) for \(c\) is accompanied by its reflection \(2C-z\) in (1).

## 2. Both counts propagate with positive coefficients

Write \(f(d,cv)=F_{h+1}(t;d,cv)\), where \(cv\) prefixes the color \(c\) to \(v\). Counting the first letter of each output run and the second of a double gives
\[
 F_h(S(t);c,v)=
     \tfrac12\big(f(1,cv)+f(2,cv)+f(2,c\,T_c^{-1}v)\big).          \tag{4}
\]
For the auxiliary count the corresponding identity is
\[
 \boxed{\displaystyle
 H_h(S(t);c,v)=
 \tfrac12\big(f(2,a\,T_a^{-1}v)
             +f(2,a\,T_a^{-1}T_c^{-1}v)+f(1,c\,T_c^{-1}v)\big)
             +O_h(1).}                                             \tag{5}
\]

To verify it, temporarily omit the scale factors. Let \(R_c(v),D_c(v)\) count runs and double runs of color \(c\) starting with list \(v\) in the expanded prefix. The count at \(c,v\) is \(R_c(v)+D_c(T_c^{-1}v)\). The count at \(a,T_a^{-1}v\) is \(R_c(v)+D_a(T_a^{-1}v)\) up to a boundary error of at most one. Indeed every last \(a\) of a run leads to a first \(c\), except at the ends. Apply this also with \(T_c^{-1}v\) in place of \(v\) and subtract as in (1). What remains is two double-run counts of color \(a\) and one singleton-run count of color \(c\). Restoring the scales gives (5), with absolute error at most \(2^{h+2}\).

Thus a common interval bounding all the \(F\) entries at the input, multiplied by \(q\), bounds **both** sets of entries at the output, up to bounded endpoint errors.

## 3. Comparing endpoints without knowing their exact dilation

Let \(u_h(t),l_h(t)\) be the maximum and minimum over the union of the entries of \(F_h,H_h\). Then
\[
  -2^{h+2}\le l_h(t)\le t\le u_h(t),\qquad
  r:=\sup_{h\ge0}\limsup_{t\to\infty}
                   \frac{u_h(t)-l_h(t)}{u_h(t)+l_h(t)}\in[0,1].
\]
Use the ratio only for \(t>2^{h+2}\). For any two entries \(x,y\) at fixed height we have
\[
                   |x-y|\le r(x+y)+o(t).                          \tag{6}
\]
Indeed the inequality holds for the extreme pair with that error, and \(0\le r\le1\). In particular \(|\Delta(t)|/t\le r/3+o(1)\) by (3).

**Comparison lemma.** Suppose there are constants \(0<A\le B\) such that, for every fixed \(h\), all the entries of \(F_h\) at \(S(n_N)\) lie between \(q n_N(A-o(1))\) and \(q n_N(B+o(1))\). Then
\[
                        r\le\frac{B-A}{B+A}.                       \tag{7}
\]

For any fixed \(j\ge2\), apply (4) and finally (4)–(5). Both sets of entries at the actual length \(s=S^j(n_N)\) are bounded by the same interval with multiplier \(x=q^j n_N\). We do not know that \(s/x\) tends to one.

The nominal lengths \(x\) approximate every large target to arbitrarily small relative error using a bounded set of \(j\)'s for each tolerance. Indeed choose \(k\) with \(n_k\le y<n_{k+1}\) for a target \(y\). The numbers \(q^j b^m\), \(j\ge2,\ m\in\mathbb Z\), are dense in the positive reals by irrationality. Finitely many give the required accuracy on a compact interval containing the ratios \(y/n_k\) for all large \(k\). Use \(N=k+m\) and \(n_{k+m}/n_k\to b^m\).

Fix \(h\). For a large \(t\) choose \(x\) close to
\[
                       y=\frac{u_h(t)+l_h(t)}{B+A}.
\]
This is comparable to \(t\) at fixed height. If \(s\ge t\), (2) gives \(u_h(t)\le Bx+o(t)\). If \(s\le t\), it gives \(l_h(t)\ge Ax-o(t)\). Either alternative proves the claimed bound for the ratio up to an error going to zero with the relative tolerance. First take the limsup at fixed tolerance and then decrease the tolerance to zero. The bound is independent of \(h\), proving (7).

## 4. Closing the estimates

**All positions.** At \(n=n_N\), the first sampling hypothesis says
\[
                F_h(n;1,v)+F_h(n;2,v)=2n+o(n)
\]
at each fixed depth. By (6) each individual entry lies in \(n[1-r,1+r]\) up to \(o(n)\). In (4) the first two terms already sum to \(2n+o(n)\). Only the third has to be estimated. Hence (7) applies with \(A=1-r/3,\ B=1+r/3\), giving \(r\le r/3\). Thus \(r=0\).

**One digit.** Suppose the lists only at digit \(a\) are asymptotically uniform. Write \(c=3-a\) and \(C=2\#_a(W[0:n])\). At any fixed height all digit-\(a\) entries are \(C+o(n)\), and
\[
                       n(1-r/3)-o(n)\le C\le n(1+r/3)+o(n)
\]
by (3) and (6). For each digit-\(c\) entry \(z\), equation (1) supplies another entry \(2C-z+o(n)\). Comparing them in (6) gives
\[
                             |z-C|\le r C+o(n).
\]
Of the three terms in (4), at most two have the unobserved seed \(c\). The other terms are \(C+o(n)\). We can therefore use
\[
             A=(1-r/3)(1-2r/3),\qquad B=(1+r/3)(1+2r/3)
\]
in (7). In particular \(A\) stays positive even at \(r=1\). We obtain
\[
                         r\le\frac{r}{1+2r^2/9}.
\]
Again \(r=0\). The product in the denominator matters here.

In either case \(r=0\) forces \(F_h(t;a,v)=t+o(t)\) through **all** lengths for every fixed \(h\), since the mean entry is \(t\). This gives the word frequencies by [the cut argument](phase_frequencies.md). A smooth word of derivative height \(h\) and terminal length \(e\in\{0,1\}\) has frequency \(3^{-h}2^{-e}\). Conversely the same argument applied to words realizing every seed and color list gives the uniform joint counts from the canonical frequencies. Taking the indicated marginals proves all converses. A single extra initial 1 has no effect on any limiting word frequency.

## 5. Three finite scores from the same traversal

Let \(X_v,Y_v\) be the unscaled counts at digits 1 and 2, respectively. For any one of the three vectors \(Z=X+Y,X,Y\), form
\[
                E(Z)=\frac{2^h\sum Z_v^2}{(\sum Z_v)^2}-1 .
\]
The theorem asks for \(E(Z)\to0\) at every fixed height for **one** choice of \(Z\). This is equivalent to a vanishing score on some choice of heights growing arbitrarily slowly, since projection can only decrease the score. The following bounds use \(2^{35}=34\,359\,738\,368\) sites. Of these \(17\,179\,860\,142\) carry a 1 and \(17\,179\,878\,226\) a 2.

| Height | All | At ones | At twos |
|---:|---:|---:|---:|
| 1 | 0 | \(5.79\cdot10^{-13}\) | \(5.79\cdot10^{-13}\) |
| 8 | \(4.740\cdot10^{-9}\) | \(9.493\cdot10^{-9}\) | \(1.080\cdot10^{-8}\) |
| 16 | \(1.9370\cdot10^{-6}\) | \(3.8901\cdot10^{-6}\) | \(3.8727\cdot10^{-6}\) |
| 24 | 0.00048882 | 0.00097726 | 0.00097684 |
| 31 | 0.062496 | 0.124998 | 0.124998 |

The [dyadic counts](data/dyadic.csv) contain \(r=\|X+Y\|^2\), \(w=\|X+2Y\|^2\), \(j=\|X\|^2+\|Y\|^2\). Thus \(3\|Y\|^2=w-2r+j\) and \(2\langle X,Y\rangle=r-j\). The [individual table](data/plain_clocks.csv) gives exact integer sums and upper bounds on the scores at scale \(10^{15}\). The [finite checks](verify_clocks.py) compare the decomposition to direct counts and test (1)–(5) on prefixes, including endpoint errors. These checks do not prove convergence.
