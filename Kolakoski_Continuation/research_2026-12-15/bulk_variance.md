# Transferring digit bias from a branch point to its descendants

17 December 2026 · Proposed proof for review

Use the [critical sampling experiment](bulk_changes.md) on **all** smooth words with weight \(n^{-s-2}\) per word of length \(n\). Let \(c_s\) denote the probability of a cyclic change at a uniform site. Write \(q=3/2\), let \(1+d\) be the full complexity exponent, and put \(b=2q^{-d}\le1\).

**Theorem.** We have
\[
       \boxed{\quad q\liminf_{s\downarrow d} c_s-1
                   \ \ge\ \frac{129}{100}(1-b)^{3/2}.\quad}         \tag{1}
\]
The numerical coefficient uses the [uniform interval bound](fixed_cost.md). A version with coefficient \(1/56\) only needs \(1.7\le d<2\) and the elementary digit bounds below. The power \(3/2\) improves the earlier quadratic estimate. It gives a bound on the exponent from a small limiting change excess. It does not show that the excess vanishes.

## 1. A moment inequality

Let \(\mathcal B,\mathcal R\) be the nonempty strong and right-special words. Their weights are \(n^{-s}\) and \(n^{-s-1}\) with normalizers \(Z_B,Z_R\) respectively. Write \(x=\Delta/(3n)\) for the excess of twos over ones divided by three times the word length.

For any real \(p>0\),
\[
 \boxed{\quad Z_R E_R |x|^p\ \ge\
    \frac{3Z_B}{p+1}\ E_B\!\left[
       \frac{|x|^{p+1}}{(1+3|x|)^{s+1+p}}
    \right].\quad}                                                  \tag{2}
\]
Indeed take a strong word \(w\) of length \(m\) and let \(a=|\Delta(w)|\). Assign to it the first \(a\) words on its [fresh path](bulk_pointwise.md) in the left-extension tree of right-special words. These allocations are disjoint over all strong words. Along this path the discrepancy magnitude at distance \(i\) is at least \(a+2-i\). Consequently the assigned contribution to the left of (2) is at least
\[
 \sum_{i=1}^a\frac{(a+1-i)^p}{3^p(m+a)^{s+1+p}}
 \ \ge\ \frac{a^{p+1}}{(p+1)3^p(m+a)^{s+1+p}} .
\]
Use the integral of \(t^p\) from 0 to \(a\). Summing this bound gives (2).

## 2. Applying the second moment

By the [counting and change identities](bulk_changes.md), \(Z_B/Z_R\to d\) and
\[
 E_B(H_s(x)-1)\longrightarrow b^{-1}-1,\qquad
 H_t(x)=\tfrac12\left((1+x)^{-t}+(1-x)^{-t}\right).
\]
The strong term \(J_s\) in the change identity is nonnegative. The first nonconstant coefficient in \(H_{s+1}\) gives
\[
      q\liminf c_s-1\ \ge\ b(d+1)\liminf E_R x^2 .
\]
Suppose \(|x|\le r+O(1/n)\) uniformly and \(H_d(x)-1\le Cx^2\) on \([-r,r]\). Both normalizers diverge. By uniform continuity, replacing \(d\) by \(s\) and allowing the extra \(O(1/n)\) in the range only costs \(o(1)\) in expectations. Equivalently discard the bounded lengths first, then decrease the extra margin to zero. Hence
\[
 \liminf E_B x^2\ge(b^{-1}-1)/C,\qquad
 \liminf E_R x^2\ge
      \frac{d}{(1+3r)^{d+3}}\left(\frac{b^{-1}-1}{C}\right)^{3/2}.
\]
For the second inequality use (2) with \(p=2\) and \(E_B|x|^3\ge(E_B x^2)^{3/2}\). Together these give the coefficient
\[
            \frac{d(d+1)}
                 {\sqrt b(1+3r)^{d+3}C^{3/2}}                       \tag{3}
\]
in front of \((1-b)^{3/2}\).

Taking \(r=1/3,\ C=4\) from \(H_d\le H_2\) already gives the elementary version. For (1) take \(r=1/84000\) and \(C=2.32\). In fact for \(1.7<d<1.71\), by the even binomial series,
\[
   \frac{H_d(x)-1}{x^2}
         \le \frac{1.71\cdot2.71}{2}+
                  \frac{r^2(5-3r^2)}{(1-r^2)^2}<2.32.
\]
Use \(d(d+1)>4.59,\ d+3<5,\ \sqrt b\le1\) in (3). The [finite checker](verify_bulk.py) verifies these comparisons with rational numbers.

In particular, if an independent argument gives \(q\liminf c_s-1\le u<1.29\), then
\[
    0\le d-\log_q2\le
    \frac{-\log(1-(100u/129)^{2/3})}{\log q}.
\]
Here the sampling parameter tends to the actual abscissa. The same conclusion follows from the upper bound \(q\limsup_{n\to\infty}A(n)/((n-1)P(n))-1\le u\), since the weights of bounded lengths tend to zero. A finite table by itself cannot furnish such a bound.
