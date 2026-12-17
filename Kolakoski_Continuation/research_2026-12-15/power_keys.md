# Limiting tile widths from a power estimate at the origin

17 December 2026 · Proposed proof for review

Let \(W=221121\ldots\), \(S(n)=\sum_{p<n}W_p\), \(q=3/2\). Assume
\[
                   S(n)=rn+O(n^\alpha),\qquad 0<\alpha<1 .             \tag{1}
\]
The first result also applies to \(r=q\). Only the second requires a bias. In both results the error in (1) concerns prefixes starting at **zero**. The empirical law of \(W\) is not assumed to converge.

## 1. Widths and their distortion

Write \(x(p)\) for the [infinite key](finite_keys.md) with seed \(W_p\) and successive colors \(2-(S^j(p)\bmod2)\), \(j\ge0\). For \(k=x(p)\), let
\[
           L_j(k)=S^j(p+1)-S^j(p)
\]
be its length after \(j\) integrations. Write \(u,v\) for [uniform lower and upper growth bases](growth.md) for seed 2. Put \(a=\log u,\ b=\log v,\ \xi=\log r\).

**Theorem 1.** There is a unique function \(H\) on the nonnegative integers with \(H(S(p))=rH(p)\) and \(H(p)=p+o(p)\) at infinity. It is nondecreasing and
\[
 \begin{aligned}
  H(p)&=\lim_j r^{-j}S^j(p)=p+O(p^\alpha),\\
  w(x(p))&:=H(p+1)-H(p)=\lim_j r^{-j} L_j(x(p)),\\
  |L_j(x(p))-r^j w(x(p))|&\le C ((p+1)r^j)^\alpha.                   \tag{2}
 \end{aligned}
\]
These widths depend only on the key and satisfy \(r w(k)=\sum_{l\in\theta(k)}w(l)\), counting each child separately. We have \(u\le r\le v\). If \(\alpha\xi<a\), then for every seed-2 key occurring before \(N\),
\[
       c N^{-\alpha(\xi-a)/(a-\alpha\xi)}
          \ \le\ w(k)\ \le\
       C' N^{\alpha(b-\xi)/(b-\alpha\xi)} .                          \tag{3}
\]
Thus every such key has positive width. With the numerical bases in the [split test](split_rate.md), \(\alpha\le0.99994\) suffices. At \(\alpha=1/2\) both absolute exponents in (3) are below \(0.000052\).

**Proof.** Absence of triples gives \(4/3\le r\le5/3\). The common bound in [§2 of the word count](prefix_types.md#2-a-common-error-bound-at-every-depth) gives \(S^j(p)\le C_0 r^j p\) for all \(j,p\). Thus
\[
        |r^{-j-1} S^{j+1}(p)-r^{-j}S^j(p)|
                         \le C_1 p^\alpha r^{-(1-\alpha)j}.
\]
Sum the tail from \(j\) to infinity. This proves existence, both error bounds in (2) and monotonicity. Shifting the limit one step gives the equation for \(H\). Any other solution with the same asymptotic must agree by iteration, since \(S^j(p)\to\infty\) for \(p>0\) and \(S^j(p)=O_p(r^j)\). The equation fixes \(H(0)=0\). The limits for individual widths depend only on the successive finite keys. Summing across the children and telescoping gives the child equation.

In particular \(H(1)>0\), since otherwise \(H(S^j(1))=0\) along an unbounded sequence. Comparing \(S^j(1)=L_j(x(0))\) to the growth bounds proves \(u\le r\le v\).

For the lower bound in (3) use \(L_j\ge c_0 u^j\) and choose the first \(j\) with \((u/r^\alpha)^j\ge (2C/c_0+1)N^\alpha\). Then \(w\ge(c_0/2)(u/r)^j\). For the upper bound use \(L_j\le C_2 v^j\) with the first \(j\) satisfying \((v/r^\alpha)^j\ge N^\alpha\). This gives \(w\le(C_2+C)(v/r)^j\). Substitution gives (3). For a seed 1 the upper bound still holds by prefix inclusion. It has only one child until a 2 appears, so in this parameter range its width is positive exactly when that happens at some finite stage.

## 2. Counting distinct widths with their keys

Assume in addition \(r\ne q\). Write
\[
  B_s(N)=\sum_{\substack{\text{distinct }k=x(p),\ p<N\\
                         W_p=2,\ w(k)>0}} w(k)^s
                         \qquad(s\ge0).
\]
Count distinct keys even if they have equal widths. In particular \(B_0\) counts all the distinct positive-width seed-2 keys present. For the classical language write \(P(t)=b_W(t)\) at \(t\le0\), \(P(t)=a_W(t)\) at \(t\ge1\), the [pressures of observed keys](classical_complexity.md). Thus the sum of \(L_j^t\) over all occurring seed-2 keys through height \(j\) is at most \(\exp(j(P(t)+o(1)))\).

**Theorem 2.** For \(t\le0\) or \(t\ge1\),
\[
 \boxed{\quad P(t)<[s-\alpha(s-t)]\xi
             \quad\Longrightarrow\quad B_s(N)\ll_{s,t}N^{\alpha(s-t)} .\quad}  \tag{4}
\]
The constants can also depend on (1) and on \(|r-q|\). Consequences include the following.

* If \(b_W(-1/\alpha)<-\xi\), then \(B_0(N)=O(N^{1-\epsilon})\) for some \(\epsilon>0\). When \(\alpha\xi<a\), the same bound holds for the count of **all** distinct keys at \(p<N\), since a 1 is followed within two steps by a 2 and the two possible strings of 1s can be read backwards by permutations of the phase lists.
* If \(\alpha<1/(1+d_W)\), where \(b_W(-d_W)=0\), then \(B_1(N)\ll N^{\alpha(1+d_W)}\). This bound also holds on adding every distinct positive-width seed-1 key. Counting **occurrences** of both seeds gives total weight \(H(N)\sim N\). Thus the share of this weight on keys occurring at most \(z\) times is \(O(z N^{\alpha(1+d_W)-1})\). The exponent uses \(d_W\) itself, without increasing it by a small error.

## 3. Stopping at a finite key

Fix a large \(K>1\). At a seed-2 key present before \(N\) stop at the first \(j\ge1\) with
\[
                         L_j\ge K(Nr^j)^\alpha .
\]
By (2), for \(K>C\) this happens precisely for the positive widths. Each step increases length by at most a factor two, so at a stop
\[
               L_j\asymp (Nr^j)^\alpha,\qquad
               w\asymp N^\alpha r^{-(1-\alpha)j}.                 \tag{5}
\]

A stopped finite key determines the **entire** key among these positions. In fact its expanded word starts by \(C_0 r^j N\), and its length is at least \(K(Nr^j)^\alpha\). The common error estimate for equal words in [the prefix argument](prefix_types.md#2-a-common-error-bound-at-every-depth) forces equality of all future phases. This applies after increasing \(K\) by a fixed factor, since both ends are by \(C_0 r^j N\). Equivalently, at all further stages the digit means of these words stay on the strict side of \(q\) containing \(r\). This follows directly by comparing (1) to the length lower bound from (2) and (5). The next color is the unique choice giving that sign. This is the [forced color rule](greedy_keys.md), now for actual positions under a prefix hypothesis.

By (5) the number of stops at depth \(j\) is at most
\[
        C_t (Nr^j)^{-\alpha t}\exp(j(P(t)+o(1))).
\]
Multiply by the bound for \(w^s\) in (5) and sum over depths. The remaining series is geometric up to subexponential factors, with exponent \(P(t)-[s-\alpha(s-t)]\xi\). This proves (4). The first consequence takes \(s=0\) and \(t\) just above \(-1/\alpha\), by continuity. The upper bound in the second takes \(s=1,\ t=-d_W\).

## 4. Weights over sites

There is a useful extension of (4) whenever \(\gamma=\alpha(s-t)<s\). Group the additional keys starting with 1 according to the number \(d\ge1\) of successive 1s before the first 2. An infinite string of 1s has width zero. At a given finite \(d\) the map deleting those \(d\) digits is injective. It gives seed-2 keys at \(S^d(p)<C_3 r^d N\), and multiplies the width by \(r^d\). Hence the added sum of powers of the widths is bounded by
\[
     \sum_{d\ge1} r^{-ds}B_s(\lceil C_3 r^d N\rceil)
                          \ll N^\gamma\sum_{d\ge1} r^{d(\gamma-s)}.
\]
This proves the asserted extension. In particular it applies to \(s=1\) in the second consequence. Counting each distinct key at most \(z\) times, then dividing by \(H(N)\), proves the remaining weight claim.

The total \(H(N)\) includes every position, and the width of a fixed position is a limit of its **future expansions**. This weighted statement does not assert that every macroscopic sample converges to a measure on the countable set of exact keys. It also gives no rate in (1). For conclusions about the ordinary count of sites with few copies of an entire word see [the prefix diversity bound](prefix_types.md).
