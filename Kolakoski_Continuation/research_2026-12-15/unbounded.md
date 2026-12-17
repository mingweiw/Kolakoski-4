# Unbounded digit discrepancy in the classical Kolakoski sequence

16 December 2026 · Proposed proof for review

Write \(W=221121\ldots,\ K=1W=122112\ldots\). For \(V=W\) or \(K\) put
\[
  D_V(n)=\#_2(V[0:n])-\#_1(V[0:n]),\quad
  M_V(N)=\max_{0\le n\le N}|D_V(n)|,\quad
  C_V(N)=\max_{0\le i\le j\le N}|D_V(j)-D_V(i)|.
\]
Indices count digits starting at zero. The two logarithms in the conclusion are natural.

**Theorem.** For both starting conventions,
\[
 \boxed{\quad
  \liminf_{N\to\infty}\frac{C_V(N)}{\log\log N}>0.6222215,\qquad
  \liminf_{N\to\infty}\frac{M_V(N)}{\log\log N}>0.31111075 .
       \quad}                                                     \tag{1}
\]
In particular the sites carrying 2 cannot have bounded counting error from half the length. The result does not decide whether \(D_V(n)=o(n)\). It does not assert either sign individually has unbounded excursions. The proof is elementary and uses no large computation. We make no priority claim.

Here is the idea. On a group of \(2^h\) consecutive starting positions, a short raw word plus \(h\) offsets of discrepancy ranges is an **injective code**. Indeed equality of the data forces the displacement to be multiplied exactly by \(3/2\) at each integration. This is impossible for a positive starting displacement below \(2^h\). The ranges of a block and of its surrounding group must therefore differ appreciably at many of the heights. We count the resulting increases on the physical line. A sum over logarithmic scales forces the discrepancy range to grow.

## 1. A finite counting inequality

Write \(D=D_W,\ S(n)=\sum_{i<n}W_i,\ q=3/2\). Thus
\[
            2S(n)=3n+D(n),\qquad D(n)\equiv n\pmod2.               \tag{2}
\]
The run integration of the interval \([u,v)\) is exactly \([S(u),S(v))\), with first color 2 at even \(u\), 1 at odd \(u\). For a digit interval \(I=[u,v)\), let
\[
              O(I)=\max_{u\le x\le v}D(x)-\min_{u\le x\le v}D(x).
\]
Include **both** endpoint cuts. This is determined by the raw word in \(I\).

Fix \(h,L\ge1\) and \(B=2^h\). Use the \(B\) consecutive starts \(n=g,\ldots,g+B-1\), the overlapping blocks \(I(n)=[n,n+L)\), and their common enclosure \(G=[g,g+B+L-1)\). Write \(I_i(n),G_i\) for the intervals obtained by applying \(S^i\) to both endpoints. If the starting \(L\)-words have at most \(P\) different values, then
\[
 \boxed{\quad
    \frac1B\sum_{n=g}^{g+B-1}\sum_{i=0}^{h-1}
               [O(G_i)-O(I_i(n))]\ \ge\ h-\log_2 P .\quad}         \tag{3}
\]

To prove it, record the starting word and the \(h\) nonnegative integers
\[
                z_i(n)=\min_{I_i(n)}D-\min_{G_i}D
\]
with the same cut convention. Knowing the starting word and earlier integers determines the word in \(I_i(n)\). In fact the current word and \(z_i\) give \(D(S^i(n))\) by subtracting the minimum of its internal prefix sums from \(\min_{G_i}D+z_i\). The group minima are fixed for this argument. Hence (2) gives the first color of the next integration. This proves the reconstruction by induction. Two identical records would give \(D(S^i(n))=D(S^i(n'))\) at every \(0\le i<h\). By (2)
\[
                      S^h(n')-S^h(n)=3^h(n'-n)/2^h .
\]
Integrality and the choice of group force \(n'=n\).

For a uniform start in the group the record therefore has entropy \(h\) bits. After the starting word has cost at most \(\log_2 P\) bits, each step has at most \(1+O(G_i)-O(I_i(n))\) possibilities given the earlier data. Indeed the shorter range must fit inside the longer one. This bound on the number is known at that step even before \(z_i\) is read. Use the entropy chain rule and \(\log_2(1+d)\le d\) for nonnegative integers \(d\). This proves (3). Equivalently one can assign equal probability to the options at each node of the record tree and apply the arithmetic-geometric mean inequality to its leaves.

## 2. Reduction to slowly growing discrepancy

It suffices to prove the first assertion for \(W\). Indeed \(2M_W\ge C_W\), and prepending 1 changes either maximum at a fixed length by at most a constant. Consider any sequence \(N\to\infty\) on which
\[
                         C=C_W(N)=O(\log\log N).                    \tag{4}
\]
If there is no such subsequence the desired liminf is infinite. All error terms below tend to zero along this sequence, uniformly in the indicated indices.

Whenever the iterated intervals stay within the first \(N\) digits, (2) gives
\[
           q^i(|I|-C)\ \le\ |I_i|\ \le\ q^i(|I|+C).                \tag{5}
\]
The additive error at each step is at most \(C/2\), so its total after division by \(q^i\) is at most \(C\).

We also have the following **prefix-only** word count. Put \(b=\log_2 q\) and \(\gamma=1+1/b=\log_q3\). For \(L=2^\ell\), the number of different \(L\)-words within the first \(N\) digits satisfies
\[
                    \log_2 P_N(L)\le\gamma\ell+O(C+1).             \tag{6}
\]
Here is a direct proof, so no complexity estimate for the full smooth language is needed. Put \(f(x)=\max\{t:S(t)\le x\}\). By (2), \(q f(x)=x-e-D(f(x))/2\) with \(e=0\) or 1. For \(k=\lceil\ell/b\rceil\), this gives
\[
          f^k(n+L)-f^k(n)\le q^{-k} L+C+2\le C+3.
\]
Take the ancestor word from \(f^k(n)\) through \(f^k(n+L)\), including that final letter. It has length at most \(C+4\). Its \(k\) entering colors, together with the initial offset, suffice to recover the desired \(L\)-word by integration. In fact \(f^k(x)\) is the last index \(u\) with \(S^k(u)\le x\). To bound the initial offset use \(e_j=f^{k-j}(n)-S^j(f^k(n))\). Both cuts lie in the prefix, so by (2) and the one-site rounding gaps,
\[
            e_0=0,\qquad 0\le e_{j+1}\le q e_j+C/2+1,\qquad
            e_k\le (C+2)q^k .
\]
The final ancestor letter may extend beyond the prefix, which affects neither this estimate nor the count of possible ancestor words. Counting binary words, the \(2^k\) color choices and the offsets proves (6).

## 3. Put the charges on physical sites

Set
\[
 H=\left\lfloor\tfrac14\log_2 N\right\rfloor,\qquad
 T_0=\lfloor\sqrt N\rfloor,\qquad T_j=S^j(T_0)\quad(0\le j\le H).
\]
All these prefixes fit since \(S(t)\le2t\). For an integer cut \(0\le x<T_j\), write \(O_j(x,r)\) for the range of \(D\) on the integer cuts of \([x-r,x+r]\cap[0,T_j]\), allowing real radii. Define
\[
          A_j(r)=\frac1{T_j}\sum_{0\le x<T_j}O_j(x,r),\qquad
          A(r)=\frac1{H+1}\sum_{j=0}^H A_j(r).
\]
This same function \(A\) will work at all scales. It is nondecreasing and between 0 and \(C\).

Fix \(a=24\). Take all integer scales
\[
   \ell_0=\left\lceil(\log\log N)^2\right\rceil
       \ \le\ \ell\ \le\
   \ell_1=\left\lfloor H/(\log H)^2\right\rfloor,\qquad
       L=2^\ell,\quad h=a\ell,\quad B=2^h .
\]
In particular \(h=o(H),\ C=o(\ell),\ B+L=o(T_0)\). For \(0\le i<h\) set
\[
           r_{\ell i}=q^i L/\ell,\qquad R_{\ell i}=2q^i B.
\]
We claim
\[
         \frac1h\sum_{i=0}^{h-1}
                  [A(R_{\ell i})-A(r_{\ell i})]
                        \ \ge\ 1-\gamma/a-o(1).                    \tag{7}
\]

First take a top prefix of length \(T_j\), \(0\le j\le H-h\). Use \(\lfloor(T_j-L+1)/B\rfloor\) whole groups of consecutive starts as in §1. Their starts are disjoint, although their digit intervals can overlap. They account for \((1-o(1))T_j\) starts. For each \(i\), their images lie in the prefix of length \(T_{j+i}\). By (5), each \(I_i(n)\) contains at least \((1-o(1))q^i L\) integer sites \(x\) in its half-open interval with the smaller window fully inside its two cuts. Just discard the two margins of width \(r_{\ell i}\). The larger window about each such \(x\) contains the entire corresponding \(G_i\), by (5). Hence
\[
         O_{j+i}(x,R_{\ell i})-O_{j+i}(x,r_{\ell i})
                                  \ge O(G_i)-O(I_i(n)).
\]
At any \(i\), a site lies in at most \(L\) of the images \(I_i(n)\) over **all** the groups. Indeed apply the increasing inverse cut map \(f^i\) to the site to locate its ancestor digit, which lies in at most \(L\) of the original intervals. Since \(T_{j+i}\le q^i(T_j+C)\), summing the last inequality shows that
\[
      A_{j+i}(R_{\ell i})-A_{j+i}(r_{\ell i})
        \ \ge\ \frac{1-o(1)}{T_j}
               \sum_{\text{starts }n}[O(G_i)-O(I_i(n))],
\]
using the group of \(n\) for \(G_i\). Sum over \(i\) and apply (3) and (6) to every group. The result is at least \(h(1-\gamma/a-o(1))\). Finally sum over the \(H-h+1\) choices of \(j\). At each \(i\) the terms missing from the full sum over rows are nonnegative. Divide by \((H+1)h\) to obtain (7).

## 4. Sum over the scales

For \(0\le t\le1\) set
\[
             u(t)=1+ab t,\qquad v(t)=a+ab t.
\]
For a fixed \(\eta\in(0,1/2)\), and all sufficiently large \(N\), if \(i=\lfloor a\ell t\rfloor<h\), then
\[
   [\log_2 r_{\ell i},\log_2 R_{\ell i}]
     \ \subseteq\ [\ell(u(t)-\eta),\,\ell(v(t)+\eta)] .
\]
This follows from the formulas for the radii, since \(\log_2\ell=o(\ell)\). Integration over \(0\le t<1\) is exactly averaging over \(i\) for each \(\ell\).

For each fixed \(t\) and each log-radius \(z>0\), the sum of \(1/\ell\) over the enclosing intervals that contain \(z\) is at most
\[
                          \log\frac{v(t)+\eta}{u(t)-\eta}
                                             +O(1/\ell_0).
\]
Indeed the relevant integers belong to \([z/(v+\eta),z/(u-\eta)]\) and are at least \(\ell_0\). Apply this bound to each upward jump of \(A(2^z)\), whose total variation is at most \(C\). Equivalently integrate against its positive increment measure. Multiplying (7) by \(1/\ell\) and summing gives
\[
  (1-\gamma/a-o(1))\sum_{\ell=\ell_0}^{\ell_1}\frac1\ell
      \le C\left(\int_0^1\log\frac{v(t)+\eta}{u(t)-\eta}\,dt+O(1/\ell_0)\right).
\]
The harmonic sum is \((1-o(1))\log\log N\). Let \(N\to\infty\) on the chosen subsequence, then \(\eta\downarrow0\). Thus
\[
  \liminf_{N\to\infty}\frac{C_W(N)}{\log\log N}
       \ge \frac{1-\gamma/a}{I(a)},\qquad
  I(a)=\int_0^1\log\frac{a+ab t}{1+ab t}\,dt
      =\log a+(1+1/b)\log(1+b)-(1+1/(ab))\log(1+ab).
\]
For \(a=24\) the quotient is \(0.5827712\ldots\). We improve this by keeping the actual bit cost in (3).

## 5. The cost of the second and third units of range

Let \(g\) be the continuous piecewise affine function on the nonnegative real axis with
\(g(k)=\log_2(k+1)\) at integers \(k\), linear between them. It is increasing and concave. A slack of two permits three positions of the smaller range. It costs at most \(\log_2 3\) bits, saving \(2-\log_2 3\) compared with (3). The savings continue to increase.

In (3) we can replace each slack \(d\) on the left by \(g(d)\), by the entropy proof. Repeat §3 with any fixed integer \(a>\gamma\), charging \(g\) of the range difference at each physical site. The pointwise inequality is preserved by monotonicity. Site overlap and row coverage are unchanged. Averaging over sites and rows, then using concavity separately at every \(i\), gives
\[
    1-\gamma/a-o(1)\ \le\
       \frac1h\sum_{i<h} g\big(A(R_{\ell i})-A(r_{\ell i})\big).
\]
Write \(J=\sum_\ell1/\ell\). Use the same parameter \(t\) and harmonic weights \(1/(\ell J)\) as in §4. At each fixed \(t\) apply concavity again, this time across the scales. The argument of \(g\) is now bounded above by
\[
       \frac C J \left(\log\frac{v(t)+\eta}{u(t)-\eta}
                                     +O(1/\ell_0)\right).
\]
Thus for any finite subsequential limit \(c\) of \(C/\log\log N\), first letting \(N\to\infty\) and then \(\eta\downarrow0\) gives
\[
       1-\gamma/a\ \le\ \int_0^1 g\left(c\log\frac{a+ab t}{1+ab t}\right)\,dt .      \tag{8}
\]
The arguments are uniformly bounded for fixed \(a\) in these limits.

Here is a short certificate for (1). Use \(a=110\), \(c_0=0.6222215\). The slopes of \(g\) start at 1 and drop at each integer \(j\ge1\) by
\[
         w_j=\log_2\frac{(j+1)^2}{j(j+2)}.
\]
Consequently \(g(x)\le x-w_1(x-1)_+-w_2(x-2)_+\), where \(y_+=\max(0,y)\). Write
\[
  F(t)=t\log a+\frac{(1+bt)\log(1+bt)-(1+abt)\log(1+abt)/a}{b} .
\]
This is the integral of \(\log(v/u)\) from 0 to \(t\). In each subtracted term keep only the integral of \(x-j\) up to \(t_j\), using \(t_1=0.40917,\ t_2=0.05538\). For \(c\le c_0\) the right side of (8) is at most
\[
          c_0 F(1)-\sum_{j=1}^2 w_j(c_0 F(t_j)-j t_j)
                          <1-\gamma/a-5\cdot10^{-8}.
\]
This contradicts (8). [The verifier](verify_unbounded.py) checks the strict inequality with rational bounds for the logarithms, and tests the finite code, its bit costs and the overlap bound directly.

## 6. What the bound says about the frequency

The discrepancy and the frequency satisfy \(p_V(n)-1/2=D_V(n)/(2n)\). It follows from (1) that
\[
                 \limsup_{n\to\infty}
         \frac{n\,|p_V(n)-1/2|}{\log\log n}>0.155555375 .
\]
Indeed maximizing indices for \(M_V(N)\) tend to infinity and are at most \(N\). This rules out an \(O(1/n)\) error and more generally an \(o((\log\log n)/n)\) error. An upper bound tending to zero on the frequency error remains open. See also the [all-later-prefix upper bounds](departures.md).

[The logarithmic spread theorem](log_spread.md) uses the same injectivity mechanism with local averages. It rules out concentration in every positive logarithmically weighted moment, even around a freely chosen center.

[The balance theorem](best_line.md) also excludes bounded error for an arbitrary slope and intercept. Even allowing both to depend on the final prefix length leaves a growing maximum error.
