# Logarithmic spread of the Kolakoski discrepancy

16 December 2026 · Proposed proof for review

Write \(V=W=221121\ldots\) or \(V=K=122112\ldots\), and \(D(n)=\#_2-\#_1\) in its first \(n\) digits. For \(1\le m<N\) put
\[
              Y=\log(N/m),\qquad T=\sqrt{\log Y},\qquad
              \langle f\rangle=\frac{1}{Y}\sum_{n=m}^N\frac{f(n)}n .
\]
All logarithms without a subscript are natural. Only sufficiently large \(Y\) are used. The mass of this average is \(1+O(1/Y)\).

**Theorem.** As \(Y\to\infty\), uniformly in the starting length \(m\),
\[
 \boxed{\quad
     \liminf\ \inf_{c\in\mathbb R}
                 \frac{\langle (D-c)^2\rangle}{\log Y} > 0.126,
     \qquad
     \liminf\ \inf_{c\in\mathbb R}
                 \left\langle\log\left(1+\frac{|D-c|}{T}\right)\right\rangle>0 .
       \quad}                                                     \tag{1}
\]
In particular for **every** \(p>0\) there exists a constant \(c_p>0\) such that for all sufficiently large \(Y\) and every center \(c\),
\[
                   \langle |D-c|^p\rangle^{1/p}\ge c_p\sqrt{\log Y}.
\]
This follows from the first estimate if \(p\ge2\), and from \(\log(1+x)\le C_p x^p\) for \(0<p\le1\), with the other exponents following by Hölder. For \(m=1\), \(T=\sqrt{\log\log N}\). In contrast to [the maximum estimate](unbounded.md), these conclusions concern averages of the actual discrepancy. They leave open the possibility of ordinary half-density. We make no priority claim.

The proof again uses integrality of the distance between two cuts after successive integrations. To obtain a moment estimate one must charge differences of **local averages** in place of the extremes. A second issue is that very atypical starts can be overrepresented at the sparse image cuts. Section 2 handles this by counting a neighborhood at the first large error. Section 5 uses a smooth location statistic to deal even with moments below one.

## 1. Setup and scales

We prove both estimates for \(W\). In that case \(S(n)=\sum_{j<n}W_j\) has
\[
       S(n)=qn+D(n)/2,\qquad q=3/2,\qquad D(n)\equiv n\pmod 2 .
\]
Let \(F(n)=D(n)-c\) and consider an arbitrary sequence of intervals and centers with \(Y\to\infty\). For the two arguments respectively assume
\[
      \text{(A)}\quad \langle F^2\rangle=O(\log Y),
         \qquad
      \text{(B)}\quad \langle\log(1+|F|/T)\rangle=o(1).              \tag{2}
\]
Under (A) we prove the stated lower bound. Under (B) we obtain a contradiction.

In either case
\[
                             \log(1+|c|/m)=o(Y).
\]
Indeed \(|D(n)|\le2m\) on \([m,2m]\), which has harmonic mass bounded below before division by \(Y\). Choose \(E=o(Y)\) with \(E\ge Y/\log Y\) and \(E\ge 3\log(1+|c|/m)\). Use starting positions between \(A=m e^{2E}\) and \(Z=N e^{-2E}\). Their normalized harmonic mass tends to one. Set
\[
 a=2048,\qquad
 \ell_0=\lceil(\log Y)^2\rceil,\qquad
 \ell_1=\lfloor Y/(\log Y)^3\rfloor.
\]
For every integer \(\ell\) in this range take
\[
               L=2^\ell,\quad h=a\ell,\quad B=2^h .
\]
All errors below are uniform in this range. In particular \(h=o(E)\) and the harmonic sum \(J=\sum_{\ell_0\le\ell\le\ell_1}1/\ell\) is \((1-o(1))\log Y\).

Let \(I(n)=[n,n+L)\) and \(I_i(n)=[S^i(n),S^i(n+L))\), for \(0\le i<h\). Intervals at which we take averages use the integer sites in the half-open interval. For every row \(i\) use two dyadic lengths \(2^{s_i},2^{r_i}\) given by
\[
         s_i=\lfloor\log_2(q^i L /Y^4)\rfloor,\qquad
         r_i=\lceil\log_2(q^i B Y^4)\rceil .                        \tag{3}
\]
Both indices depend on \(\ell\).

The total number of possible top words \(W[n:n+L]\) is at most \(2^{9\ell+9}\). Indeed if an interval of length \(l\) touches \(v\) runs, then \(l\ge v+\lfloor v/3\rfloor-2\) by absence of triples in the run-length row. Hence \(v-8\le(3/4)(l-8)\). Repeating \(3\ell\) times brings the length to at most eight, since \(2(3/4)^3<1\). Record the binary terminal word of length at most eight and at each step the first run color and whether to remove one digit at either end after integration. These three bits per level suffice.

## 2. Good starts, including the exceptional image cuts

Partition the starting positions into groups of \(B\) consecutive integers, ignoring an incomplete last group. We will use groups with at least \(B/2\) retained starts. After all deletions the retained starts in these groups have normalized harmonic mass \(1-o(1)\). They have the following properties.

1. For \(u=n,n+L\) at a retained start,
\[
                S^i(u)=q^i\big(u+c(1-q^{-i})+O_a(2^{\ell/2})\big).
                                                                    \tag{4}
\]
   In particular \(|I_i(n)|=(1+o(1))q^i L\). Every site \(x\) in it satisfies \(x=(1+o(1))q^i n\).
2. For every \(i\), the images \(I_i(n)\) of the retained starts in any one group lie inside a **single** aligned dyadic cell of length \(2^{r_i}\), depending only on the group and \(i\).

Here is the proof. At level \(i\) put \(M_i=2^{\ell/4+i/(4a)}\). Discard a start if either endpoint \(u\) ever fails
\[
                             |F(S^i(u))|\le q^i M_i .
\]
Up to and including its first test failure the location estimate
\[
        \left|q^{-i}S^i(u)-u-c(1-q^{-i})\right|
                \le \tfrac13\sum_{j<i} M_j=O_a(M_i)
\]
holds by summing (2)'s underlying recurrence for \(S\). This is a geometric sum. The constant can depend on \(a\), which is fixed. In particular the initial locations and the image cuts at the first failure are well inside \([m,N]\) by the choice of \(E\).

Suppose failure first occurs at \(i\), at cut \(z=S^i(u)\). Each integer \(x\) within \(q^i M_i/4\) of \(z\) satisfies \(|F(x)|>2^{\ell/4}/2\) by the unit increments of \(D\). In this neighborhood \(x\asymp q^i u\). For fixed \(i,x\), at most \(O_a(M_i)\) such initial \(u\) are possible, by the location estimate. Double-count the neighborhoods with weights \(1/x\). Each failing \(u\) contributes at least a constant times \(M_i/u\), and each \(x\) is counted at most \(O_a(M_i)\) times. Thus for this \(i\) the sum of \(1/u\) for first failures is at most a fixed multiple of
\[
                        \sum_{\substack{m\le x\le N\\ |F(x)|>2^{\ell/4}/2}}\frac1x.
\]
Divided by \(Y\) this is \(o(1/\ell)\) in either case of (2). For (B), the logarithm on the exceptional set is at least a positive constant times \(\ell\), uniformly since \(\ell\ge\ell_0\). Sum over \(h=a\ell\) tests and both endpoints, using \(n+L\sim n\). This proves (4) outside a set of normalized mass \(o(1)\). Counting only the image cuts without their neighborhoods would not suffice here.

To ensure the second property, for a group starting at \(g\) enclose its retained images by applying the affine map \(u\mapsto q^i(u+c(1-q^{-i}))\) to the interval \([g-C_a2^{\ell/2},g+B+L+C_a2^{\ell/2}]\), using (4). Its length is at most \(2q^i B\). Discard the group if the enclosure touches a boundary of a cell of length \(2^{r_i}\). In initial coordinates those boundaries have spacing at least \(Y^4 B\). Within each dyadic band \([P,2P]\) meeting \([A,Z]\), the removed starts for this \(i\) number \(O(P/Y^4+B)\). Summing their harmonic weights gives normalized mass \(O(1/Y^4+B/A)\). Sum over \(i<h\). The ignored incomplete group is negligible as well. Finally discard any group with fewer than \(B/2\) retained starts. Since \(B=o(A)\), the weights within a group differ by a factor \(1+o(1)\), so this last deletion also loses only \(o(1)\) of the mass.

## 3. Integer information forces a cost on the physical line

For any finite array of real numbers choose a location statistic \(\mathcal L\) that translates by \(z\) when all its inputs translate by \(z\). We will use the mean in case (A) and a different choice in case (B). For a physical site \(x\) set
\[
   \delta_{\ell i}(x)=
        \mathcal L\big(F[x:x+2^{s_i}]\big)-
        \mathcal L\big(F\text{ on the aligned }2^{r_i}\text{-cell containing }x\big).
                                                                    \tag{5}
\]
We evaluate this at starts \(x\) of short windows fully inside \(I_i(n)\).

Choose a uniform retained start in one retained group. Its record is its raw \(L\)-word and the \(h\) integers \(D(S^i(n))\). These determine the start. Indeed two equal records give identical discrepancy at each step, hence final displacement \(3^h(n'-n)/2^h\) by the recurrence. This forces \(B\mid n'-n\), impossible for distinct starts within the group. Moreover the word in \(I_i(n)\) is known from the initial word and the **earlier** integers. Each such integer gives the starting parity of the next integration. Thus the values of \(D\) on \(I_i(n)\) relative to its initial value are known at step \(i\).

Predict the current integer as the location of \(D\) in the common large cell minus the location of the **relative** values on a small window inside \(I_i(n)\). The first quantity is fixed for the group at this \(i\), the second is known before reading the integer, for any prescribed relative offset. The prediction error is precisely (5) up to sign. This uses translation equivariance twice. A conditional entropy bound valid for each relative offset is valid after averaging uniformly over the available offsets, since their number too is already known.

We use entropy in natural units. If a cost function \(K(d)\ge0\) has
\(\sup_z \sum_{j\in\mathbb Z} \exp(-K(j-z))\le U\),
the conditional entropy of an integer is at most \(\log U\) plus the conditional expected cost of its prediction error. This is the entropy inequality using the probabilities proportional to the exponential weights. We use either of the two choices
\[
\begin{array}{c|c}
              K(d)& U\\ \hline
                  2d^2 &1.272\\
         2\log(1+10|d|)&1.12
\end{array}                                                        \tag{6}
\]
For the first, the periodized Gaussian has nonnegative Fourier coefficients \(\sqrt{\pi/2}\exp(-\pi^2j^2/2)\), so its maximum is at zero. There \(1+2\sum_{j\ge1}e^{-2j^2}<1.272\). For the second, allow one unit for the nearest integer, then at most \(2\sum_{j\ge1}(j-1/2)^{-2}/100\le0.12\) by integral comparison after the first term.

The entropy of the record is at least \((h-1)\log2\), and the first word costs at most \((9\ell+9)\log2\). By the chain rule, averaging the costs across the \(h\) steps, retained starts, and small-window offsets in this group gives at least
\[
                (1-9/a)\log2-\log U-o(1).                           \tag{7}
\]

We specify one common measure on the physical line. Let \(2^d\) be the largest cell length in (3) over all scales and rows. Use all aligned \(2^d\)-cells contained in \([m,N]\), giving each of their sites weight \(1/(Y x_{\max})\) where \(x_{\max}\) is the largest site of the cell. Denote this measure by \(\omega\). Its mass is at most \(1+1/Y\), and \(\int g\,d\omega\le\langle g\rangle\) for \(g\ge0\). On the sites used in (5) the cells are included and the weights are uniformly \((1+o(1))/(Yx)\), since \(2^d=\exp(o(E))\) and the starting and image sites are well inside the trimmed range. Extend short windows cyclically within each \(2^d\)-cell when necessary elsewhere. This never changes a tested window.

Give initial starts their weights \(1/(Yn)\), asymptotically constant within each group. At step \(i\) each has \((1+o(1))q^i L\) possible offsets. A site can be in at most \(L\) of the intervals \(I_i(n)\) since the unique ancestor digit of the site belongs to at most \(L\) of the original intervals. By (4), the weight at any window start \(x\) in this averaging procedure is thus at most
\[
                   (1+o(1))L/(Y n q^i L)=(1+o(1))/(Y x).
\]
Since costs are nonnegative, (7) gives, at every scale,
\[
        \boxed{\quad
           \frac1h\sum_{i<h}\int K(\delta_{\ell i})\,d\omega
                       \ \ge\ (1-9/a)\log2-\log U-o(1) .\quad}       \tag{8}
\]
Here and below \(i<h\) starts at zero.

## 4. An estimate for sliding and dyadic averages

On each of the \(2^d\)-cells let \(P_j\) be the aligned dyadic averaging operator at length \(2^j\) and let \(B_j f(x)\) be the forward average over \(2^j\) sites starting at \(x\), wrapping within the cell. The measure is constant within each cell. For \(\|\cdot\|_2\) in \(L^2(\omega)\) we have
\[
   \sum_{\ell=\ell_0}^{\ell_1}\frac{1}{\ell h}
           \sum_{i<h}\|(B_{s_i}-P_{r_i})f\|_2^2
            \ \le\ (I(a)+o(1))\|f\|_2^2,\qquad
      I(a)=\int_0^1\log\frac{a+ab t}{1+ab t}\,dt,\quad b=\log_2 q.    \tag{9}
\]
The error is independent of the function.

First replace \(B_{s_i}\) by \(P_{s_i}\). The dyadic differences \(f_k=(P_{k-1}-P_k)f,\ 1\le k\le d\), are orthogonal and the squared norm of the difference is the sum of their squared norms over \(s_i<k\le r_i\). For each \(\ell\), averaging over \(i\) is integration over \(0\le t<1\) with \(i=\lfloor a\ell t\rfloor\). For fixed \(t\) these indices \(k\) are between
\[
                 \ell(1+ab t-\eta)\quad\text{and}\quad
                 \ell(a+ab t+\eta)
\]
for \(\eta=O(\log Y/\ell_0)=o(1)\) by (3). At each \(k\) the sum of \(1/\ell\) over such scales is at most \(\log((a+ab t+\eta)/(1+ab t-\eta))+O(1/\ell_0)\) by comparison with the integral. Integrate in \(t\) to obtain the claimed constant for the dyadic operators.

For the replacement error we use
\[
                         \sum_{j=0}^d\|(B_j-P_j)f\|_2^2
                                      \le C_0\|f\|_2^2               \tag{10}
\]
with an absolute constant. Here are details. The component \(P_d f\) cancels. For \(k\le j\), each full aligned \(2^k\)-cell in a sliding interval has zero \(f_k\)-sum. Its two margins therefore give norm at most \(2^{1+k-j}\|f_k\|_2\), by the triangle inequality over the first and last \(2^k\) possible shifts, using that shifts are isometries. The aligned \(P_j f_k\) vanishes. For \(k>j\) the function \(f_k\) is constant on cells of length \(2^{k-1}\). A shift by at most \(2^j\) changes it only at margins of fractional size at most \(2^{j-k+1}\) in each cell, with shifted values from the adjacent cell. This gives norm at most \(2\cdot2^{(j-k+1)/2}\|f_k\|_2\) for the difference from \(P_j f_k=f_k\). The two bounds are summable in \(j-k\). Taking the triangle inequality in the square-sum norm over \(j\), one fixed difference \(j-k\) at a time, proves (10).

At each \(\ell\) every \(s_i\) is used at most twice since \(b>1/2\). The total weighted square error is therefore at most \(2C_0\sum_\ell (\ell h)^{-1}\|f\|_2^2=o(1)\|f\|_2^2\). The triangle inequality proves (9).

Use now the ordinary arithmetic mean for \(\mathcal L\), so (5) is \((B_{s_i}-P_{r_i})F\). Under (A), take the first cost in (6), multiply (8) by \(1/\ell\) and sum. By (9) and the definition of \(\omega\),
\[
        \liminf\frac{\langle F^2\rangle}{\log Y}
             \ge\frac{(1-9/a)\log2-\log(1.272)}{2I(a)}
             >0.126 .
\]
The last calculation is checked by [rational intervals](verify_spread.py). This proves the first part of (1).

## 5. A smooth location statistic for the logarithmic cost

We work under (B), set \(f=F/T\), and give the proof that even this very weak concentration is impossible. For an averaging window \(U\), denote by \(u_U\) the unique real solution of
\[
                          E_U\arctan(f-u_U)=0 ,
\]
where \(E_U\) is its uniform average. Existence and uniqueness follow from strict decrease and the limits at infinity. Use \(\mathcal L(F|_U)=T u_U\), which is translation equivariant as required. For a fixed \(\ell,i,x\), abbreviate the moving small window and aligned large cell by \(U,V\). Put \(s_U\) equal to the smallest nonnegative \(s\) with at least three quarters of \(U\) satisfying \(|f|\le s\), and similarly for \(V\). Set \(s=\max(s_U,s_V)\). Then
\[
 \begin{split}
      |u_U|,\ |u_V|&\le s+1,\\
       \log(1+s)&\le4(E_U+E_V)\log(1+|f|).
 \end{split}                                                        \tag{11}
\]
For the first bound, at \(s+1\) at least three quarters of the arctangents are at most \(-\pi/4\) and the rest are less than \(\pi/2\). At \(-s-1\) use the opposite signs. The second bound follows from the definition of the quantiles.

For real \(v\) let
\[
           g_v=\arctan(f-v)+\arctan v,\qquad
           R(v)=(B_{s_i}-P_{r_i})g_v(x),
\quad      L_{\ell i}(x)^2=\int_{\mathbb R}
                     \frac{|R(v)|^2+|R'(v)|^2}{1+v^2}\,dv .
\]
On the interval between the two roots the absolute derivative of \(E_U\arctan(f-v)\) is at least \((3/4)/(1+(2s+1)^2)\). At \(v=u_V\) the value is \(R(u_V)\). Thus
\[
     |\delta_{\ell i}(x)|=T|u_U-u_V|\le C_1 T(1+s)^3 L_{\ell i}(x).
                                                                    \tag{12}
\]
Indeed \(|R(u_V)|\) is bounded by an absolute constant times the square root of the integral of \(|R|^2+|R'|^2\) on \([u_V-1,u_V+1]\), by the fundamental theorem of calculus and Cauchy-Schwarz. On this interval \(1+v^2\le C(1+s)^2\), giving the extra factor.

Each of \(|g_v|\) and \(|\partial_v g_v|\) is bounded by \(C_2\min(1,|f|)\) uniformly in \(v\). Under (B) this gives \(\|g_v\|_2^2+\|\partial_v g_v\|_2^2=o(1)\) uniformly, since \(\min(1,|f|)^2\le C_3\log(1+|f|)\). Apply (9) to both functions and integrate against \(dv/(1+v^2)\) to get
\[
                \sum_\ell\frac1{\ell h}\sum_{i<h}
                        \int L_{\ell i}^2\,d\omega=o(1).            \tag{13}
\]
Average with weights \(1/(J\ell h)\) and integrate against \(\omega\). In this average the right side of
\[
    \log(1+10|\delta_{\ell i}|)
           \le 3\log(1+s)+10C_1 T L_{\ell i}
\]
tends to zero. For the first term use (11), since both averaging operators preserve the integral, and then (B). For the second use Cauchy-Schwarz and (13), with \(T^2=\log Y\sim J\). This contradicts (8) with the second cost of (6), whose right side stays strictly positive. The second assertion of (1) follows.

Finally \(D_K(n)=D_W(n-1)-1\). In the sum for \(K\) one may restrict \(n-1\) to the range \(\max(m,\lceil Y\rceil)\le n-1\le N-1\). This loses at most \(O(\log Y)\) from the logarithmic length, and replacing \(1/n\) by \(1/(n-1)\) changes each weight by a relative \(o(1)\). Absorb the constant 1 in the center. This proves the same assertions for \(K\).

## 6. Checks and scope

~~~sh
python3 -B verify_spread.py --extended
~~~

The numerical coefficient, representative discrete intervals, orientation code and finite averaging identities are testable with the standard library. The asymptotic estimates above are mathematical arguments. No extrapolation from these tests is used in (1). A lower bound on a logarithmic moment alone is insufficient to conclude that a fixed positive fraction of the lengths exceed the scale \(T\). Very large exceptional values could contribute to that moment.
