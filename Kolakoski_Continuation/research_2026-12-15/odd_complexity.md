# Smooth-word complexity on odd alphabets

16 December 2026 · Proposed proof for review

Let \(a<b\) be **positive odd integers**. Let \(P(n)\) count the length-\(n\) words in the full smooth language over \(\{a,b\}\). Put
\[
          m=(a+b)/2,\qquad c=(b-a)/2,\qquad p=(a-1)/2.
\]
The exponent proposed in [Sing, §7](https://arxiv.org/abs/1009.4061v1) is
\(\rho=1+\log 2/\log m\). The formulation for the finite smooth language is [Cassaigne–Henry, Conjecture 1.19](https://arxiv.org/abs/2603.10733v6), also [Conjecture 1.18](https://arxiv.org/abs/2611.38850v2). We use their conventions. We count all words together, not factors in one particular row. That distinction is especially important for same-parity alphabets.

**Result.** On every odd alphabet there is an exponent \(1+d\) with
\[
       \boxed{\qquad P(n)\sim C_{a,b} n^{1+d},\qquad
          \rho<1+d<1+\frac{\log 2}{\log\lambda_*}.\qquad}            \tag{1}
\]
Here \(0<C_{a,b}<\infty\) and \(\lambda_*\) is the **largest** real root of
\(x^3-mx^2+c^2=0\). A positive transfer operator below specifies \(d\) uniquely. Thus the proposed general upper bound fails already for \(\{1,3\}\). The classical mixed alphabet \(\{1,2\}\) is outside this theorem.

For clarity the strict failure of the proposed power has a short proof in §§1–2, independent of the transfer operator. Sections 3–5 give the correct power with two-sided constant bounds. The [renewal argument](odd_renewal.md) gives the asymptotic equivalent in (1). The [numerical certificates](odd_certificates.md) are independent of the proof of strictness. For example,
\[
                2.029190389276<1+d_{\{1,3\}}<2.029190389277
\]
where the proposed power is 2.

## 1. Which tree counts the words?

Use the finite derivative of Cassaigne–Henry. Internal run lengths must be in \(\{a,b\}\) and exposed runs have length at most \(b\). In the derivative keep the internal lengths and replace each exposed length by the empty word if it is at most \(a\), by the single letter \(b\) otherwise. Treat a single run only once. A word is smooth when this can be iterated indefinitely.

For a finite word \(v\) and \(i=a,b\), form \(P_i(v)\) by alternating runs starting in color \(i\), with successive lengths
\[
                          (a,v_1,\ldots,v_{|v|},a).
\]
Use these two operations as children in a binary tree \(\mathcal T(r)\) with root \(r\). Set
\[
        B_r(n)=\sum_{w\in\mathcal T(r)} (n-1-|w|)_+ .
\]
Here powers in a word such as \(a^a\) indicate repetitions. We use the following counting identities from [Cassaigne–Henry, §3, especially (5) and Proposition 3.12](https://arxiv.org/abs/2603.10733v6):
\[
\begin{split}
 P(n)&=1+n+B_\varnothing(n)+B_{a^a}(n)+B_{b^a}(n)
                             -B_{a^{b-1}}(n)-B_{b^{b-1}}(n),\\
 1+n+B_\varnothing(n)&\le P(n)\le1+n+3B_\varnothing(n).
\end{split}                                                        \tag{2}
\]
Indeed in the second difference of \(P\) each strong bispecial contributes 1 and each weak one contributes \(-1\). A nonconstant bispecial has exposed lengths \(a\) and is obtained by one of the two operations above. The possible extensions of its two ends correspond to the extensions of its derivative, with the same multiplicity. Among the remaining words the three positive roots and two negative roots in (2) are exactly the strong and weak cases. Summing twice gives the formula. For the comparison, a prefix relation on roots persists under the same list of child choices. In particular the two subtractions are each no larger than their corresponding positive terms. The five-tree formula uses \(a<b-1\), automatic here. For a proof of the counting input including extendability see the paper cited above.

## 2. Why the mean length gives the wrong power

Follow independent fair child choices from the empty root. Let \(L_i\) be the length at generation \(i\), starting at \(L_0=0\). All these lengths are even. Write \(s_i=1\) if the \(i\)-th choice differs from the preceding one, and \(s_i=-1\) if it agrees, for \(i\ge2\). The signs are independent and fair since the first choice and these signs recover all choices. Then
\[
   L_1=2a,\quad L_2=m L_1+2a,\qquad
   L_{i+1}=m L_i+2a+c^2 s_i (L_{i-2}+2)\quad(i\ge2).              \tag{3}
\]
To see this, code the letters \(a,b\) by \(-1,1\) and let \(Z_i\) be the sum of the codes. In a child all runs have odd length. The alternating sum of the codes, starting with plus, is therefore the code of its first color times its number of runs. Each run contributes exactly that sign because both the parity of the starting site and the color change at each boundary. When forming the next child, the two padding runs cancel in its ordinary code sum. The remaining runs give the negative of the new starting sign times \(c\) times the preceding alternating sum. Thus \(Z_i=c s_i(L_{i-2}+2)\). Now \(L_{i+1}=mL_i+2a+c Z_i\).

Put \(A_i=L_i+\beta\), \(\beta=2a/(m-1)\). The conditional mean multiplier of \(A_i\) is \(m\). In fact the two choices in (3) give
\[
              A_{i+1}/A_i=m(1+s_i t_i),\qquad
              t_i=\frac{c^2(L_{i-2}+2)}{m A_i}.
\]
The quantity \(t_i\) depends only on earlier signs. **It is bounded away from zero uniformly in \(i\)** because \(L_i\le b^2(L_{i-2}+2)+2b\). It is also bounded away from one since \(L_{i+1}\ge L_i\) even with the smaller choice. Consequently the conditional expected log multiplier is
\[
                  \log m+\tfrac12\log(1-t_i^2)\le\log m-\eta
\]
for a fixed \(\eta>0\). Take \(\eta<\log m\). The centered log increments are bounded martingale differences, so the variance of their sum is \(O(i)\). By Chebyshev, at least half the \(2^i\) nodes at every sufficiently large generation have length at most \(r^i\), where \(r=m\exp(-\eta/2)<m\).

Take \(i=\lfloor\log(n/3)/\log r\rfloor\). Each of these nodes contributes at least \(n/2\) in (2) for large \(n\). Hence
\[
                         P(n)\gg n^{1+\log 2/\log r}.
\]
This already contradicts the proposed \(O(n^\rho)\) bound for every odd alphabet. It requires neither a limiting distribution nor a numerical calculation. The key is a persistent conditional fluctuation in (3), even when the average length is known exactly.

## 3. A positive three-coordinate recursion

For the exact exponent it helps to keep counts, so that no cancellation is needed. At any node reached by at least one padding operation put
\[
  k=|w|/2,\qquad
  h=\#\{b\text{ on odd sites if }w_1=a,\text{ on even sites if }w_1=b\},
  \qquad u=|w|_b-2h ,
\]
with sites numbered from 1. Write \(v=(k,h,u)^T\) and \(\epsilon=0\) for repeating the first color, 1 for switching. Put
\[
              M_\epsilon=
      \begin{pmatrix}a&2c&c\\p&c&\epsilon c\\1&0&0\end{pmatrix},
              \qquad R=M_0,\quad S=M_1 .
\]
If \(\delta=|w|\bmod2\) and \(z\) is the sign of the **new** first color, the next vector is
\[
               v'=M_\epsilon v+(a,p(1+z\delta/2),1+z\delta/2)^T .  \tag{4}
\]
Indeed \(u'\) counts the new \(b\)-runs, since each has odd length and starts in the same parity class. There are \(k+1+z\delta/2\) of them. Each contributes \(p\) to \(h'\), plus another \(c\) for each that has length \(b\). The number of the latter is \(h\) for a repeat and \(h+u\) for a switch. Counting the entire length proves the first row. In particular (4) works for the two odd-length roots in (2) as well. For example, if \(a=1,b=3\), the path starting with three \(a\)'s has lengths \(0,2,6,12\), whereas switching at the second choice gives \(0,2,6,16\).

For \(k>0\) normalize by \(k\). The states reached after at least one step belong to the compact triangle
\[
              \mathcal D=\{(1,h,u)^T:h\ge0,\ u\ge 1/(2b),\
                                                2h+u\le2\}.
\]
In fact the number of \(b\)-runs among \(N=|w_{\rm parent}|+2\) runs is at least \(N/4\), while the length is at most \(bN\). For the homogeneous recursion \(v'=M_\epsilon v\) the same domain is invariant. Indeed \(u'=k\), \(2h'+u'=ak+2c(h+\epsilon u)\le2k'\), and
\[
                    \theta:=a+c/(2b)\le k'/k\le b,\qquad\theta>1 .
\]
The affine recursion on the actual tree also has lower growth factor \(\theta\) after the first step. In componentwise order it satisfies
\[
                   M_\epsilon v\le v'
                        \le (1+3/(2k))M_\epsilon v.                \tag{5}
\]
This includes \(p=0\), where the injection in the second coordinate is zero. Since the matrices are nonnegative and the lower growth is geometric, any continuation from half length \(k\) has actual length between its homogeneous prediction and that prediction times \(\exp(C/k)\), with \(C=3/(2(1-\theta^{-1}))\). This bound does not grow with the number of further steps.

For a word \(\omega=\epsilon_1\ldots\epsilon_j\) on the choices put
\[
 M_\omega=M_{\epsilon_j}\cdots M_{\epsilon_1},\quad
 K_\omega(x)=(M_\omega x)_1,\quad
 T_\omega x=M_\omega x/K_\omega(x),\qquad x\in\mathcal D .
\]
The empty word gives the identity and \(K_\varnothing=1\). In particular \(K_{\omega\eta}(x)=K_\omega(x)K_\eta(T_\omega x)\). In formulas for words we also use \(R,S\) for the letters.

## 4. Pressure and the correct power

Set
\[
                  Z_j(t,x)=\sum_{|\omega|=j}K_\omega(x)^{-t}.
\]
Take any fixed strictly positive \(x_*\in\mathcal D\), for instance \((1,1/4,1/2)^T\). For \(t\ge0\) the limit
\[
                      P_*(t)=\lim_{j\to\infty}j^{-1}\log Z_j(t,x_*)
\]
exists and is independent of that choice. Indeed \(x\le C_* x_*\) on the domain, so
\(Z_j(t,x)\ge C_*^{-t} Z_j(t,x_*)\) there. The concatenation identity gives supermultiplicativity up to this constant, and strict positivity gives comparison in both directions between any two interior choices. The ratio bounds \([\theta,b]\) give secant slopes in \([-\log b,-\log\theta]\). Since \(P_*(0)=\log2\), there is a unique \(d>0\) with \(P_*(d)=0\).

At this value there are **uniform bounds even on the boundary**
\[
              0<C_1\le Z_j(d,x)\le C_2<\infty
                          \qquad(j\ge0,\ x\in\mathcal D).           \tag{6}
\]
First, supermultiplicativity up to a constant and zero pressure give the upper bound at \(x_*\). After a switch, \(h'\ge c u\), so all normalized coordinates are bounded below by positive constants. Here the upper bound follows by comparison with \(x_*\). From any state, split at the first switch. A string of \(l\) repeats followed by a switch has weight at most \(\theta^{-d(l+1)}\). The all-repeat word has weight at most \(\theta^{-dj}\). This proves the uniform upper bound by a geometric series.

For the lower bound, \(\sup_x Z_j(d,x)\) is submultiplicative and its exponential rate is zero by the preceding bounds and the rate at \(x_*\). Thus it is at least 1 at every \(j\). In the first-switch decomposition the total with at least \(l_0\) initial repeats is at most \(C_2\theta^{-dl_0}\), less than \(1/2\) for a fixed \(l_0\) large enough. For \(j\ge l_0\), some \(Z_{j-l}(d,x_*)\), \(1\le l\le l_0\), must therefore be bounded below by a positive constant, using two-sided comparison after a switch. Extend by \(l\) steps, each costing at most a factor \(b^d\) in inverse weight for one chosen extension. This bounds \(Z_j(d,x_*)\) below. The comparison from the beginning of this section and the finitely many shorter depths give (6).

To count nodes, fix a starting state and stop each infinite word at the first \(K_\omega(x)>N\), \(N\ge1\). This cut is finite, each stopped weight is between \((bN)^{-d}\) and \(N^{-d}\), and their sum is bounded above and below by positive constants. For the last fact extend the cut to a single common depth and apply (6) to each continuation and to the whole level. There are thus \(\asymp N^d\) leaves, and a full binary tree has one fewer internal node. By (5) the same two-sided order counts actual descendants of length at most \(N\) from any of the fixed initial children. For the upper bound on \(B_\varnothing(n)\) give each such node weight at most \(n\), and for the lower bound give those of length at most \(n/3\) weight at least \(n/2\) for large \(n\). Equation (2) proves \(P(n)=\Theta(n^{1+d})\).

## 5. A scalar operator for \(d\)

Let \(\lambda_* \ge 2m/3\) be the largest real root of \(x^3-mx^2+c^2=0\). Such a root exists because \(c\le m-1\) and \(27(m-1)^2\le4m^3\) for \(m\ge2\), the latter inequality reducing to \((m-3)^2(4m-3)\ge0\). In particular \(\lambda_*>1\). For \(x,y\in[0,\lambda_*^{-1}]\) use the operator
\[
   (\mathcal L_t f)(x,y)=
   \sum_{\sigma=\pm1}(m+\sigma c^2 xy)^{-t}
           f\big((m+\sigma c^2 xy)^{-1},x\big).                    \tag{7}
\]
Both arguments stay in the square by the cubic identity. Then
\[
                 P_*(t)=\lim_{j\to\infty}\frac1j
                       \log(\mathcal L_t^j1)(0,0).
\]
To check this, start the homogeneous matrix recursion at \((1,1/2,0)^T\), whose image after one step is strictly positive and normalizes into \(\mathcal D\). The half lengths start at \(k_0=1,k_1=m,k_2=m^2\). From the matrix equations
\[
 k_{i+1}=m k_i+c^2(2\epsilon_i-1) k_{i-2}\qquad(i\ge2).
\]
Indeed \(2h_i+u_i-k_i=c(2\epsilon_i-1)u_{i-1}\) and \(u_{i-1}=k_{i-2}\). The reciprocal growth ratios at two consecutive steps are therefore the two coordinates of (7). From \((0,0)\) the first two updates have multiplier \(m\) irrespective of sign. The signs that matter for \(k_j\) are the \(j-2\) independent choices at steps 2 through \(j-1\) in the matrix process, and the last \(j-2\) choices in (7). This proves equality of the two finite sums with this initial vector, hence the limit.

For \(t>0\), \(\mathcal L_t1<2\lambda_*^{-t}\) uniformly, since the plus branch has denominator at least \(m>\lambda_*\). Also, after two updates both coordinates are bounded away from zero, so strict convexity gives \(\mathcal L_t1>2m^{-t}\) uniformly on that forward set. Iteration now gives
\[
                 \log2-t\log m<P_*(t)<\log2-t\log\lambda_* .
\]
Evaluating at the zero proves both strict inequalities of (1). The [renewal proof](odd_renewal.md) removes the remaining possibility of leading oscillations at the corrected exponent.
