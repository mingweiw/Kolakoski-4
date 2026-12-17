# Large distances recur with positive lower density

15 December 2026

Write \(P(n)\) for the number of smooth words of length \(n\) and \(d_n\) for the total variation distance between the canonical and uniform laws on this set. The [sharp gap theorem](word_gap.md) determines the smallest positive distance. Here we prove a lower bound on large values which is quite close to the largest distances in the [finite sweep](information_profiles.md).

**Theorem.** The following hold without a regularity or ergodicity hypothesis.

\[
 \boxed{\begin{aligned}
 \liminf_{N\to\infty} N^{-1}\#\{n\le N:d_n>1/5\}
       &\ge 1600/47719>1/30,\\
 \limsup_{n\to\infty}d_n
       &\ge
 \frac{273864713467261798684201156164361}
      {1362379083975005354725264588800000}
       >0.2010194641 .
 \end{aligned}}
\]

The first conclusion and the weaker limsup bound \(0.20101\) need only small trees. More precisely, **every** length with
\[
                   1.19\le P(n)/3^j\le1.27,\qquad j\ge14
                                                               \tag{1}
\]
has \(d_n>1/5\). The last digits in the finer limsup estimate use the [level-30 singleton histogram](data/single_hist.csv.gz). There is no matching upper bound here. These statements are about all smooth words and the canonical probabilities of the corresponding cylinders. They require no assertion about which words occur in the classical sequence.

## A finite comparison at the empty terminal word

Let \(q=3/2,\ X=n+3,\ z=X/q^j,\ m=P(n)/3^j\). In this proof \(m\) is a real ratio. Write \(A_i=(B_i+4)/q^i,\ C'_i=(C_i+4)/q^i\) for the two padded length martingales starting from the empty word and a fair singleton. Their means are 4 and 5. Define
\[
 \theta_i(t)=E(A_i-t)_+,\quad f_i(t)=E(t-A_i)_+,\qquad
 h_i(t)=\tfrac13 E(C'_i-qt)_+ .
\]
For \(j\ge1\) put
\[
 \begin{split}
 T_1&=\tfrac13\theta_{j-1}(qz),\qquad
 T_2=\sum_{\ell=2}^j 3^{-\ell}\theta_{j-\ell}(q^\ell z),\\
 J&=\sum_{\ell\ge1}3^\ell f_{j+\ell}(q^{-\ell}z).
 \end{split}
\]
The last sum has finite support. For a canonical word with trimmed derivative height \(H\) and terminal length \(e\), use \(R=2^e 3^{H-j}\). Then \(E R=m\), and the two successive reference values of \(R\) are 1 and 2. Define \(U=E(1-R)_+,\ V=E(R-2)_+\). We have the identities
\[
 \begin{aligned}
 \delta&:=2+m-z=f_j(z)+J+T_1+T_2,\\
 U&=h_{j-1}(z)-T_2,\qquad V=2f_j(z)+J .                     \tag{2}
 \end{aligned}
\]
To see the first line, divide the [counting sum](renyi.md) by \(3^j\). In the terms before \(j\) insert \(f_i(t)=t-4+\theta_i(t)\) and combine the affine terms with \((n+1)/3^j\). The formula for \(V\) is (4) of the [gap proof](word_gap.md) with its likelihood doubled. For \(U\), twice the old lower excess is \(\theta_j(z)-T_1-T_2\). Subtract \(\Pr(R<2)\), since \(R<2\) implies \(R\le1\). By the two terminal probabilities in the [enumeration](renyi.md),
\[
  \Pr(R<2)=1-(y_{j-1}+2x_{j-1})/3
      =\theta_j(z)-T_1-h_{j-1}(z)
\]
in the notation of (3) of the gap proof. This proves (2). There is no mass strictly between 1 and 2, so linear interpolation of the positive part at these two thresholds gives, whenever \(1\le m\le2\),
\[
                 m d_n=(2-m)(m-1+U)+(m-1)V.                  \tag{3}
\]
It is important to use \(z\le 2+m\) in (2). Minimizing the excesses without that constraint gives a much smaller bound.

## Controlling the subtraction in \(U\)

We show that throughout (1), for \(k=13\) or \(30\) with \(k\le j-1\),
\[
                  \boxed{\quad U\ge h_k(2+m).\quad}            \tag{4}
\]
The [finite checks](distance_peaks.py) give
\[
  \tfrac12\Pr(C'_k\ge q\cdot3.27)\ge0.30,\qquad
 \frac{h_k(3.27-0.125)-h_k(3.27)}{0.125}>\tfrac13.
                                                               \tag{5}
\]
These follow by counting singleton expansions and summing two upper excesses. The [exact entries](data/distance_peaks.csv) include the fractions. By convexity and monotonicity, \(h_k(2+m-\delta)-h_k(2+m)\) is at least \(0.30\delta\) for every \(\delta\ge0\), and at least \(\delta/3\) for \(\delta\ge0.125\). Also \(h_{j-1}\ge h_k\) by conditional Jensen. Thus it suffices to bound \(T_2\) by these same quantities.

At all lengths, with \(\theta=\theta_{j-1}(qz)\),
\[
 T_2\le \tfrac16\theta_{j-1}(q^2z)\le\tfrac16\theta=T_1/2 .
\]
Here we used the martingale property and \(\sum_{\ell\ge2}3^{-\ell}=1/6\). Hence \(T_2\le\delta/3\). Suppose \(0<\delta\le0.125\) and \(T_2>0.30\delta\). By (2), \(\theta<2.1\delta\).

Stop \(A_i\) at the first hit of 5.35 up to time \(j-1\). A hit at \(\tau\) has probability in total at most \(\theta/(5.35-qz)\) by conditional Jensen. Its value lies in \([5.35,5.43]\), and \(B_\tau+4\ge7500\). Indeed the finite length bound through 17 and the interval inequality \(|\Delta|\le L/550+205\) in the gap proof give
\[
 \tau\ge18,\qquad A_\tau\le5.35(1+1/1650)+205/(3q^{17})<5.43.
\]

Here is the needed instance of the cut covering estimate in sections 3–4 of that proof. Set \(N=j-1-\tau,\ R_i=A_{\tau+i}/A_\tau,\ t=q^2z/A_\tau\) on a hit. Then \(1.26<t<1.40\). Conditionally on this history we claim
\[
                       E(R_N-t)_+\le\theta/3.81+0.029 .        \tag{6}
\]
For \(N<5000\) the conditional variance bound \(v=0.0021\) gives at most \(v/(4(t-1))\). Otherwise use the first 5000 cut covers with \(b_0=3.81,\ c_0=1.05,\ a_0=b_0t/c_0\). Since \(5.43<qb_0/c_0\), the threshold \(a_0\) is at least \(qz\). Each cut's expected normalized excess at that threshold is bounded by \(\theta\), as its remaining height is at most \(j-1\). The squared coverage error is at most \(205/5000\) as before. The three error terms after division by \(b_0\) are bounded in total by
\[
 \frac{205}{4(4-b_0)b_0\cdot5000}+\frac4{7500}
            +\frac{1.40\,v}{4c_0(c_0-1)}<0.029 .
\]
This proves (6), including arbitrarily large remaining heights.

Every positive excess at \(q^2z\) requires a hit. Multiplying (6) by the upper hit level and the hit probability now gives
\[
 \frac{T_2}{\delta}
 \le \frac{2.1}{6}\,5.43
       \frac{2.1\delta/3.81+0.029}{5.35-q\cdot3.27+q\delta}
 <0.30 .
\]
The displayed fraction is increasing in \(\delta\) and the final comparison uses \(0.125\). This contradicts the supposition. The case \(\delta=0\) follows from (2), completing (4).

## A band and a peak

From (3) and (4),
\[
             d_n\ge L_k(m):=\frac{2-m}{m}\{m-1+h_k(2+m)\}.      \tag{7}
\]
For \(k=13\) the right side exceeds \(1/5\) on the whole interval \([1.19,1.27]\). To check this exactly use the supporting line of \(h_{13}\) at \(3.20\) on the first part up to \(m=1.23\), then at \(3.25\) on the rest. The value and a supporting slope at \(x\) are \(h_{13}(x)\) and \(-\Pr(C'_{13}\ge qx)/2\). Substitution in (7) gives a concave function on each part, as the constant term inside braces is negative. Checking the four endpoint values suffices. [The verifier](distance_peaks.py) generates all 16,384 level-13 singleton paths literally. It also checks (2) against raw word counts and uses rational arithmetic for every inequality.

Take the first \(n\) with \(P(n)\ge1.23251\cdot3^j\). The counts have \(P(n+1)/P(n)\to1\) by the gap proof, so these \(m\) tend to \(1.23251\). Continuity in (7) gives the limsup bounds by evaluating \(L_{13}\) and \(L_{30}\) at that rational argument. The latter histogram represents \(2^{31}\) paths and is independently checked for its total mass and mean. The estimate uses a fixed tree throughout the limiting argument.

## How often the band occurs

Extend the centered count to a continuous convex function for \(X\ge4\),
\[
       M(X)=\sum_{i\in\mathbb Z}2^i E(X-q^i A_i)_+ ,
       \qquad A_i=4\quad(i<0).
\]
The negative indices sum to \(X-2\), so \(M(n+3)=P(n)\). Jensen after shifting the index gives \(M(qX)\ge3M(X)\). In the other direction put \(r=1.498\). The same interval inequality as above implies \(q^{i+1}A_{i+1}\ge r q^i A_i\) for all sufficiently large \(i\), uniformly on the tree, since \((3-1/550)/2>r\) and the unnormalized padded lengths grow at least geometrically. For the remaining levels both hinges in the comparison are eventually affine, and the means grow by \(q\). Thus for all sufficiently large \(X\)
\[
 M(rX)\le2rM(X),\qquad
 \frac{X M'_+(X)}{M(X)}\le\frac{2r-1}{r-1}<4.01.
\]
For the width estimate below use the same upper bound \(4.01 M(X)/X\) on the **secant slope from \(X\)** to any point at most \(rX\), by convexity.

Let \([a_j,b_j]\) be the inverse image of \([1.19,1.27]3^j\). The function is strictly increasing. We have \(a_{j+1}\le q a_j\) and, for sufficiently large \(j\),
\[
        b_j-a_j\ge \eta a_j,\qquad
        \eta=(1.27/1.19-1)/4.01 .
\]
The latter is immediate if \(b_j>r a_j\), and otherwise follows from the secant estimate. At \(a_j\) the total length covered by earlier bands divided by \(a_j\) is at least \(\eta\sum_{\ell=1}^{j-j_0}q^{-\ell}\), starting with any sufficiently late \(j_0\). Between these left endpoints the covered proportion first increases and then decreases. Integer rounding costs \(O(\log X)\) sites in total, since the upper growth estimate makes \(M\) polynomially bounded. The shift from \(X\) back to \(n\) is constant. The lower density is therefore at least \(\eta/(q-1)=1600/47719\), as asserted.
