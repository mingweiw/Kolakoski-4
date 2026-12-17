# Two nearly equal parity lists and all ordinary frequencies

17 December 2026 · Proposed proof for review

Let \(W=221121\ldots,\ K=1W\). Use zero-based indices and \(S(i)=\sum_{p<i}W_p\). Take \(t=2^N\) starting indices and at each \(0\le i<t\) form the \(N\)-bit string
\[
                 b(i)=\big(i,S(i),\ldots,S^{N-1}(i)\big)\pmod 2 .
\]
For two starts count how many coordinates differ, the Hamming distance of the strings. Let \(P_j\) count ordered pairs at distance \(j\), including the \(t\) self-pairs at distance zero. No distribution of labels is required.

**Theorem 1.** Every finite word has its canonical ordinary frequency in \(W\) and \(K\) if
\[
      \boxed{\qquad NP_0+2P_2\ \le\ (1+o(1))N^2\,2^N .\qquad}       \tag{1}
\]
In particular ordinary half-density would follow. The inequality in the other direction, with the factor **exactly one**, always holds. For example it suffices that
\[
        P_0=o(N\,2^N),\qquad P_2\le(1+o(1))\binom N2\,2^N .
\]
These conditions permit a positive proportion of the strings to be repeated or missing. They are unproved. The [finite comparison](hamming_data.md) checks the statistics by an integer transform.

**Theorem 2.** An alternative allows a substantially higher collision count. Put \(d=2\lfloor 3N/40\rfloor\). The same conclusion follows from
\[
  \boxed{\quad
    P_0\le 2^{(1.1+o(1))N},\qquad
    P_d\le(1+o(1))\binom Nd\,2^N .
  \quad}                                                           \tag{2}
\]
In this second test about 15 percent of the bits are different. A single weighted inequality combining these two counts is given below.

## 1. A finite comparison for any data

Use arbitrary \(H\)-bit strings attached to \(T>0\) indices. Allow repetitions. Put \(p(x)\) equal to the fraction of the strings equal to \(x\). For any coordinate set \(J\) let \(p_J\) be the probability on those coordinates alone. Define
\[
       V(J)=2^{|J|}\sum_y p_J(y)^2-1,\qquad
       R_j=\frac{2^H P_j}{T^2\binom Hj}.
\]
Here \(P_j\) is defined using these \(H\) bits and \(T\) indices. Thus \(V(J)\) is the mean squared relative error from uniformity, averaged over the possible strings on \(J\). Twice the total variation distance from uniformity is at most \(\sqrt{V(J)}\).

Pick one index uniformly, then flip one independently and uniformly chosen coordinate. Let \(p'\) be the output law. For two independent repetitions of the experiment the outputs agree in exactly the following ways.

* Equal inputs need the same coordinate, of probability \(1/H\).
* Inputs differing at two coordinates need the two flips to be those coordinates in either order, of probability \(2/H^2\).

No other distance qualifies. Hence for \(H\ge2\)
\[
      2^H\sum_x p'(x)^2-1
       =\frac{R_0}{H}+\frac{H-1}{H}R_2-1=:B_H\ge0 .                 \tag{3}
\]
For each \(A\subseteq\{1,\ldots,H\}\) put
\[
            u_A=\sum_x p(x)(-1)^{\sum_{i\in A}x_i},\qquad
            U_k=\sum_{|A|=k}u_A^2 .
\]
The bit characters are orthonormal for the uniform law, by cancellation in any coordinate on which two characters differ. Thus \(U_0=1,\ \sum U_k=R_0\) and \(V(J)=\sum_{\varnothing\ne A\subseteq J}u_A^2\). After the flip the coefficient \(u_A\) is multiplied by \(1-2|A|/H\). It follows that
\[
      B_H=\sum_{k=1}^H(1-2k/H)^2 U_k,\qquad
      \sup_{|J|\le m} V(J)\le \frac{B_H}{(1-2m/H)^2},
                       \quad 0\le m<H/2 .                           \tag{4}
\]
This is uniform over choices of the bits, including a choice after the data are seen. It also controls the sum of squared biases over **all** nonempty subsets of size at most \(m\), with the same bound. The strict restriction on \(m\) is necessary for a result on arbitrary strings. When \(H\) is even, a probability uniform on one parity constraint involving \(H/2\) bits has \(B_H=0\) and \(V(J)=1\) on those bits.

Take \(H=N,\ T=2^N\). Equation (1) says \(B_N\to0\), so the first \(m\) bits tend to uniform for every fixed \(m\). In fact (4) applies up to every fixed fraction smaller than \(1/2\). The [parity theorem at powers of two](plain_clocks.md) proves Theorem 1, including the passage to **all** ordinary prefix lengths.

## 2. The distance distribution

Define the binary Krawtchouk numbers by
\[
          K_d(k)=[z^d](1-z)^k(1+z)^{H-k},\qquad
          r_k=K_d(k)/\binom Hd .
\]
Start at an arbitrary bit string and flip a uniform subset of size \(d\). The mean sign change of a \(k\)-bit character is \(r_k\), by counting its intersection with that subset. Thus the inner product of the original and transformed densities relative to uniform is
\[
        \boxed{\qquad R_d=1+\sum_{k=1}^H r_k U_k .\qquad}            \tag{5}
\]
Indeed the second string must be at distance \(d\) from the first, and each point at that distance has chance \(1/\binom Hd\). For \(d=2\) this also gives (3)–(4).

Three facts about these coefficients will suffice.
\[
  r_0=1,\qquad r_{H-k}=(-1)^d r_k,\qquad
  \sum_{k=0}^H \binom Hk r_k^2=2^H/\binom Hd .                       \tag{6}
\]
The reflection follows by complementing the character set, and the sum by applying orthogonality to the probability uniform on the sphere of radius \(d\). Moreover
\[
            (H-k)r_{k+1}=(H-2d)r_k-k r_{k-1}\quad(0\le k<H).        \tag{7}
\]
For this identity take \(H\) signs with \(d\) negatives in random order. The expected product of the first \(k\) is \(r_k\). Multiply that product by the total sign sum and split the result according to the first \(k\) and the remaining terms. The \(r_{-1}\) term has coefficient zero.

## 3. A bound on the negative part

Take any **even** \(d\le3H/20\) and \(H\ge2\). Until \(k>H/7\), (7) gives by induction
\[
      r_{k+1}\ \ge\ \frac{7H/10-(5/2)k}{H-k}\, r_k
                     \ \ge\ \frac25\, r_k .
\]
Indeed \(r_1\ge7/10\). Reflection gives the same positivity at the other end. In the remaining range the binomial coefficient \(\binom Hk\) is at least \(\binom H{\lceil H/7\rceil}\). Thus every negative \(r_k\) has absolute value bounded by
\[
         c_{H,d}=\sqrt{\frac{2^H}{\binom Hd\binom H{\lceil H/7\rceil}}}.
\]
Equations (5) and (6) give the finite inequality
\[
 \boxed{\displaystyle
    \sup_{|J|\le m} V(J)
       \le(5/2)^m\big[R_d-1+c_{H,d}(R_0-1)\big],
                        \qquad m\le H/7 .}                          \tag{8}
\]
For \(d=2\lfloor3H/40\rfloor\), we have \(c_{H,d}=2^{-(a+o(1))H}\) with
\[
     a=\tfrac12\big[h_2(3/20)+h_2(1/7)-1\big]>1/10,
\]
where \(h_2\) is the binary entropy in bits. This follows from the binomial growth formula. Equivalently use that the largest term in a binomial law with integer mean is at its mean and lies between \(1/(H+1)\) and 1. The strict numerical comparison follows from
\[
            20^{140}7^{140}>2^{168}(3^3 17^{17})^7 6^{120}.
\]
Now (2) with \(H=N,\ T=2^N\) gives \(R_d\le1+o(1)\) and \(c_{H,d} R_0\to0\). This proves Theorem 2 by (8) and the same parity theorem. In particular the single upper bound \(R_d+c_{H,d}(R_0-1)\le1+o(1)\) suffices. In computing (8) one can replace \(c_{H,d}\) by the actual largest negative magnitude, or by zero if all coefficients are nonnegative.

## 4. Variants and growth rates

For either test we can retain only the positions carrying a 1 or only those carrying a 2. Take \(T\) equal to the number retained and use the ratios \(R_j\), with \(H\to\infty\) arbitrary. The parity theorem applies to that single sampling rule. Equations (3) and (8) need no change. In particular the second test permits \(H\) **larger** than the logarithm of the sample size. For example take \(H=\lfloor10N/9\rfloor\), keep all \(2^N\) starts and assume \(P_0\le 2^{N+o(N)}\) and \(R_d\le1+o(1)\) at \(d=2\lfloor3H/40\rfloor\). The factor \(R_0\le2^{H/10+o(H)}\) still suffices, though the fraction of all possible lists ever seen in this sample tends to zero.

Here is a rate consequence. Suppose \(H=N\) and the bracket in (8) is at most \(2^{-\delta N+o(N)}\) for some \(\delta>0\). At the first \(m=\lfloor bN\rfloor\) bits, where \(0<b<1/7\) and \(\sigma=\delta-b\log_2(5/2)>0\), the mean square error is at most \(2^{-\sigma N+o(N)}\). Since \((|x|-\eta)_+\le x^2/\eta\) for each \(\eta>0\), the [one-sided count argument](count_tails.md) then gives uniform calibration of \(S^j(t)\) for \(j=O(\log t)\) at all \(t\). With the notation there, the ordinary window threshold obeys
\[
                 \beta\ge
           \frac{\chi}{\log(3/2)+\max\{\log2/b,\ J/\sigma\}} .
\]

These are sufficient estimates. If every ordinary frequency is canonical, some slowly growing sequence \(H\) gives \(R_0\to1\) by taking one fixed height at a time. Then (4) and (5) give both tests on that sequence. No converse with \(H=N\) has been proved.

## 5. One integer weight per pair

If one bit matches, give it weight 3. If it differs, give it weight 1. Multiply along the list. Let \(S_H^\circ\) be the sum of the resulting weights over all ordered pairs. For any data,
\[
 S_H^\circ=\sum_{d=0}^H3^{H-d}P_d,\qquad
 \boxed{\quad \frac{S_H^\circ}{2^H T^2}
       =1+\sum_{k=1}^H2^{-k}U_k\ \ge\ 1 .\quad}                    \tag{9}
\]
In fact a single weight is \(2+(-1)^{x_i+y_i}\). Expand the product and average over two independent draws from the empirical law. Each term gives a squared character average. Thus at \(H=N,\ T=2^N\) the single upper bound \(S_N^\circ\le(1+o(1))8^N\) suffices for all ordinary canonical frequencies. One can again take a single digit and adjust \(T\). The calculation permits arbitrary \(H\to\infty\) if the relative excess tends to zero. For example independent uniform sampling has expected excess \(((3/2)^H-1)/T\), which tends to zero for \(T=2^N,\ H=\lfloor5N/3\rfloor\). This illustration supplies no independence assumption on \(W\).

Here is a form with a **converse** for the specific heights through \(N\). Choose any fixed \(0\le w<1\). At height \(h\) let \(d_h(i,j)\) count mismatches within the first \(h\) coordinates. As usual \(0^0=1\). Compute
\[
 \begin{split}
   Z_h(w)&=\sum_{i,j} w^{d_h(i,j)}-\left(\frac{1+w}{2}\right)^h T^2,\\
   Z^\ast_N(w)&=\sum_{h=1}^N \frac{Z_h(w)}{h(h+1)} .                \tag{10}
 \end{split}
\]
The retained starts are the same at every height.

**Theorem 3.** For each of the three sampling rules, ordinary canonical frequencies for every word are equivalent to \(Z^\ast_N(w)=o(T^2)\). If for \(0<\delta\le1\) we have \(Z^\ast_N(w)\le 2^{(2-\delta)N+o(N)}\), the [ordinary window exponent](count_tails.md) satisfies
\[
         \beta\ \ge\
          \frac{\chi}{\log(3/2)+(\log(2/(1-w))+J)/\delta}.          \tag{11}
\]
In the rate hypothesis one may omit the denominators \(h(h+1)\) without any change of exponent. The finite tests below use \(w=0\) and \(w=1/3\).

**Proof.** Write \(\rho=(1+w)/2,\ \lambda=(1-w)/(1+w)\). Expand the per-coordinate weight \(\rho(1+\lambda(-1)^{x_i+y_i})\) as in (9). At each \(h\), calculate \(U_k\) for those \(h\) coordinates. This gives
\[
    0\le Z_h(w)/T^2=\rho^h\sum_{k=1}^h\lambda^k U_k\le1,\qquad
    V(\{1,\ldots,h\})\le \left(\frac{2}{1-w}\right)^h Z_h(w)/T^2 .
\]
The unweighted equality test corresponds to \(w=0\), with \(Z_h(0)\) exactly the sum of squared deviations of the list counts from their mean. At \(w=1/3\), multiplying \(Z_h(w)\) by \(3^h\) gives the excess \(S_h^\circ-2^h T^2\).

Nonnegativity gives one direction at each fixed \(h\). For the other, uniformity at every fixed height gives \(Z_h(w)/T^2\to0\) term by term. The tail past \(h=L\) in the normalized sum is at most \(1/(L+1)\). The [parity theorem](plain_clocks.md) proves the equivalence. For the rate take \(h=\lfloor aN\rfloor\) with \(a<\delta/\log_2(2/(1-w))\). The retained sample has size comparable to \(2^N\) since neither digit occurs three times consecutively. The displayed variance is at most \(2^{-\sigma N+o(N)}\), where \(\sigma=\delta-a\log_2(2/(1-w))\). Use the [count-tail estimate](count_tails.md) as in §4. For \(J>0\) take \(a=\delta\log2/(\log(2/(1-w))+J)\), giving \(J/\sigma=\log2/a\). For \(J=0\) let \(a\) approach its upper bound from below. This proves (11).

The implication (9) uses just one list length. The equivalence (10) has a bounded tail even on completely degenerate data. The open issue for both power tests is an upper estimate as the sample size increases.
