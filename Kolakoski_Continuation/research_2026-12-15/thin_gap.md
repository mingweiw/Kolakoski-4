# Polynomially small phase gaps and a gain in smooth complexity

16 December 2026

The phase criterion can use an inverse moment in place of the shortest tile. This allows the successful gaps to tend to zero. A second consequence is a conditional improvement from an upper bound with a power of a logarithm to an asymptotic formula with a **power saving**.

Use \(q=3/2,\ d_0=\log2/\log q,\ \gamma=1+d_0\). Let \(P(n)\) count all length-\(n\) smooth words. Write \(X_j=L_j(2,\phi)/q^j\) for normalized length from seed 2 at fair entering colors, \(C_{j,s}=E X_j^{-s}\) and \(A_j\) for the canonical physical mean square of the average digit sign in a \(j\)-tile. The [odd gap](phase_gap.md) \(\delta_j\) uses uniform, unweighted phases.

## The two main implications

1. Suppose \(P(n)=o(n^\gamma(\log n)^{d_0/2})\), and there is **any** \(g>0\) such that the heights with \(\delta_j\ge g\) have bounded gaps. Then \(A_j\) decays exponentially, the canonical horizontal law is ergodic, and for some \(c>0\)
\[
       P(n)=(n+3)^\gamma F\left(\log_q\frac{n+3}{6}\right)
                            +O(n^{\gamma-c}).                       \tag{1}
\]
Here \(F\) is the positive continuous one-periodic function in the [dilation theorem](dilation.md). Its nonconstancy follows under the stronger [explicit gap hypothesis](oscillation.md). The present argument uses no numerical lower threshold on \(g\).
2. Suppose \(P(n)\le n^\gamma(\log n)^{o(1)}\) and, for all large \(h\), \(\delta_h\ge g h^{-a}\) for some \(g>0\) and \(0<a<\log2/\log3\). For **every** \(0<\alpha<1-a\log_2 3\), the canonical horizontal law is ergodic and
\[
       A_j=O(e^{-c j^\alpha}),\qquad
       P(n)=(n+3)^\gamma\left[
               F\left(\log_q\frac{n+3}{6}\right)
                       +O(e^{-c(\log n)^\alpha})\right].            \tag{2}
\]
The constant \(c>0\) may depend on the hypotheses and \(\alpha\). For instance a gap at least \(g/\sqrt h\) allows \(\alpha=1/5\).

These are conditional statements. Neither the required control of word counts nor the asymptotic spectral bounds have been established. A bounded subsequence of \(P(n)/n^\gamma\) would suffice on the counting side of either implication by dilation.

In either statement take the displayed \(\alpha\), with \(\alpha=1\) in the first. As in [the transfer argument](spectral_decay.md), \(\log n_N=o(N^\alpha)\) in probability would give **all canonical word frequencies** for \(W\) and \(1W\), where \(n_N\) is the full \(N\)-address multiplicity of a uniform site of the \(2\cdot3^N\) prefix. Under the additional bound \(\log E n_N=o(N^\alpha)\), for every large \(M\) and all \(n\le\exp(c'(\log M)^\alpha)\) the empirical length-\(n\) law at the first \(M\) starts would be within \(\exp(-c'(\log M)^\alpha)\) in total variation of the canonical law, for some \(c'>0\).

## More general hypotheses

Let \(0\le\eta<1,\ a\ge0\). Suppose every sufficiently large \(H\) admits an \(h\) with
\[
      5\le H-h\le 5+L H^\eta,\qquad \delta_h\ge g H^{-a} .          \tag{3}
\]
For some \(s>0\) assume either of the following conditions.

* If \(a=0\), assume \(C_{j,s}=o(j^{s/2})\), and take \(\alpha=1-\eta\).
* If \(a>0\), assume \(C_{j,s}\le j^{o(1)}\), and take
\[
                  0<\alpha<1-\eta-a(1+1/s).                       \tag{4}
\]

Then the stated decay for \(A_j\), ergodicity and the transfer conclusions hold. If additionally \(C_{j,s}=O(j^\kappa)\) for some \(0\le\kappa<\alpha\), then for some \(\epsilon>0\)
\[
                         \sup_j C_{j,s+\epsilon}<\infty.           \tag{5}
\]
When \(s\ge d_0\) this gives the formula for \(P(n)\) in (2). To obtain the two opening statements apply [the finite entropy comparison](finite_restart.md), equation (2), at \(s=d_0\) and \(n=\lceil q^j\rceil\). In the first statement one can take \(\kappa=d_0/2<1\). In the second, \(1+1/d_0=\log_2 3\).

## 1. Two cutoffs in the phase comparison

For an observable \(f\), bounded by 1, on the digit and first \(d\) trits, suppose first that it is odd in the digit. Let \(U_h\) be its average in the whole \(h\)-tile and \(b_h=(E_\rho U_h^2)^{1/2}\) for \(h\ge d\), with \(b_h=1\) below \(d\). These numbers are nonincreasing. For the digit sign \(b_h^2=A_h\).

Fix \(h\ge m+d\), \(m\ge1\), and write
\[
 r_j=X_j/X_m,\quad F_h=\sqrt{r_h}\,U_h(2,\phi),\quad
 p(t)=\Pr\{X_m<t\}.
\]
For every subdivision \(m=k_0<\cdots<k_l=h\) put
\[
     T=\sum_{i=1}^l b_{h-k_i}\sqrt{A_{k_{i-1}}-A_{k_i+4}} .
\]
For arbitrary \(c,c_*>0\), with an absolute constant \(K\),
\[
 \begin{split}
 \|F_h\|_2^2&\ge (1-p(c_*)) b_{h-m}^2
                  -2c_*^{-1}(b_{h-m}^2-b_h^2),\\
 \sqrt{\delta_h}\,\|F_h\|_2
       &\le K\left[
        c^{-1/2}\left(\sqrt{b_h^2-b_{h+5}^2}+T\right)
            +\sqrt{p(c)}\, b_{h-m}\right].                          \tag{6}
 \end{split}
\]
The two cutoffs can differ. In particular the long loss over \(m\) steps in the first line need not be multiplied by an inverse gap.

Here are the changes in the [comparison with a subdivision](spectral_decay.md). For the first line, keep only \(X_m\ge c_*\). Before the Jensen loss the conditional squared average at this subdivision has expectation \(b_{h-m}^2\) on **each** history through \(m\), by equation (4) of that proof with \(r_m=1\). The loss after restriction is bounded by the unrestricted loss for fair seeds divided by \(c_*\) and multiplied by 2 to keep seed 2. This proves the lower bound.

For each of the two comparisons \((\phi,\psi)=(\phi,g_2\phi),(\phi,g_1g_2\phi)\), keep the event that both depth-\(m\) normalized lengths are at least \(c\). The event is known before the \(m\)-th orientation, from either endpoint. All martingale increment identities in the edge comparison therefore hold after multiplication by this event. In the harmonic-mean bound replace the two denominators by their lower bound \(c\), and discard the indicator on the resulting nonnegative loss. The unrestricted estimates of the earlier proof apply with \(c\) in place of the minimum. The discarded event has probability at most \(2p(c)\). There the norm of **each** endpoint function is at most \(\sqrt{2p(c)} b_{h-m}\) by the same conditional Jensen estimate. Use the triangle inequality, then pass from the two comparisons to the two graph generators. This proves (6).

## 2. A fixed successful gap

Suppose \(a=0\). By [the finite entropy estimate](finite_restart.md),
\[
             A_m=O(C_{m,s}^{1/s}/m)=o(m^{-1/2}).
\]
Take \(c_*=c=m^{-1/2}\), so \(p(c)\le C_{m,s}c^s=o(1)\). For a sufficiently large fixed \(m\), (6) gives
\[
 b_h\le D\sqrt{b_{h-m}^2-b_{h+5}^2}+C T,\qquad C\sqrt{A_m}<1 .    \tag{7}
\]
Indeed the first line gives a lower bound for \(\|F_h\|_2\) by \(\sqrt{1-p(c)}b_h\) minus the square root of the loss. On the right of the second line use \(b_{h-m}\le b_h+\sqrt{b_{h-m}^2-b_{h+5}^2}\). Absorb the small multiple of \(b_h\) and note that \(C=O_g(c^{-1/2})\). Now (7) is exactly the hypothesis used from equation (3) onward in [the propagation argument](spectral_decay.md), after division by the constant gap factor. It gives \(b_H=O(e^{-\lambda H^\alpha})\) for the digit and the uniform address estimate there, with \(\alpha=1-\eta\).

## 3. Polynomially small gaps

Assume (4) and \(C_{j,s}\le j^{o(1)}\). By (1) of the finite entropy comparison, \(A_j\le j^{-1+o(1)}\). Choose constants \(v>a/s,\ 0<b<1,\ \theta>0,\ r>0\) with
\[
      a+v+\eta<1-\alpha,\qquad (a+v)/b<\theta,\qquad
      \theta+r<1-\alpha.                                          \tag{8}
\]
This is possible by first choosing \(v\) near \(a/s\) and \(b\) near 1. In (6) use
\[
          m=\lfloor H^\theta\rfloor,\qquad
          c=H^{-v},\qquad c_*=H^{-r}.
\]
Thus \(p(c)=o(H^{-a})\), \(p(c_*)=o(1)\).

### The digit estimate

Now \(b_j=\sqrt{A_j}\). Choose \(B>2\sup_j (j+1)^{b/2}b_j\). We claim, for some \(0<\lambda\le1\),
\[
                 b_j\le B(j+1)^{-b/2}e^{-\lambda j^\alpha}.       \tag{9}
\]
Take \(H\) at the first violation and choose \(h\) from (3). In what follows the bounds as \(H\to\infty\) are uniform in \(0<\lambda\le1\). For \(1\le t=O(m+1)\) the earlier estimates in (9) give
\[
     b_{h-t}^2/b_H^2-1=O((t+H^\eta)H^{\alpha-1}) .                 \tag{10}
\]
This follows by the mean value theorem in the exponent and \(h/H\to1\). It holds also at \(t=0\). If \(\eta>\theta\) choose \(r\) smaller if necessary so \(\eta+r<1-\alpha\). The first line of (6) now gives \(\|F_h\|_2\ge(1-o(1)) b_H\). Divide the second line by \(\sqrt{\delta_h} b_H\). The discarded part costs \(o(1)\). By (8) and (10) the local term costs \(O(H^{(a+v+\eta+\alpha-1)/2})=o(1)\).

It remains to make \(H^{(a+v)/2}T/b_H=o(1)\). The part from \(m\) to \(h-m\) is split into \(O(\log H)\) intervals \([x,x']\) with
\[
                 y=h-x',\qquad x'-x\le \tau\min(x,y)
\]
for fixed \(0<\tau<1\) satisfying \(\alpha(1+\tau)<1\). For example work toward \(\lfloor h/2\rfloor\) from each end using the integer part of \(\tau\) times distance from the nearer endpoint of \([0,h]\), shortening the final step. By concavity,
\[
              h^\alpha\le x^\alpha+y^\alpha .
\]
Indeed if \(x\le y\), then \(h^\alpha-y^\alpha\le\alpha(1+\tau)xy^{\alpha-1}\le x^\alpha\), and the other case is symmetric. The summand divided by \(b_H\) is at most
\[
 \frac{b_y b_x}{b_H}
  \le B\left(\frac{H+1}{(x+1)(y+1)}\right)^{b/2}
                          e^{\lambda(H^\alpha-h^\alpha)}
     = O(B m^{-b/2}).
\]
Here \(\max(x,y)\ge h/(2+\tau)\) and \(H^\alpha-h^\alpha=o(1)\). By (8) the logarithmic number of terms is harmless.

For the last part from \(h-m\) to \(h\), work backwards at distances \(0,1,2,4,\ldots\), ending at \(m\). On an interval \([h-t,h-y]\) we have \(t\le2(y+1)\). Use \(b_y=O((y+1)^{-b/2})\) and
\[
 \frac{\sqrt{A_{h-t}-A_{h-y+4}}}{b_H}
       \le \sqrt{b_{h-t}^2/b_H^2-1}.
\]
By (10) the ratio for this summand is
\[
    O\left(H^{(\alpha-1)/2}
                    (m^{(1-b)/2}+H^{\eta/2})\right).
\]
Again the \(O(\log H)\) terms, even multiplied by \(H^{(a+v)/2}\), give \(o(1)\). For the first power use \(a+v+\theta(1-b)<\theta<1-\alpha\). This contradicts the lower bound from (6). Hence all sufficiently large first violations are impossible. Decrease \(\lambda>0\) to cover the finite initial range using the strict choice of \(B\). This proves (9).

### Other observables

For an odd address function return to the general \(b_j\). With \(0<\beta<\lambda\) we get
\[
           b_H\le B_1 e^{\beta(d^\alpha-H^\alpha)}
\]
with \(B_1\) uniform in \(d,f\). At a first violation the norm and local estimates above remain valid, since the earlier ratios are now bounded by the exponential factor alone. If \(h<m+d\) the difference \(H^\alpha-d^\alpha\) is bounded, handled by increasing \(B_1\). Otherwise take unit steps in (6) from \(m\) to \(h\). The summand at \([x,x+1]\) divided by \(b_H\) is at most
\[
   B e^{-\lambda x^\alpha+\beta(H^\alpha-(h-x-1)^\alpha)}
                       =O\big(e^{-(\lambda-\beta)x^\alpha}\big)
\]
by subadditivity and \(H^\alpha-h^\alpha=o(1)\). This uses the earlier bound also below \(d\), where \(b_j=1\). The sum from \(m\) is smaller than any fixed inverse power of \(H\), giving the contradiction as before.

Decompose a centered bounded address function into its odd and even parts. Summing the even part on each complete run gives a centered parent function of one less trit, with sup norm at most doubled. The \(L^2\) cost under physical weights from the parent mean to the child mean is at most \(q^{-1/2}\). Iterating as in [equations (10)–(12)](spectral_decay.md) gives \(O(e^{4d-\beta H^\alpha})\) for the norm of the whole tile mean. The same stationarity and truncation argument there proves ergodicity and the two conclusions for classical prefixes.

## 4. Improving a moment at the same order

Assume that \(A_j\le B e^{-c j^\alpha}\) and \(C_{j,s}=O(j^\kappa)\) with \(\kappa<\alpha\). It is important to control the endpoint \(s\), since a smaller order might no longer give the desired complexity estimate.

Fix a finite horizon \(n\). In [the negative-moment improvement](weak_tails.md) the conditional bound (6) there holds with \(K=K_0 C_{n,s}\), where \(K_0\) depends just on \(s\), at all starting histories through \(n\). Indeed at heights at least three use the fixed lower proportion of 2's and conditional Jensen. At the two smaller heights use their fixed positive probabilities and bounded lengths. Repeating the first-crossing argument and Doob's inequality there, for \(0<\epsilon\le1\),
\[
 E X_n^{-s-\epsilon}
       \le C_{n,s}+4 K_0 C_{n,s}\,q^s
                    \frac{\epsilon}{s+\epsilon}E X_n^{-s-\epsilon}.
\]
All moments are finite at this horizon. Choose \(\epsilon_n=c_1/(1+C_{n,s})\) with \(c_1>0\) sufficiently small for the last coefficient to be at most \(1/2\).

Write \(U_n\) for the digit average at seed 2. With \(z_n=\epsilon_n/(1+s+\epsilon_n)\), Taylor on \([2/3,4/3]\) and Hölder give
\[
 \begin{split}
  0\le C_{n+1,s}-C_{n,s}
   &\le K_s E X_n^{-s} U_n^2\\
   &\le K_s (2 C_{n,s})^{1-z_n}(2A_n)^{z_n}.
 \end{split}
\]
Use \(|U_n|\le1,\ E X_n U_n^2\le2A_n\) and
\((-s-\epsilon_n)(1-z_n)+z_n=-s\). Since \(z_n\gtrsim n^{-\kappa}\), the increments are summable. Thus \(C_{n,s}\) is bounded, and we can take a fixed positive improvement in the preceding argument. This proves (5).

## 5. Convergence to the profile

Suppose (5) holds with \(s\ge d_0\). Let \(Z_j=(B_j+4)/(6q^j)\) be the padded length martingale of [the oscillation calculation](oscillation.md), with limit \(Z\), and \(V_j=\Delta_j/(B_j+4)\). The disjoint descendant calculation there gives
\[
              E Z_j V_j^2\le\tfrac13\sum_{i=0}^j q^{-i}A_{j-i}
                                  =O(e^{-c_2 j^\alpha}).
\]
In particular \(E|Z_{j+1}-Z_j|=\tfrac13 E Z_j|V_j|\) decays at a stretched exponential rate by Cauchy–Schwarz. Summing the tail gives \(E|Z_j-Z|=O(e^{-c_3 j^\alpha})\). The [embedding comparison](weak_tails.md) bounds the inverse moments of \(Z_j,Z\) at some order \(p>d_0\).

Let \(F_j\) denote the function obtained by replacing \(Z\) by \(Z_j\) in the limit profile. The integrand is \(z^{-d_0}F_0(t-\log_q z)\) with \(F_0\) bounded, Lipschitz and periodic. Truncating \(z\) from below at \(e^{-u j^\alpha}\) costs \(O(e^{-(p-d_0)u j^\alpha})\) in expectation at either variable. The truncated function has Lipschitz constant \(O(e^{(d_0+1)u j^\alpha})\) uniformly in \(t\). With \(u>0\) small this proves \(\|F_j-F\|_\infty=O(e^{-c_4j^\alpha})\).

Finally write \(n+3=6 q^{m+t}\), \(0\le t<1\), and take \(j=\lfloor m/2\rfloor\). For every generation \(i<j\) the hinge in [the dilation sum](dilation.md) is linear on both the actual variable and \(Z_j\). Indeed \(Z_i\le(4/3)^i\) at nonnegative heights by the one-step bound, \(Z_i=1\) at negative heights, and \(q^{m-j}\ge(4/3)^j\). For \(i\ge j\) apply conditional Jensen from \(Z_j\) to \(Z_i\), and for the upper bound from \(Z_i\) to \(Z\). Thus \(F_j(t)\le R(n)\le F(t)\), with \(R(n)=P(n)/(n+3)^\gamma\). This proves (2), including the power saving in (1) when \(\alpha=1\).
