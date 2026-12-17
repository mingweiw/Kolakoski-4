# Counting smooth words at a fixed derivative height

16 December 2026 · Proposed proof for review

Take each nonempty finite smooth word \(v\) once, without prescribing its length. Let \(H(v)\) be the first number of trimmed derivatives needed to reach length zero or one and \(e(v)\) this final length. Write \(q=3/2\). Let \(L_j\) be the output length after \(j\) literal integrations of the **digit 2** with independent fair entering colors. Use the [full-language pressure](complexity.md)
\[
                    \Psi(t)=\lim_j j^{-1}\log E L_j^t .
\]
This note counts the **full** language. The proof does not require any of these words to occur in the classical sequence.

**Theorem.** For every real \(s\), with constants independent of \(h\ge1\),
\[
 \boxed{\quad A_h(s):=\sum_{H(v)=h}|v|^s
                    \asymp_s 2^h E L_h^{s+2} .\quad}                \tag{1}
\]
In particular \(h^{-1}\log A_h(s)\to\log2+\Psi(s+2)\). With the canonical stationary measure \(\rho\), there is also the exact harmonic limit
\[
 \boxed{\quad
       \lim_h 3^{-h}\!\!\sum_{H(v)=h}\frac{2^{-e(v)}}{|v|}
                    =\chi=\log q+J .\quad}                        \tag{2}
\]
Here \(J\ge0\) is the [component entropy term](speed.md). Equality \(\chi=\log q\) holds precisely when almost every horizontal component of \(\rho\) has balanced digits. This condition concerns the components of \(\rho\), with no inference that a particular ray is typical.

Some consequences are worth separating.

* \(A_h(-2)\asymp 2^h\) and \(A_h(-1)\asymp 3^h\), since \(E L_h=2q^{h-1}\) for \(h\ge1\).
* The total \(A_h(0)\) is at least a constant times \((9/2)^h\). Equality of exponential rates is equivalent to \(\Psi(2)=2\log q\). A bounded ratio \(A_h(0)/(9/2)^h\) is equivalent to a bounded second moment for \(L_h/q^h\). These are distinct tests.
* If a word of height \(h\) is drawn with weight proportional to \(|v|^s\), every point outside
  \[
       [\Psi'_-(s+2),\Psi'_+(s+2)]
  \]
  at distance at least \(\epsilon>0\) has exponentially small total probability for \(\log |v|/h\). Indeed apply the exponential Markov inequality with \(A_h(s\pm t)/A_h(s)\) and a sufficiently small fixed \(t>0\). In particular differentiability gives a typical speed. This argument does not require differentiability at all parameters.

## 1. The next change of height

For a ray \(x\) let \(H_n(x)\) be the height of its length-\(n\) prefix. Put
\[
             T_i(x)=\min\{n\ge1:H_n(x)>i\}.
\]
The height begins at zero at \(n=1\), increases by at most one at each extension, and tends to infinity. In fact \(T_0=2\) and the \(T_i\) diverge uniformly. See [the extension rule](sequential.md), or use the strict decrease in length of the trimmed derivative at lengths at least two for the latter assertion.

Let \(y=D^+x\) record the run lengths, discarding the first run if it is a singleton. Denote that deletion by \(l=1\), taking \(l=0\) otherwise. Under \(\rho\) the law of \(y\) is \(y_0\,d\rho(y)/q\). To see this, fix a nonempty smooth prefix \(w\) of \(y\). Choose the initial color of \(x\) freely. If \(w_0=1\), a leading singleton is compulsory. If \(w_0=2\), it is optional. Expand the runs in \(w\), appending one site of the next run if the final digit of \(w\) is 1. These \(2w_0\) disjoint cylinders have derivative \(w\) and each has mass \(\rho[w]/3\) by the [cylinder rule](renyi.md). They exhaust the event. Since \(T_i\) is unchanged by complement and \(\rho\) is complement invariant, \(T_i(y)\) has the same distribution as \(T_i(x)\).

For \(i\ge1\) and \(r=T_{i-1}(y)\) we have exactly
\[
         T_i(x)=l+\sum_{j=0}^{r-1}y_j+{\bf1}_{y_{r-1}=1}.         \tag{3}
\]
The last singleton needs a following site to survive trimming. A double is retained as soon as its second site arrives. This also covers \(i=1\), since \(r\ge2\). The lack of triples bounds \(T_i(x)/r\) between \(4/3-O(1/r)\) and \(5/3+O(1/r)\). Thus for all sufficiently large \(i\) there is a coupling of the two marginal laws of \(T_i,T_{i-1}\) with ratio between \(6/5\) and 2.

The canonical mass of \(v\) is \(3^{-H(v)}2^{-e(v)}\). Therefore
\[
 \begin{split}
  R_h(s)&:=\sum_{H(v)=h}\rho[v]|v|^s\\
        &=E\sum_{T_{h-1}(x)\le n<T_h(x)} n^s
          =(1+o(1))E\int_{T_{h-1}(x)}^{T_h(x)} u^s\,du .          \tag{4}
 \end{split}
\]
The relative error tends uniformly to zero by comparison on each unit interval. Integrating uses **only the two marginal laws**. For \(s\ne-1\) take the difference of the expected powers divided by \(s+1\). The coupling bounds this expression above and below by positive constants times \(E T_h^{s+1}\), for either sign of \(s+1\).

For \(s=-1\) the expected integral equals \(E\log(T_h(x)/T_{h-1}(y))\). Under the tilted law of \(y\), the digit mean along \(y\) still exists almost surely by absolute continuity and the ergodic theorem under \(\rho\). On horizontal component \(e\) it is \(\lambda(e)=1+e[2]\). By (3) and bounded convergence, the expectation tends to
\[
       \int \frac{\lambda(e)}q\log\lambda(e)\,d\sigma(e)
                =\log q+J ,
\]
where \(\sigma\) is the component distribution of \(\rho\). This proves (2), and gives \(R_h(s)\asymp_s E T_h^{s+1}\) also at the logarithmic case.

## 2. Size bias from two padded trees

Use the [two-tree identities](renyi.md), including their height convention. Let \(B_i,C_i\) be the random lengths after \(i\) padded integrations from the empty word and a fair singleton. At integer \(n\ge1\) set
\[
 F_i=E(n-1-B_i)_+,\quad G_i=E(n-1-C_i)_+,\quad
 X_i=G_i-F_{i+1},\quad Y_i=F_i-G_i .
\]
Then \(a_i(n):=\Pr(T_i\le n)=q^{-i}Y_i\). Nonnegativity of the two height-\((i+1)\) counts gives
\[
                   X_i\le Y_i,\qquad 2X_i+Y_i\ge2Y_{i+1}.
\]

Along one padded branch \(B_{i+1}>B_i\). Assign to each integer \(z\) the probability
\[
      \Pr(Z_i=z)=\frac{\Pr\{B_i+2\le z\le B_{i+1}+1\}}{2q^i}.
\]
The denominator is the **mean** interval size, since \(E B_i=4q^i-4\). The distribution function \(b_i(n)\) then satisfies
\[
 a_i(n)\ \ge\ b_i(n)=\frac{X_i+Y_i}{2q^i}
             \ \ge\ \frac{a_i(n)+3a_{i+1}(n)}4
             \ \ge\ a_{i+1}(n).
\]
Thus \(T_i\le_{\rm st}Z_i\le_{\rm st}T_{i+1}\). The coupling in §1 implies \(E T_i^r\asymp_r E Z_i^r\) for every real \(r\), reversing the stochastic inequalities for negative powers. The finitely many initial indices change only the constants.

The interval in the definition of \(Z_i\) has size comparable to \(B_i+4\), and so is every point in it. Indeed the size is two plus the number of twos in the input and there are no triples. It follows that
\[
         E Z_i^r\asymp_r q^{-i} E(B_i+4)^{r+1}
                    \asymp_r q^{-i} E L_i^{r+1} .                \tag{5}
\]
For the second comparison use \(L_{i-1}\le_{\rm st}B_i\le_{\rm st}L_{i+6}\) at \(i\ge1\), by the [seven-step embedding](weak_tails.md) with its index shifted by one. Literal length grows by a factor between one and two per step, and \(B_i\ge2\). Combining (4) and (5) at \(r=s+1\) with \(3^hR_h(s)\le A_h(s)\le2\cdot3^hR_h(s)\) proves (1).

## 3. Exact unweighted counts

Write \(b_i^*=2^i E B_i^2\) and \(c_i^*=2^{i+1} E C_i^2\). At \(h\ge1\) the number of words at that height ending their derivative history at the empty word or a singleton, respectively, is
\[
 \boxed{\begin{aligned}
    A_{h,0}&=b_{h-1}^*-c_{h-1}^*+\tfrac12 b_h^*,\\
    A_{h,1}&=b_{h-1}^*+\tfrac12 c_{h-1}^*-2b_h^*+\tfrac12 c_h^* .
 \end{aligned}}                                                  \tag{6}
\]
In the [fixed-length counts](renyi.md) sum both formulas (5) there over \(1\le n\le N\) for sufficiently large \(N\). Each hinge \((n-1-u)_+\) sums to \((N-1-u)(N-u)/2\). The quadratic and linear terms in \(N\) cancel, using \(E C_i=5q^i-4\) as well as the mean of \(B_i\). The remaining square terms give (6). For example \(b_0^*=0,c_0^*=2,b_1^*=8,c_1^*=50\) give 2 and 10 words at height one. Height zero has just the two singletons.
