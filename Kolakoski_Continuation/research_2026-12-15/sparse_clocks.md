# One weighted parity census at powers of two

15 December 2026

Write \(W=221121\ldots\), \(K=1W\), \(q=3/2\) and \(S(n)=\sum_{i<n}W_i\). All positions begin at zero. Write \(\theta_h(i)\) for the list of \(h\) parities
\[
                  i,\ S(i),\ \ldots,\ S^{h-1}(i)\pmod 2 ,
\]
encoded by color 2 at an even index and 1 at an odd index. An \(h\)-bit string is called a phase. At driver length \(n\) form the weighted census
\[
       A_h(n,z)=\sum_{i<n}W_i\,{\bf1}_{\theta_h(i)=z},
       \qquad \sum_z A_h(n,z)=S(n).
\]
It counts each index once for each letter in its output run.

**Theorem 1.** The following are equivalent.

1. Every finite word has its canonical ordinary frequency in \(W\), equivalently in \(K\).
2. For every fixed \(h\ge1\), the distributions \(A_h(2^N,\cdot)/S(2^N)\) tend to uniform as \(N\to\infty\).
3. There are heights \(h_N\to\infty\), with no prescribed rate, at which the single nonnegative score
   \[
       \boxed{\displaystyle
       R(n,h)=\frac{2^h}{S(n)^2}\sum_z A_h(n,z)^2-1,\qquad
       R(2^N,h_N)\longrightarrow0 .}                              \tag{1}
   \]

The choice of powers of two can be replaced throughout by \(\lfloor C b^N\rfloor\) for any \(C>0,b>1\) with \(\log b/\log q\) irrational. This includes the project's \(D_N=2\cdot3^N\), and even every fixed arithmetic progression of the exponents in either example. For the latter facts use unique factorization at 2 and 3.

Only the **weighted** distribution is requested here. There is no hypothesis on the asymptotic value of its normalizing sum. In particular the statement infers ordinary half-density as part of its conclusion. We do not prove (1) for an unbounded sequence of heights.

## 1. A finite identity

Use vectors of counts on the \(2^h\) phases, with Euclidean norm and with permutations acting by pushforward. Denote by \(X,Y\) the counts with driver digit 1 and 2, respectively. Put
\[
       M=X+Y,\qquad A=X+2Y,\qquad
       \beta=\delta_{\theta_h(0)}-\delta_{\theta_h(n)}.
\]
Let \(T_a\) advance the entering colors on reading digit \(a\). With the first color written separately, \(T_a(c\xi)=(3-c)T_c^a\xi\). Set \(U=T_1\), \(V=T_2\), and let \(J\) act by \(J(c\xi)=c\,T_c\xi\). Thus \(V=UJ\).

Count the **joint** digit and next \(h-1\) colors on the *output* prefix of length \(S(n)\). This is a vector \(B\) on the same strings, with the digit in the first coordinate. Counting the first site of every run and then the extra site of every double gives
\[
          B=M+JY,\qquad M-\beta=UX+VY .
\]
The second identity is the conservation of entries and exits of the phase path. Consequently \(U^{-1}(M-\beta)=M+B-A\). Since \(J\) is a permutation, \(\|A\|^2-\|B\|^2=2\langle M,A-B\rangle\). Expanding \(\|M+B-A\|^2=\|M-\beta\|^2\) gives
\[
 \boxed{\displaystyle
     \|A\|^2-\|B\|^2=\|A-B\|^2+2\langle M,\beta\rangle-\|\beta\|^2.} \tag{2}
\]
Equivalently subtract the identical uniform component from both \(A,B\) before squaring. This is an exact transfer of a weighted phase error to a joint digit and phase error, with a loss that is itself a sum of squares. There is no mixing time or smallest singular value in this identity.

Let \(m=S(n),\,d=2^h\). In particular, with \(R=R(n,h)\),
\[
     \frac{d\|B\|^2}{m^2}-1
       \le R+\frac{2d}{m^2}(1+\max_z M_z)
       \le R+\frac{2d}{m^2}+\frac{2}{m}(1+\sqrt{dR}).             \tag{3}
\]
Here \(M_z\le A_z\le m/d+m\sqrt{R/d}\). The support of \(A\) has size at most \(n\), so \(d\le n(1+R)\). In particular (3) also transfers a vanishing error at *growing* height. The total variation error on the joint list is at most half the square root of the left side of (3).

## 2. Moving to a dense set of prefix lengths

Let \(n_N=\lfloor Cb^N\rfloor\). For fixed \(h\), projection from longer lists cannot increase (1), by Cauchy–Schwarz on each fiber. Thus assertion 3 implies 2. The reverse follows by a diagonal choice, using each fixed height until the next height has sufficiently small error for all later indices.

Assume 2. By (3) every fixed joint digit and phase list is uniform in the limit at the lengths \(S(n_N)\). It stays uniform in the limit at each of the lengths \(S^j(n_N)\), for fixed \(j\ge1\). Indeed uniform joint counts at one length give uniform weighted counts there, and (3) applies again. In particular the mean digit tends to \(q\) at each of these new lengths. For a fixed \(j\ge1\),
\[
          S^j(n_N)=q^{j-1}S(n_N)(1+o(1)).                        \tag{4}
\]

The unknown factor \(S(n_N)/n_N\) in (4) requires care. Interpolate \(S\) linearly on unit intervals, put \(\lambda(x)=S(x)/x\), and define
\[
       \epsilon=\limsup_{n\to\infty}|\log(\lambda(n)/q)|.
\]
By the absence of triples all large-\(x\) cluster values of \(\lambda\) lie in \([4/3,5/3]\). As a function of \(\log x\), the derivative of \(\log\lambda(x)\) off integer breakpoints is \(W_{\lfloor x\rfloor}/\lambda(x)-1\). Its absolute value is eventually at most \(0.51\). Hence on all sufficiently large arguments
\[
        |\log\lambda(x)-\log\lambda(y)|
                    \le0.51\,|\log x-\log y|.                    \tag{5}
\]

Given \(\delta>0\), the residues of \(j\log q\) modulo \(\log b\), \(1\le j\le J\), form a \(\delta\)-net for some finite \(J\) by irrationality. For any large integer \(m\) choose \(j\le J\) and \(N\) with \(\log(q^j n_N)\) within \(\delta+o(1)\) of \(\log m\). Here \(N\to\infty\) uniformly in the finitely many choices. By (4) the actual endpoint \(S^j(n_N)\) is within \(\delta+\epsilon+o(1)\) on the log scale. Its mean tends to \(q\). Applying (5) gives
\[
                       \epsilon\le0.51(\delta+\epsilon).
\]
Letting \(\delta\downarrow0\) proves \(\epsilon=0\). This is the step that removes any need to assume the digit density.

Now the actual endpoints approximate all large lengths to arbitrarily small log tolerance. Distributions of a fixed observation on nested prefixes of lengths \(s\le t\) differ in total variation by at most \(1-s/t\). Thus the uniform joint laws hold in the limit through **all** lengths. The [cut argument](phase_frequencies.md) then gives the canonical frequencies. Conversely canonical frequencies imply these uniform joint laws at all lengths, hence assertion 2. This proves Theorem 1.

### A variant with other weights

The [unweighted comparison](plain_clocks.md) extends the equivalence to **every** pair of nonnegative weights other than two zeros. It covers equal weights and either single-digit sample. These cases require an additional argument.

In Theorem 1 one can use any fixed pair of **positive unequal** weights on the digits, changing the denominator to the sum of the weights. For a fixed \(h\) take any subsequential limits of \(X/n,Y/n\), and subtract from each its own total mass times uniform probability. Call the results \(x,y\). For weights \(a,b\) the equations are
\[
          ax+by=0,\qquad (I-U)x+(I-V)y=0 .
\]
Then \(x,Ux,Vx\) are collinear with equal Euclidean norms. Unless both permutations fix \(x\), these are three distinct points on a sphere on a single line, impossible. Transitivity of \(U,V\), proved in the [phase reconstruction](phase_frequencies.md), implies \(x=0\), so \(y=0\). This yields condition 2 with digit weights. The exact loss identity (2) explains the particular usefulness of the weights \(1,2\).

## 3. A test on ordinary word frequencies at geometric endpoints

**Theorem 2.** Canonical frequencies for every fixed word just along \(n_N=\lfloor Cb^N\rfloor\) are equivalent to canonical frequencies at all lengths, with the same irrationality assumption.

Here the direction of the clock argument is reversed. Write \(t_h(n)=\max\{p:S^h(p)\le n\}\). If along a sequence the empirical word laws tend to the canonical law \(\rho\), the laws of the parent rows at run starts converge after multiplication by their intensity to \(A_{\rm run}\rho=\rho/q\), using the [linear derivative](eigenlaws.md). This uses finite windows only. For instance a fixed list of run lengths is tested at a run start by inspecting at most twice the list length plus two adjacent digits. Boundary errors are \(O(1)\) sites. Thus \(t_1(n)/n\to1/q\), and the parent prefix of length \(t_1(n)\) again has limiting law \(\rho\). Iterating gives the same conclusion at \(t_h(n_N)\sim n_N/q^h\) for every fixed \(h\). The negative multiples of \(\log q\) give the same dense-grid argument as in Section 2, now with no unknown multiplier. This proves the theorem.

In particular take lengths \(l_N\to\infty\) with \(M_N=n_N+1-l_N\sim C'b^N\) for some \(C'>0\), for instance \(l_N=o(n_N)\). Compare the distribution on the \(M_N\) windows wholly in the prefix to \(\rho_{l_N}\). Total variation tending to zero suffices. Project to any fixed shorter word length to obtain the law at the first \(M_N\) starts. Omitting a bounded number of end windows makes no difference. Since \(M_N/\lfloor C'b^N\rfloor\to1\), Theorem 2 applies at these start counts. In particular a sufficient bound is
\[
      \frac1{M_N^2}\sum_{|v|=l_N}\frac{C_v^2}{\rho[v]}-1=o(1),     \tag{6}
\]
where \(C_v\) is the window count and the sum uses smooth words. This follows by Cauchy–Schwarz. The [window statistics](prefix_law.md) measure exactly this quantity at finite lengths.

## 4. A smaller family of observations in the raw words

For every height \(h\), phase \(z\), and terminal \(s=0,1,2\), choose just one representative word in that class of the [cut lemma](coverage.md), for example the shortest. Count its occurrences wholly inside the prefix of length \(n_N\). Arrange the counts in vectors \(E_{s,h}\) indexed by \(z\), suppressing \(N\). At every fixed \(h\) these agree up to bounded endpoint errors per cell with
\[
       E_{1,h}=X_h,\qquad E_{2,h}=Y_h,\qquad E_{0,h}=X_h+Y_h,
               \qquad\text{at driver length }t_h(n_N).           \tag{7}
\]
All heights use the same raw length \(n_N\), but the driver lengths are different. Normalize each tested vector by its **own** sum. No knowledge of the sum's limit is required.

Each line in the following table is separately equivalent to ordinary canonical frequencies. Test the indicated normalized vectors for convergence to uniformity as \(N\to\infty\), for each \(h\) in **any fixed unbounded set** of integers \(h\ge3\).

| Vector at height \(j\) | Required heights \(j\) for each \(h\) |
|---|---|
| \(E_{1,j}+2E_{2,j}\) | \(h\) |
| \(E_{0,j}\) | \(h,h-1\) |
| \(E_{2,j}\) | \(h,h-1\) |
| \(E_{1,j}\) | \(h,h-1,h-2\) |

For the first row (2) transfers the observation directly. Here are details for the others. At each height divide counts by the driver length there, take subsequential limits, and center each seed vector by subtracting its own mass times the uniform distribution. Write \(x,y\) for these centered vectors, \(x',y'\) for those one height down, and \(v^c\) for the restriction to first color \(c\) with that color removed. Put \(v=x+y\). Let \(\lambda\) be the corresponding limit of the ratio of successive driver lengths, in the direction from \(h\) to \(h-1\).

The [flow and child equations](phase_frequencies.md) for **uncentered** vectors hold with errors tending to zero because \(S(t_h)=t_{h-1}+O_h(1)\). The two source masses contribute uniform vectors to the next height, equally divided between the two seeds. In the child equation for centered vectors one must also subtract the mass of the remaining term on each sheet. This correction vanishes when both restricted source vectors have zero mass. Applying \(I-T_c\) always removes it.

* For the empty-terminal test \(v=v'=0\). From the third line of the flow equations, \((I-U)x'=(I-V)y'=0\), since the uniform terms cancel. As \(x'=-y'\), transitivity gives zero.
* For the digit-2 test \(y=y'=0\). Conservation gives \(Ux=x\), hence each restriction of \(x\) has zero mass. The child equation for digit 2 gives \(x^2=0\), so also \(x^1=0\) since \(U\) switches sheets.
* For the digit-1 test \(x=x'=0\). Conservation gives \(Vy=y\), so both restrictions of \(y\) have zero mass. Write \(z=y^1\), \(v_2=y^2\). Then \(v_2=U^2z,\ z=V^2v_2,\ (I+U)z=0,\ \lambda y'=(I+V)v_2\). Thus \(v_2=z\). The [two-bit lemma](phase_frequencies.md) gives that \(y'\) is a multiple of the sign of the second color, or zero. In one further integration both restrictions of this sign have only a first-color sign, killed by \(I+V\). The third tested height supplies \(x''=0\), so both centered vectors vanish there.

From any height with both centered vectors zero, both seed masses at the next lower height are \(1/2\) and their laws are uniform. Continue downwards. Since the tested heights are unbounded, any fixed raw word can be read after sufficiently many of these lower steps by (7). The scale from its driver to the raw prefix tends to \(q\) at each required step. Its frequency is therefore \(3^{-j}2^{-{\bf1}_{s\ne0}}\), as required. Theorem 2 completes sufficiency. Necessity follows immediately from the canonical cylinder probabilities.

There is an even smaller scalar observation for **just the digit**. Ordinary half-density is equivalent to
\[
             \frac{\sum_z E_{0,h}(z)}{n_N}\ \longrightarrow\ q^{-h}
                    \quad\text{for every fixed }h\ge1 .          \tag{8}
\]
Indeed (7) identifies the numerator with \(t_h(n_N)+O_h(1)\). Consecutive heights give mean digit \(q+o(1)\) at \(t_h(n_N)\), so the inverse grid proves sufficiency. Necessity follows by iterating the inverse of \(S(n)\sim qn\).

## 5. What is measured

At \(N=35\) the driver contains \(34\,359\,738\,368\) letters with total digit sum \(51\,539\,616\,594\). At fixed deficit four the score \(R(2^N,N-4)\) is .0683546, .0696387, .0693928 and .0694401 at \(N=20,25,30,35\), respectively. At \(N=35\) alone the scores at heights 10, 20, 24 and 28 are approximately \(2.70\cdot10^{-8},\,3.39\cdot10^{-5},\,.000543,\,.008680\). Projection explains their ordering. The decrease on removing heights in this finite table leaves the required joint limit open.

The [dyadic census](data/dyadic.csv) gives \(n=2^N\), \(S(n)\), the final phase (encoded with its first color at bit zero), the two endpoint counts, \(\|M\|^2,\|A\|^2,\|B\|^2,\|A-B\|^2\), and the extremes and number of zeros in \(A\). The [profile](data/dyadic_profile.csv) uses integer truncations of (1) and the analogous unweighted and child scores. Its last two columns multiply the scores by \(n/2^h\) before scaling.

[The C++ code](dyadic.hpp) counts both seeds separately at the highest observed phase length, and adds across the final bit to get the shorter lists. For the child calculation it uses \(B_{Jz}=M_{Jz}+Y_z\). The same measurement can run during [the first-hit replay](first_replay.cpp) or with [a separate driver](dyadic.cpp). [The Python verification](dyadic.py) compares small cases with ordinary cumulative digit sums and with counts read directly on the child row. It also checks (2) on every saved row.

One sufficient asymptotic test using the arrangement of the table would be
\[
                 \lim_{d\to\infty}\limsup_{N\to\infty} R(2^N,N-d)=0 .
\]
Indeed any fixed-height score is at most every eventually finer score. A bounded score at only one deficit \(d\) would not give this conclusion by projection alone.
