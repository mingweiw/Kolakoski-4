# A number-theoretic obstruction to very small errors after fitting a slope

16 December 2026 · Proposed proof for review

Use \(W=221121\ldots\), \(K=1W\), and the best interval error \(R_N^*\) from [the balance problem](best_line.md). Thus
\[
  S(n)=\sum_{i<n} W_i,\qquad
  R_N(r)=\max_{0\le i\le j\le N}|S(j)-S(i)-r(j-i)|,\qquad
  R_N^*=\min_r R_N(r).
\]
The error for a best affine approximation to the prefix count of twos is \(R_N^*/2\). We use natural logarithms and \(q=3/2\).

The [range argument](unbounded.md) gives an order \(\log\log N\) lower bound at the particular slope \(q\). The [best-line proof](best_line.md) gives an unconditional order \(\log\log\log N\) lower bound with the slope freely refitted at every \(N\). Here we isolate an obstruction to closing most of that gap.

For a polynomial \(P\) of leading coefficient \(a\), put
\[
              M(P)=|a|\prod_{P(z)=0}\max(1,|z|),
\]
with multiplicities. This is the Mahler measure. Write \(M(\beta)\) for the measure of the primitive minimal polynomial.

**Theorem.** Suppose on some sequence of prefix lengths \(N\to\infty\) of either word,
\[
            L=\log\log N,\qquad R_N^*=o(L/\log L).                 \tag{1}
\]
Then on that sequence there are real algebraic units \(\beta=\beta_N>1\) of degrees \(d\), with irreducible **reciprocal** minimal polynomials, such that
\[
 \begin{gathered}
     d\gg L,\qquad \log d=o(L),\qquad
                0<|\beta-3/2|\le \exp(-L/2),\\
     0\le M(\beta)-\beta=o(L^{-A})\quad\text{for every fixed } A>0 .
                                                                    \tag{2}
 \end{gathered}
\]
In particular the root approaches \(3/2\) faster than every negative power of its own degree. The logarithms of the moduli of all the conjugates outside the unit disk other than \(\beta\) sum to \(o(L^{-A})\), for every \(A>0\).

Consequently the exclusion of even this special kind of approximation would give
\[
                  R_N^*\gg \frac{\log\log N}{\log\log\log N}
\]
for both words, and the same lower bound on the balance function. **The exclusion is open here.** In particular, the theorem allows reciprocal polynomials with all remaining roots, other than the inverse of \(\beta\), on the unit circle. It also allows roots slightly off the circle. An exclusion for Pisot numbers alone would be insufficient.

Here is the plan. A low discrepancy range at the fitted slope gives a very large family of integer vectors close to geometric progressions. Rounding controls their sums. An additive dimension theorem and a rank calculation turn that family into an exact recurrence on a long interval. Two volume estimates then bound the Mahler measure. We exclude the nonreciprocal case by a disk argument that allows additional poles.

## 1. A slope separated from half-density

It suffices to prove the theorem for \(W\), by restricting a prefix of \(K\) to the last \(N-1\) letters. In the proof we get the strict exponential bound with some room. Write \(C=R_N^*\) and take a minimizing slope \(r\). We need
\[
            \exp(-\exp(O(C+1)))\le |r-q|\le \exp(-0.55 L).          \tag{3}
\]
Indeed, [§3 of the balance proof](best_line.md) excludes a finite substitution following the runs under (1). Its §2 therefore gives \(C\gg |r-q|(\log N)^{0.5849587}\), proving the upper estimate. For the lower estimate, take \(n=\lceil\exp(\exp(10(C+1)))\rceil\). We have \(n\le N\) eventually and \(C\to\infty\) by the unconditional bound. The [fixed-slope result](unbounded.md) gives \(R_n(q)>2C+1\) eventually. Use \(R_n(q)\le C+n|r-q|\).

Put \(E(x)=S(x)-rx\). The range of \(E\) on the prefix is \(C\). Whenever all the images are in that prefix, an interval of \(l\) digits has length
\[
                      r^i(l+O(C))                                 \tag{4}
\]
after \(i\) applications of \(S\) to the two endpoints, by summing a geometric series. The constants are uniform since \(r\to q>1\).

Two occurrences of the same word of length \(l>C/|r-q|\) must integrate with the **same** starting color whenever both outputs fit inside the prefix. Otherwise the two outputs are complementary, of common length at least \(l\), with means summing to 3. One of them has error at least \(l|r-q|>C\). Lengths cannot decrease. The initial word therefore determines all its iterated images for as long as they are compared within the prefix.

## 2. Many integer trajectories with very small errors

Choose
\[
     U=\sqrt{LC\log L},\qquad s=\sqrt{(U/C)\log L}.
\]
Then \(U=o(L),\ s=o(U),\ s/\log L\to\infty,\ Cs=o(U)\) and \(U/C\to\infty\). Use all powers of two \(b\) in \([\exp U,\exp(2U)]\), and at each scale put
\[
         B=2^b,\qquad l=2^{\lfloor b/L\rfloor},\qquad
         h=\lfloor b e^s\rfloor .
\]
In particular \(l>C/|r-q|\) by (3), \(h=\exp(o(L))\), and \(\log l=o(b)\).

We claim that at some such scale there is a set \(\mathcal A\subset\mathbb Z^{h+1}\) with
\[
 \begin{gathered}
      |\mathcal A|\ge B e^{-o(b)},\qquad
      |x_0|\le B,\qquad |x_{i+1}-r x_i|\le 1/50\quad(0\le i<h)
                                                               \tag{5}
 \end{gathered}
\]
for every \(x\in\mathcal A\), all first coordinates distinct.

Use the [physical range argument](unbounded.md), now with \(E\) in place of the integer discrepancy. For clarity the details of the changed averaging follow. Set \(H=\lfloor(\log_2 N)/4\rfloor\), \(T_j=S^j(\lfloor\sqrt N\rfloor)\) for \(0\le j\le H\). All these cutoffs are at most \(N\). For a radius \(v\) average the range of \(E\) on the integer cuts in
\([x-v,x+v]\cap[0,T_j]\) over \(0\le x<T_j\), and then over the \(H+1\) rows. Denote the result by \(A(v)\). It is nondecreasing with total variation at most \(C\).

For each \(0\le j\le H-h\) take whole groups of \(B\) consecutive starts \(n\) of words of length \(l\) in that row, omitting the incomplete final group. They cover \((1-o(1))T_j\) starts uniformly. Write \(I=[n,n+l)\), \(G\) for the enclosure of all the words in the group, and \(I_i,G_i\) for the intervals obtained by applying \(S^i\). Denote by \(O_E\) the range including both endpoint cuts and set
\[
              d_i(n)=O_E(G_i)-O_E(I_i),\quad
              v_i=r^i l/b,\quad w_i=2r^i B .
\]
Let \(\mathbb E_b\) average uniformly first over the retained starts in each row, then over the rows \(0\le j\le H-h\). We have
\[
           \mathbb E_b d_i\le (1+o(1))(A(w_i)-A(v_i)) .            \tag{6}
\]
Indeed by (4) at least \((1-o(1))r^i l\) sites in \(I_i\) admit the smaller window within the two cuts of \(I_i\), with the larger window covering \(G_i\). Each site is used at most \(l\) times by taking its unique ancestor digit. Also \(T_{j+i}\le r^i(T_j+O(C))\). Summing at those sites and using nonnegativity on omitted rows gives (6), since \(h=o(H)\).

Consider any jump at log-radius \(z\) of the function \(A(2^z)\). The condition \(\log_2 v_i\le z\le\log_2 w_i\) restricts \(i\) to \(O(b)\) choices per scale, since \(\log_2 r\) stays bounded away from zero. It also requires
\[
                      b/(2L)\le z\le 3b e^s .
\]
Thus at most \(O(s+\log L)=O(s)\) dyadic values of \(b\) contribute. By (6)
\[
      \sum_b\frac1b\,\mathbb E_b\sum_{i<h} d_i \ll Cs=o(U).
\]
There are \(\gg U\) scales. On some scale, in some row and group, the mean total slack is \(o(b)\).

In that group record the initial raw word and the integers
\[
      \left\lfloor 50(\min_{I_i}E-\min_{G_i}E)\right\rfloor ,
                         \qquad 0\le i<h.
\]
The starting word costs \(O(1+\log l)=o(b)\) bits by the elementary polynomial word count in [the logarithmic spread proof](log_spread.md), §1. It determines all the lifted words, as proved above, hence also every \(d_i\). There are at most \(1+\lfloor 50d_i\rfloor\) choices at step \(i\). The record therefore has entropy \(o(b)\). Some record is shared by at least \(B e^{-o(b)}\) starts, by the bound on the largest atom. Subtract the vector \((S^i(n_0))_{0\le i\le h}\) of one of these starts from all their vectors. Equal lifted words give the same difference between their starting \(E\)-value and their internal minimum. The bin size thus gives (5).

## 3. An entropy inequality for rational linear maps

We use the following discrete form of the Hölder–Brascamp–Lieb inequality. Here is a proof of the instance needed. Given rational linear maps \(F_j\) on a finite-dimensional rational vector space and \(0\le a_j\le1\), suppose
\[
         \dim V\le\sum_j a_j\dim F_j V                            \tag{7}
\]
for every subspace \(V\). Then for a finitely supported random vector \(X\),
\[
                 \mathsf H(X)\le\sum_j a_j\mathsf H(F_j X).
\]
Use induction on the dimension. The case of dimension zero is immediate. In a fixed dimension it suffices to prove the assertion at extreme points of the polytope of admissible weights. There are only finitely many different inequalities since the dimension tuples are bounded integers.

If a nonzero proper subspace is tight in (7), apply induction on that subspace conditional on its cosets, and on the quotient using the maps into the corresponding image quotients. The quotient inequalities follow by subtraction. The entropy chain rule gives the result since knowing the input coset determines every image coset, and further conditioning can only decrease entropy.

Otherwise the only possible tight dimension constraint with nonzero coefficients comes from the whole space. At most one weight can then be strictly between zero and one at an extreme point. The maps with weight one are jointly injective, by applying (7) to their common kernel. This proves the assertion by subadditivity. In particular a nonempty finite set \(Y\) satisfies
\(\log|Y|\le\sum_j a_j\log |F_jY|\).

## 4. A rank bound for long overlapping windows

Return to (5). The sum of any two vectors of \(\mathcal A\) is determined by its first coordinate, since each successive integer must be within \(2/50\) of \(r\) times the preceding integer. Hence \(|\mathcal A+\mathcal A|\le 4B+1\). The doubling constant is \(e^{o(b)}\).

Use the weak polynomial Freiman–Ruzsa theorem over the integers, [Gowers, Green, Manners and Tao, *On a conjecture of Marton*, Theorem 1.3](https://arxiv.org/abs/2311.05762). In any ambient dimension, doubling constant \(K_0\) gives a subset of relative size at least \(K_0^{-O(1)}\) of affine dimension \(O(\log K_0)\). This is the external additive result used here. We obtain
\[
        \mathcal A'\subset\mathcal A,\qquad
        |\mathcal A'|\ge B e^{-o(b)},\qquad
        d_0=\dim_{\rm aff}\mathcal A'=o(b).
\]
All linear spaces below are over the rationals.

Put \(m=\lfloor b/100\rfloor\), \(D=h+2-m\), and let \(\sigma_j\) take the \(D\) successive entries starting at \(j\), \(0\le j<m\). Take \(U_0\) parallel to the affine span of \(\sigma_0\mathcal A'\). Let \(F_j\) be \(\sigma_j\) followed by the quotient by \(U_0\). Then
\[
                \log |F_j\mathcal A'|\le j\log r+o(b).             \tag{8}
\]
Indeed \(\sigma_j\mathcal A'+\sigma_0\mathcal A'\) has at most \(O(B r^j)\) entries by the same rounding argument and the geometric bound on the first coordinate. Each distinct coset in (8) contributes a disjoint translate of \(\sigma_0\mathcal A'\), whose cardinality is \(|\mathcal A'|\).

Choose \(V\subset\mathbb Q^{h+1}\) minimizing
\[
                  \sum_{j<m}\dim F_j V-\tfrac m2\dim V .
\]
A minimum exists since there are finitely many possible values. By comparison with larger spaces, the maps on the quotient by \(V\), into the quotients by \(F_jV\), satisfy (7) with weights \(2/m\). By §3 and (8), the log number of cosets of \(V\) meeting \(\mathcal A'\) is at most
\[
                  \frac2m\sum_{j<m}\log|F_j\mathcal A'|
                        \le m\log r+o(b).
\]
Since the first coordinates are distinct integers, some difference \(x\in V\) of two members of \(\mathcal A'\) satisfies
\[
                  e^{b/2}\le x_0\le 2B,\qquad
                  |x_{i+1}-r x_i|\le 2/50 .                        \tag{9}
\]

The following point is important. A low-dimensional family of long vectors need not, by itself, provide a single vector of low Hankel rank. We use the minimizing property of \(V\) a second time, now comparing it with smaller subspaces.

Let \(J\) be the integer interval \([m,D-m)\). For \(0\le k<m\) put
\[
  A_k v=(v_{s+k})_{s\in J},\quad
  C_k=\{v\in V:A_kv\in\textstyle\sum_{p<k} A_p V\},\qquad
  u_k=\dim V-\dim C_k .
\]
Thus \(\sum_k u_k=\dim\sum_k A_k V\). Comparing the objective at \(V\) with its value at \(C_k\) gives
\[
     \sum_{j<m}(\dim F_jV-\dim F_j C_k)\le(m/2)u_k.                 \tag{10}
\]
For a fixed \(t\in\{0,\ldots,m-1\}\) pair \(k\) with \(j=(t+k)\bmod m\). From \(V\cap\ker F_j\) take a basis modulo its intersection with \(C_k\). Its size is
\[
                   u_k-(\dim F_j V-\dim F_j C_k).
\]
The \(\sigma_j\)-images of these chosen vectors all lie in \(U_0\). They are linearly independent **within each of the two pieces** on which \(j-k\) is constant. In fact, when the constant is \(v_0\), restrict those images to \(J-v_0\subset[0,D)\). One obtains the \(A_k\)-images, independent modulo the sum of earlier spaces by the definition of \(C_k\). Hence the sum of the displayed sizes over \(k\) is at most \(2d_0\). Averaging over \(t\) and using (10) gives
\[
          \dim\sum_{k<m}A_k V\ \le\ 4d_0 .
\]
In particular the matrix \((x_{s+k})_{s\in J,\ 0\le k<m}\) has rank at most \(4d_0=o(b)\).

## 5. Recurrence and volume

Some first \(4d_0+1\) columns of the matrix are dependent, so a nonzero rational recurrence of order at most \(4d_0\) holds for every starting index in \(J\). Strip off any initial zero coefficients by moving the starting index. The resulting first and last coefficients are nonzero. The recurrence therefore extends the corresponding finite segment uniquely in both directions over the rationals. The segment has length \(h-O(b)\), beginning at an index \(O(b)\). By (9) all its terms are positive for large \(N\).

Let \(P\) be the primitive integer polynomial of the shortest recurrence of this two-sided extension, with positive leading coefficient. Its degree \(p\) satisfies \(1\le p\le4d_0=o(b)\), and its constant coefficient is nonzero. The first \(p\) translates of the extended sequence are linearly independent on any \(p\) consecutive indices. Indeed any linear combination vanishing there would vanish everywhere by the recurrence, contradicting minimality. We may therefore take \(p\) independent successive translates restricted to a common length \(n=h-O(b)\) so that every entry is from the original segment.

Consider the \(n-p\) rows given by all the consecutive shifts of the coefficient list of \(P\) inside \(n\) columns. Their Euclidean volume is at most that of the \(p\) independent integer translates just constructed. Here are the details.

* The coefficient rows have full rank modulo every prime since \(P\) is primitive and its nonzero reduction has independent polynomial shifts. Thus their maximal minors have greatest common divisor one.
* The translates are orthogonal to these rows. Their maximal minors, indexed by complementary sets of columns with the corresponding signs, are proportional to the minors of the coefficient rows. This follows by completing orthonormal bases of the two complementary spaces to one orthogonal matrix, or by exterior duality. The proportionality factor is a nonzero integer by the gcd statement. Cauchy–Binet gives the volume comparison.

Gram–Schmidt in shift order on the coefficient rows gives lengths at least \(M(P)\). Indeed each residual is the coefficient vector of \(P Q\) with \(Q\) monic. Its norm is the root mean square on the circle, at least the geometric mean \(M(P)M(Q)\ge M(P)\). The geometric mean identity follows by integrating \(\log|z-\alpha|\) on the unit circle for each root.

For the upper bound, taking \(y=x_h/r^h\) in (9) gives
\[
              x_j=y r^j+O(1),\qquad |y|=O(B)
\]
uniformly by summing backwards. Each translate is therefore a multiple of a common geometric vector plus an error vector of norm \(O(\sqrt h)\). In the exterior product at most one geometric vector can be used. Its norm, including the multiple, is \(O(B r^h)\). The triangle inequality and Hadamard's bound give
\[
          (n-p)\log M(P)\le h\log r+O(b+p\log h).
\]
In particular
\[
              M(P)\le r+O(U e^{-s})=r+o(L^{-A})                   \tag{11}
\]
for every fixed \(A>0\). Here \(h\sim b e^s\) and \(\log h=O(U)\).

## 6. The distinguished root

Apply the recurrence at a start \(j=h-O(b)\) in the segment. As \(y\ge e^{b/2}-O(1)\), we have
\[
        |P(r)|\le O(2^p M(P))\,r^{-j}\le e^{-c_1 h}
\]
for some absolute \(c_1>0\), using the elementary coefficient bound \(\|P\|_1\le2^p M(P)\). Some root must have distance at most \(e^{-c_1 h/p}=o(1)\) from \(r\). By (11) only one such root is possible, even counting multiplicities, and it must be real. Call it \(\beta\). All other roots have modulus at most \(1+o(1)\), so their distances from \(r\) are at least \(1/3\) eventually. Consequently
\[
                 |\beta-r|\le 3^p e^{-c_1 h}\le e^{-c_2 h}         \tag{12}
\]
for some \(c_2>0\).

Since \(M(P)<2\), the leading and nonzero constant coefficients have absolute value one. The same holds for the minimal polynomial \(R\) of \(\beta\). By multiplicativity \(M(R)\le M(P)\), giving the measure estimate in (2). Its degree \(d\le p\) has \(\log d=o(L)\). By (3) and (12), \(|\beta-q|\le e^{-0.55L}+e^{-c_2 h}\). Since \(q\) is a nonintegral rational it is not a root, and
\[
         2^{-d}\le |R(q)|\le |\beta-q|\,3^{d-1}
\]
eventually, using the bound on the other roots. This gives \(d\gg L\).

## 7. Excluding a nonreciprocal sequence

Suppose along a subsequence that \(R\) is nonreciprocal, writing \(R^*(z)=z^dR(1/z)\). We finish using only \(\beta\to q\) and \(M(R)/\beta\to1\). Put
\[
       x=1/\beta,\qquad f(z)=\frac{R(0)R(z)}{R^*(z)},\qquad
       b_x(z)=\frac{x-z}{1-xz}.
\]
The Taylor series of \(f\) at zero has integer coefficients and begins with 1. Its numerator and denominator are coprime by irreducibility and nonreciprocity. In particular \(f\) is nonconstant, has a pole at \(x\), and has modulus one on the unit circle. A unit-circle root of \(R\) would be common to the two polynomials and is impossible here.

For each other pole \(w\) in the open disk use the factor
\[
       \frac{|w|}{w}\frac{w-z}{1-\overline w z}.
\]
Their product \(B_0\) has \(B_0(0)=\beta/M(R)\to1\). Both \(B_0\) and
\(F=B_0 b_x f\) are analytic on the closed disk with modulus one on the circle. Thus \(B_0\to1\) in the circle \(L^2\) norm with normalized measure, since \(\|B_0-1\|_2^2=2-2B_0(0)\). In particular the convergence is locally uniform inside by the coefficient bound.

Pass to a subsequence where \(F\) converges locally uniformly to a function \(F_\infty\) of modulus at most one. Put \(x_*=2/3\). The coefficients at zero of \(f\) converge individually to those of \(F_\infty/b_{x_*}\) by division near zero, so the limiting coefficients are integers and the first is 1. They satisfy the very same Toeplitz inequalities as in [§4 of the best-line proof](best_line.md) at \(x=x_*\), because multiplication by \(F_\infty\) is contractive. That finite table excludes every nonzero first-order coefficient. The zero case forces \(F_\infty=b_{x_*}\) by the equality case of Schwarz's lemma, as in that proof.

One more step is necessary. Nonconstancy alone need not survive convergence of rational functions. Here \(F\) converges to \(b_{x_*}\) also in circle \(L^2\), since the unit norms agree and coefficientwise convergence gives convergence of the inner product with \(b_{x_*}\) by approximating it with a polynomial. Likewise \(B_0 b_x\to b_{x_*}\) in that norm. So \(\|F-B_0 b_x\|_2\to0\). But the first nonzero Taylor coefficient of
\[
                   F-B_0 b_x=B_0 b_x(f-1)
\]
has absolute value at least \(x B_0(0)\to 2/3\), by integrality of \(f-1\). This contradicts Parseval. Thus \(R\) must be reciprocal for all sufficiently large \(N\) in the sequence. An antireciprocal irreducible polynomial here would have the root 1. This finishes (2).

## 8. Scope and checks

The argument concerns prefix lengths with exceptionally good affine fits. It makes no assertion of convergence of the digit frequency. The proof of the rank bound applies verbatim to any family (5), independently of how the integer trajectories are produced. The physical range argument and the separation in (3) are the steps specific to the word.

[Finite tests](verify_reciprocal.py) check the rank accounting, including the two ranges of the cyclic shifts, and the integer volume identities on small rational examples. The Toeplitz test is in [the best-line verifier](verify_line.py). They check components of the argument and do not establish the asymptotic statements by computation.
