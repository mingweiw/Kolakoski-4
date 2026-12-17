# A leading constant on every odd alphabet

16 December 2026

We finish the [odd-alphabet complexity proof](odd_complexity.md) by removing the constant-factor uncertainty. With \(d\) as defined there, we prove
\[
                           P(n)\sim C_{a,b} n^{1+d},\qquad
                            0<C_{a,b}<\infty .                     \tag{1}
\]
The issue is whether there can be limiting fluctuations on a logarithmic length scale. A nonarithmetic calculation for the two integer matrices excludes them. Everything in this note assumes both digits odd. This proof gives no such conclusion for the classical alphabet.

The proof uses an elementary version of the renewal method for positive operators. Details are included to cover \(a=1\), when the repeat matrix need not be primitive. We retain the notation \(R,S,\mathcal D,K_\omega,T_\omega,\theta\) of [the preceding note](odd_complexity.md). Products of letters are in order of application, so the matrix of a block \(R^j S\) is \(SR^j\).

## 1. A change of measure

Write \(Z_n(x)=Z_n(d,x)\) and
\[
     Lf(x)=\sum_{i=R,S}K_i(x)^{-d}f(T_i x).
\]
We first obtain a continuous \(H\) on \(\mathcal D\), bounded above and below by positive constants, such that \(LH=H\). It will be Lipschitz on
\[
                 X=\{(1,h,u)^T\in\mathcal D:h\ge c/(2b^2)\}.
\]
Every switch ends in \(X\). Use the projective distance
\[
        d_H(x,y)=\max_i\log(x_i/y_i)-\min_i\log(x_i/y_i)
\]
on strictly positive states. On \(X\) it is equivalent to Euclidean distance with constant factors. For any product,
\[
               |\log K_\omega(x)-\log K_\omega(y)|\le d_H(x,y),    \tag{2}
\]
by positivity and \(x_1=y_1=1\). Thus all the \(Z_n\) are uniformly Lipschitz on \(X\) by (6) of the preceding note. On the full domain split at the first switch. The terms with \(j\) repeats followed by a switch are continuous weights times \(Z_{n-1-j}\) at states in \(X\). Keeping a fixed number of initial terms gives an equicontinuous family, and the tail from \(j\ge l\) including the all-repeat word for \(n\ge l\) is \(O(\theta^{-dl})\). This proves equicontinuity on \(\mathcal D\), since the finitely many shorter words cause no problem. Uniform subsequential limits of the Cesàro means of \(Z_n=L^n1\) now have the stated properties by compactness and (6).

From \(x\), give a word \(\omega\) of any specified length probability
\[
                  p_\omega(x)=K_\omega(x)^{-d}\frac{H(T_\omega x)}{H(x)} .
\]
These probabilities are consistent and obey the product rule under concatenation. Write \(\ell_\omega(x)=\log K_\omega(x)\). Each step adds between \(\log\theta\) and \(\log b\). From a state in \(X\) take as one step of a new chain the whole block
\[
                          B_j=R^j S,\qquad j\ge0 .
\]
The block probabilities \(p_{B_j}(x)\) sum to one, since \(p_{R^l}=O(\theta^{-dl})\). The endpoint is in \(X\). We use the block operator on complex Lipschitz functions on \(X\),
\[
       Q_z f(x)=\sum_{j\ge0} p_{B_j}(x)e^{-z\ell_{B_j}(x)}
                                            f(T_{B_j}x).
\]
The block number and the original depth are different indices. In particular the holding time \(\ell_{B_j}(x)\) is the **logarithmic growth** over the block. The exponential tail, (2) and nonexpansion in the projective distance give analyticity in the operator norm in a strip about the imaginary axis. For instance \(|\Re z|\log b<d\log\theta\) suffices.

## 2. Compactness estimates for the block chain

Each nonnegative matrix with no zero rows is nonexpanding on the positive cone in projective distance. Every strictly positive matrix here contracts by a factor strictly below one. For completeness interpolate the logarithms of the two input vectors linearly. Each derivative of a logarithmic output coordinate is a convex combination of the input log differences. For a strictly positive matrix the probability weights for any two output coordinates have corresponding entries comparable by a positive constant depending only on the matrix, by the bounds on its entry ratios. Their overlap is therefore bounded below. The oscillation between these derivatives is at most \(1-\epsilon\) times the input oscillation, and integration gives contraction. Normalizing the first coordinate does not affect this distance.

**Any two successive blocks contract uniformly.** For two letters \(SS\) the matrix \(S^2\) is strictly positive. For a longer word ending in \(S\) its last three letters already have a positive product. Indeed the first row of either matrix is strictly positive, and after two steps the third row of the product is strictly positive. A final \(S\) uses that third row with coefficient \(c>0\) in its second row. There are only finitely many such final triples. Let \(\xi<1\) bound these contractions and that of \(SS\).

For \(z=i t\), all real \(t\), and \(r\ge1\),
\[
\begin{split}
     \|Q_{it}^r f\|_\infty&\le\|f\|_\infty,\\
 \operatorname{Lip}(Q_{it}^r f)&\le C(1+|t|)\|f\|_\infty+
                            \xi^{\lfloor r/2\rfloor}\operatorname{Lip}(f).
\end{split}                                                        \tag{3}
\]
Use (2) for the entire word of \(r\) blocks and the formula for its probability, in which the intermediate \(H\)'s cancel. The log probabilities have Lipschitz constants bounded independently of the word. Summing the variations of the complex weights thus costs at most \(C(1+|t|)\), and the final arguments contract as above.

Here is the operator consequence of (3) used below. For any fixed \(t\), a sufficiently large power \(Q_{it}^r\) is the sum of a finite-rank operator and an operator of norm less than \(1/2\) on Lipschitz functions. Indeed take piecewise linear interpolation \(J_\epsilon\) on a mesh of \(X\), a fixed polygon. Triangulate once and subdivide each triangle into similar triangles. The uniform error is at most \(C\epsilon\operatorname{Lip}(f)\), and interpolants have Lipschitz constant at most \(C\operatorname{Lip}(f)\), uniformly, by bounded shapes and metric equivalence. Apply (3) to \(Q_{it}^r(I-J_\epsilon)\), first taking \(\epsilon\) small then \(r\) large. The norm used is the sum of the uniform and Lipschitz norms. Consequently \(I-Q_{it}^r\) is invertible if it has zero kernel. To see this, invert the identity minus the small part by a geometric series. The remaining question for the identity minus a finite-rank map is finite dimensional on the range of that map. The argument also works on the functions of mean zero for a stationary probability of \(Q_0\), by subtracting the mean of each interpolant there.

## 3. A nonarithmetic test by two matrices

Suppose \(Q_{it}f=\alpha f\) with \(|\alpha|=1\) and \(f\) nonzero. At a point maximizing \(|f|\), every finite block itinerary again ends at a maximum, and equality of phases gives
\[
                e^{-it\ell_\omega(x)} f(T_\omega x)=\alpha^r f(x)
\]
for an itinerary of \(r\) blocks. Each nonempty block itinerary, repeated periodically, has a unique fixed state of its normalized map, by contraction of a power. This state is in the maximum set by taking limits. The multiplier there is the spectral radius of the product matrix, since the state is strictly positive. Thus for every such word
\[
                    \exp(-it\log \operatorname{spr}(M_\omega))
                               =\alpha^r .                         \tag{4}
\]
In particular use the single block \(S\), and the \(n\)-block words \(R S^n\), \(n\ge1\). Their respective radii are \(\lambda=\operatorname{spr}(S)\) and \(z_n=\operatorname{spr}(S^nR)\).

We claim \(z_n/\lambda^{n+1}\) converges to a strictly positive limit but is **not eventually constant**. The characteristic polynomial of \(S\) is
\[
                            f_0(x)=x^3-mx^2-c^2.
\]
It has one positive real root \(\lambda>m\) and two nonreal conjugate roots \(\nu,\bar\nu\), all simple. The matrix is primitive. For its spectral projections \(P_\gamma\) we have
\[
             q_\gamma=e_3^T P_\gamma e_2=\frac{2c}{f_0'(\gamma)}
                       \ne0 \qquad(\gamma=\lambda,\nu,\bar\nu).
\]
This follows from the \((3,2)\) entry of the resolvent \((zI-S)^{-1}\), which is \(2c/f_0(z)\). With \(R=S-ce_2e_3^T\), the limit of \(S^nR/\lambda^{n+1}\) is \(P_\lambda R/\lambda\), of rank one with positive trace \(A=1-cq_\lambda/\lambda\). Positivity follows also from the positive left and right eigenvectors and \(R\ne0\). Hence the asserted limit is \(A\in(0,1)\).

For large \(n\), \(z_n\) is outside the spectrum of \(S^{n+1}\). The determinant formula for a rank-one perturbation gives
\[
                   1+c\sum_{\gamma=\lambda,\nu,\bar\nu}
                       \frac{q_\gamma\gamma^n}{z_n-\gamma^{n+1}}=0 .
\]
If \(z_n=A\lambda^{n+1}\) eventually, the real-root term cancels 1 exactly. Multiplying the remaining equality by \(A\lambda^{n+1}/|\nu|^n\) gives
\[
                \Re\big(q_\nu(\nu/|\nu|)^n\big)\longrightarrow0 .
\]
This is impossible. Applying the same limit at \(n+1\) forces the imaginary part to tend to zero too, since the rotation is nonreal. But \(q_\nu\ne0\). This proves the claim.

For \(t\ne0\), (4) forces \(\log z_{n+1}-\log z_n-\log\lambda\) into the discrete set \((2\pi/t)\mathbb Z\). It tends to zero, so would vanish eventually, contrary to the claim. Thus there are no eigenvalues on the unit circle when \(t\ne0\). At \(t=0\), (4) with \(S\) gives \(\alpha=1\). A real harmonic function attains both its maximum and its minimum at the fixed state of \(T_S\), by iterating the switch from a maximum and from a minimum. Hence it is constant, and the complex assertion follows by components.

## 4. The renewal limit

A stationary probability \(\pi\) of \(Q_0\) exists by compactness, using subsequential limits of averages of the successive laws from a point. If a power of \(Q_{it}\) had a fixed vector, its finite orbit would span an invariant subspace with a unit-modulus eigenvalue. Thus §§2–3 give invertibility of \(I-Q_{it}\) for \(t\ne0\), and of \(I-Q_0\) on \(\ker\pi\). Here invertibility for the power implies that for the original operator by the finite geometric sum. In particular \(\pi\) is unique since every zero-mean Lipschitz function belongs to the range of \(I-Q_0\). Write
\[
         \overline\ell=\int_X\sum_{j\ge0}p_{B_j}(x)\ell_{B_j}(x)\,d\pi(x)
                          \in(0,\infty).
\]
The inverse has a simple pole at \(z=0\):
\[
                (I-Q_z)^{-1}=\frac{1\otimes\pi}{z\overline\ell}
                                         +O(1).                    \tag{5}
\]
Indeed use constants and \(\ker\pi\) as the two coordinates. In \(I-Q_z\) the second diagonal block stays invertible, both off-diagonal blocks are \(O(z)\), and the first block is \(z\overline\ell+O(z^2)\) by differentiation. Eliminating the second coordinate proves (5), with analytic remainder.

Let \(x_j\) be the successive block states, \(V_j\) their accumulated log growth, starting at \(x_0=x,V_0=0\). For any continuous \(g\) on \(\mathbb R\times X\) with
\[
           \|g\|_*=\sum_{k\in\mathbb Z}\sup_{s\in[k,k+1],\,y\in X}|g(s,y)|<\infty
\]
we have, uniformly for \(x\in X\),
\[
          \lim_{T\to\infty}\sum_{j\ge0}E_x g(T-V_j,x_j)
             =\frac1{\overline\ell}\int_{\mathbb R}\int_X g(s,y)\,d\pi(y)\,ds .
                                                                         \tag{6}
\]
Here are details of the analytic step. Since log growth per block is at least \(\log\theta\), each unit interval of times is visited a bounded number of times on every path. Both sides are bounded by a constant times \(\|g\|_*\). It suffices to prove (6) for \(g(s,y)=u(s)f(y)\), \(f\) Lipschitz and \(u\) Schwartz with smooth compactly supported Fourier transform. Indeed truncate with a continuous cutoff, approximate uniformly there by sums of products using interpolation and smooth approximation in time, and then cut off the Fourier transforms of the smooth compactly supported time factors. The last approximation converges in the Schwartz topology and hence in the stated norm.

First add a factor \(e^{-\epsilon V_j}\), \(\epsilon>0\), to the sum. Fourier inversion gives
\[
     \frac1{2\pi}\int_{\mathbb R}e^{itT}\widehat u(t)
                                      (I-Q_{\epsilon+it})^{-1} f(x)\,dt .
\]
For positive \(\epsilon\) the geometric series converges, since its \(j\)-th power has the additional bound \(\theta^{-\epsilon j}\) in (3), with a constant allowed to depend on \(\epsilon,t\). Subtract the pole in (5) throughout the compact Fourier support. The remaining integrand apart from \(e^{itT}\) converges uniformly there as \(\epsilon\downarrow0\). Its integral tends to zero as \(T\to\infty\) by the Riemann–Lebesgue lemma, also in uniform norm by approximation by step functions. The pole itself gives
\[
        \frac{\pi(f)}{\overline\ell}\int_0^\infty e^{-\epsilon s}u(T-s)\,ds .
\]
Taking \(\epsilon\downarrow0\) first is legitimate on the original sum by the unit-interval bound. Sending \(T\to\infty\) gives (6).

## 5. A homogeneous counting formula

For \(x\in\mathcal D\) define
\[
                  B(N,x)=\sum_\omega (N-K_\omega(x))_+ ,
\]
including the empty word. Put \(g_0(s)=e^{-ds}(1-e^{-s})_+\). Then
\[
  e^{-(1+d)T}B(e^T,x)
     =H(x)\sum_\omega p_\omega(x)
                       \frac{g_0(T-\ell_\omega(x))}{H(T_\omega x)} . \tag{7}
\]
For \(x\in X\) write each word uniquely as complete blocks followed by \(l\ge0\) repeats. Apply (6) to
\[
           g(s,y)=\sum_{l\ge0}p_{R^l}(y)
                         \frac{g_0(s-\ell_{R^l}(y))}{H(T_{R^l}y)} .
\]
It is continuous and supported on \(s\ge0\). Each contributing term is at most \(C e^{-ds}\), by cancellation of the length weight. There are at most \(1+s/\log\theta\) terms, so the required norm is finite. We obtain
\[
           B(N,x)\sim C_* H(x) N^{1+d},\qquad
           C_*=\frac{1}{d(d+1)\overline\ell}
                 \int_X\sum_{l\ge0}\frac{p_{R^l}(y)}{H(T_{R^l}y)}\,d\pi(y)
                                  \in(0,\infty) .                  \tag{8}
\]
The same equivalent holds for every \(x\in\mathcal D\). In (7) split at the first switch. The words with none give \(O((1+T)e^{-dT})\) in the normalized sum. With a switch the remaining state is in \(X\). The first-block probabilities sum to one with a uniform geometric tail, and the normalized future sums in (7) are uniformly bounded by the unit-interval argument, using now all single-letter steps. This proves (8) by truncating the first block and then taking the limit.

## 6. Restoring the flanks and the five roots

Fix one root in (2) of the preceding note. Cut its tree at generation \(j\ge1\). For a node \(w\) there let \(L_w=2k_w\) be its actual length and \(x_w\) its normalized count vector. By (5) of that note every descendant on a continuation \(\omega\) has actual length in
\[
                   [L_w K_\omega(x_w),\,e^{C/k_w}L_w K_\omega(x_w)].
\]
For a fixed \(s>0\) the corresponding sum with lengths \(s K_\omega(x_w)\) is \(s B((n-1)/s,x_w)\). Apply (8) to the two bounds. The nodes before the cut contribute only \(O_j(n)\). Consequently the upper limiting value of \(B_r(n)/n^{1+d}\) is at most
\[
                 A_j=C_*\sum_{w\text{ at }j} H(x_w)L_w^{-d}.
\]
The lower limiting value is at least \(A_j\exp(-dC/\min_w k_w)\). Already the first cut gives finite positive bounds. Since \(\min_w k_w\) grows at least geometrically, the ratio of the upper and lower limits is one. Each of the five tree sums therefore has a positive finite leading coefficient, also given by \(\lim_j A_j\) for its own root. Taking their signed combination in (2) gives (1). Positivity of the combined constant follows from the lower comparison with the empty-root tree there.

The argument needs no distributional assumption on a smooth sequence. All averaging was on the enumerating tree with probabilities chosen to count its nodes.
