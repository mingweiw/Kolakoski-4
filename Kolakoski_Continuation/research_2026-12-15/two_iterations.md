# Two iterates suffice for uniform power bounds

16 December 2026 · Proposed proof for review

Use \(W=221121\ldots,\ S(n)=\sum_{i<n}W_i,\ q=3/2\). For an interval \(I=[p,p+m)\) let \(I_j\) be obtained by applying \(S^j\) to both endpoints, with \(I_0=I\). Define
\[
         B_j(m)=\sup_{p\ge0}\left|q^{-j}\lvert I_j\rvert-m\right|,\qquad
         B_*(m)=\sup_{j\ge0} B_j(m).
\]
Here and below the bars around an interval indicate length. In particular \(3B_1(m)\) is the maximum absolute excess of twos over ones on intervals of length \(m\).

**Theorem 1.** For every fixed \(0\le\alpha<1\) these three statements are equivalent.
\[
 \begin{array}{ll}
   \text{(i)}   & B_1(m)=O(m^\alpha),\\
   \text{(ii)}  & B_2(m)=O(m^\alpha),\\
   \text{(iii)} & B_*(m)=O(m^\alpha).
 \end{array}                                                       \tag{1}
\]
In (iii) the constant is common to **every number of iterations**, even for heights \(j=j(m)\) growing with \(m\). A single-step power bound implies the others by summing a geometric series. The question is whether cancellation between the first and second step could make (ii) easier to satisfy. The proof ruling this out uses the fact that \(9/4\) is a nonintegral rational number.

These are bounds over **all intervals** in the prescribed word. In particular any one of them would give ordinary half-density, and in fact uniform half-density on every long interval. None has been proved here. At \(\alpha=0\) all three are false by [unbounded discrepancy](unbounded.md). The same equivalence holds for \(K=1W\).

## 1. A test using only long even iterates

There is a weaker sufficient hypothesis that contains no power rate. Define
\[
    \epsilon(n)=\sup_{m\ge n}\limsup_{h\to\infty}
                               \frac{B_{2h}(m)}{m}.
\]
The order of the operations matters. The height tends to infinity at each **fixed** input length, with uniformity over positions at that length.

**Theorem 2.** If \(\epsilon(n)\to0\), then for every \(n\) with \(\epsilon(n)<1\),
\[
               \boxed{\qquad
                  \sup_{j\ge0,\,m\ge n}\frac{B_j(m)}m
                           \le\frac{2\epsilon(n)}{1-\epsilon(n)} .
                      \qquad}                                      \tag{2}
\]
In particular convergence to zero in this iterated-limit test is equivalent to convergence uniformly over all heights.

First we have \(B_2(m)=o(m)\). Indeed \(|I_{2h+2}|\) is the \(2h\)-step image length of \(I_2\). At fixed \(m\) there are only finitely many possible integer lengths between \(m\) and \(4m\) for \(I_2\). Comparing after division by \(q^{2h+2}\), then letting \(h\) grow, gives
\[
          \left|q^{-2}\lvert I_2\rvert-m\right|
                    \le \epsilon(m)(m+q^{-2}|I_2|).
\]
This argument uses information at two successive even heights. It does not establish any single-step estimate yet.

## 2. A persistent interval forces bias downstairs

On the bilateral hull of \(W\) write \(D\) for the normalized run derivative on horizontally invariant probabilities, \(A\) for the unnormalized derivative and \(\lambda(\mu)\) for the mean digit. By the [uniform one-depth argument](law_cycles.md), \(B_2(m)=o(m)\) implies, for every horizontal probability,
\[
         \|A^2\mu\|=q^{-2},\quad D^2\mu=q^2 A^2\mu,\quad
         \lambda(D\mu)\lambda(\mu)=q^2,\quad
         \lambda(D^2\mu)=\lambda(\mu).                             \tag{3}
\]
Indeed the intensity of double cuts is \(q^{-2}\), and the derivative is onto on horizontal probabilities. The same interval bounds hold at all fixed depths in actual chains of rows of the hull by copying finite collars into \(W\). Every row can be integrated inside the hull at least once by compactness. These facts use no minimality.

Fix a possible mean \(r\). Averaging any probability with this mean under \(D^2\) gives a fixed horizontal probability of mean \(r\), by (3) and compactness. Its horizontal ergodic decomposition \(\pi\) is invariant under \(D^2\), because (3) gives constant start intensity. For \(\pi\)-almost every component \(e\), with mean \(r_e\), all sufficiently long intervals \(J\) of every row of its support satisfy
\[
      \left|\sum_{j\in J}y_j-r_e |J|\right|\le 4\epsilon(|J|)|J|.     \tag{4}
\]
It suffices that the length be large enough to have \(\epsilon(|J|)<1/2\).

Here is the transfer in detail. Sample a bottom component from \(\pi\) and a row in it at a \(2h\)-cut. The ancestor component \(2h\) levels up is again distributed as \(\pi\), and has the same mean \(r_e\) as the bottom component. Write \(l_i\) for the successive lengths of an \(m\)-letter top interval at the mark and \(l_{2h+1}\) for the digit sum of the bottom image. Then
\[
 \begin{split}
       |q^{-2h}l_{2h}-m|&\le (\epsilon(m)+o(1))m,\\
       |q^{-2h}l_{2h+1}-l_1|&\le (\epsilon(m)+o(1))l_1.
 \end{split}
\]
The second line starts one step later and uses \(m\le l_1\le2m\). At each fixed \(m\) these estimates are uniform in the sampled intervals. The bottom digit sum is defined by one more integration, so this use of the hull is legitimate.

A top violation of (4) with fixed positive additional margin \(\delta m\) would therefore give a bottom interval of length at least \(q^{2h}m/3\) and relative error bounded below by \(\delta/4\) for all large \(h\). If the top event has probability \(p>0\), these intervals cover a proportion at least \(p/3\) of ordinary sites averaged over the bottom components. Their starts have intensity \(pq^{-2h}\) and multiplicity of coverage is at most \(m\). This contradicts the two-sided ergodic theorem in the bottom components, exactly as in [the bounded-error transfer](cut_stationarity.md). Use all lengths, positive rational margins and all translates, then take supports. This proves (4). The same conclusion applies to the components \(De\) by applying this argument to \(D_*\pi\).

## 3. Two different noncentral means are impossible

Suppose some horizontal probability has mean different from \(q\). Use this mean in §2 and condition \(\pi\) on the invariant quantity \(\lambda(e)\). For almost every conditional distribution its barycenter \(\mu_0\) is fixed by \(D^2\). Choose one with mean \(r_0\ne q\), possible since the barycenter of \(\pi\) has noncentral mean. Put \(\mu_1=D\mu_0\). Its components have common mean \(r_1=q^2/r_0\ne q\), so the common intensity in the decomposition also gives exactly their unweighted pushforward. Thus
\[
         D\mu_1=\mu_0,\qquad D\mu_0=\mu_1,
\]
and (4) holds with the respective means on the two supports \(X_0,X_1\).

Choose a fixed \(L\ge4\) such that every word of length at least \(L\) in either support has mean strictly on the same side of \(q\) as the corresponding \(r_i\). Each occurrence of an \(L\)-word in \(X_i\) can be lifted to a run start in \(X_{1-i}\). Indeed differentiating at starts gives the entire support downstairs by continuity and compactness. There is just one possible orientation for its integration. Otherwise two complementary words of common length at least \(L\) would lie in \(X_{1-i}\), and their means average to \(q\).

This gives a finite substitution between two alphabets. A state is an \(L\)-word with its row index. Integrate it in the determined orientation. If its first digit is \(a\), emit the \(a\) successive length-\(L\) windows starting at offsets \(0,\ldots,a-1\) of the integral, with row index switched. They fit because the integral has length at least \(a+L-1\). On any legal lift, all consecutive windows give exactly the actual expansion with these annotations. For arbitrary finite depth we can lift a whole row successively within the supports. Thus iteration on a single state produces the actual descendant block of its first digit at each height.

Take two steps as one substitution on \(X_0\)'s finite alphabet of windows. Each of its iterated image lengths is at most \(C_0(q^2)^h\) at depth \(h\) for a uniform constant \(C_0\). To see this enclose the seed in a fixed sufficiently long interval \(m\) with \(\epsilon(m)<1/2\) and use the even-height bound for large \(h\), increasing the constant at finitely many exceptions. Conversely the sum of the \(m\) image lengths along any legal \(m\)-letter input is at least \(m(q^2)^h/3\) for all sufficiently large \(h\). Therefore the maximum column sum of the \(h\)-th power of the nonnegative integer incidence matrix is comparable to \((q^2)^h\). Its spectral radius is \(9/4\), impossible because the spectral radius of such a matrix is an algebraic integer. This rules out the assumed noncentral mean.

The use of two steps is specific. With more steps the product \(q^t\) could include both a noncentral pair and a central mean, at which the argument for unique orientation would fail.

## 4. Uniform estimates at all heights

Every horizontal probability has mean \(q\). Hence \(B_1(m)=o(m)\) by taking empirical limits on any putative exceptional sequence of intervals in \(W\). For each fixed \(j\), composition gives \(B_j(m)=o(m)\). Fix \(m,j,I\), and compare the two orders of composition
\[
                      (I_{2h})_j=(I_j)_{2h}.
\]
At the left, \(|I_{2h}|\) tends to infinity for \(m\ge n,\ \epsilon(n)<1\), and is \(O_m(q^{2h})\). Thus dividing by \(q^{2h+j}\) gives \(|I_{2h}|/q^{2h}+o(1)\). At the right, after the same division the distance from \(q^{-j}|I_j|\) has limsup at most \(\epsilon(n)q^{-j}|I_j|\), since \(|I_j|\ge m\). Therefore
\[
                   \left|q^{-j}\lvert I_j\rvert-m\right|
                       \le \epsilon(n)(m+q^{-j}|I_j|).
\]
Solving this inequality gives (2) with the same constant for every \(j\), proving Theorem 2.

## 5. A summable two-step estimate

Define
\[
               \rho(n)=\sup_{m\ge n}B_2(m)/m .
\]
If \(\sum_{s\ge0}\rho(2^s)<\infty\), then
\[
              \epsilon(n)\le
          \exp\left(\sum_{j\ge0}\rho(\lfloor(6/5)^{2j}n\rfloor)\right)-1
                       \qquad(n\ge3).                             \tag{5}
\]
Indeed an interval of length \(m\ge3\) has at least \(\lfloor m/3\rfloor\ge m/5\) twos by absence of triples. Its length therefore grows by at least \(6/5\) at each step. Multiply the successive two-step ratios, each differing from one by at most the indicated bound. The absolute error of the product is at most the product of one plus those bounds, minus one. The series tends to zero with \(n\) by comparison to the dyadic tail. Thus (2) applies.

If \(B_2(m)\le C_2m^\alpha\), the sum in (5) is at most
\[
                    \frac{C_2 n^{\alpha-1}}{1-(6/5)^{-2(1-\alpha)}} .
\]
Equations (5) and (2) prove (iii) in (1). The implication (iii) to (i) is immediate. For (i) to (ii) apply the bound twice, using \(m\le |I_1|\le2m\). This proves Theorem 1. Bounds at finitely many small lengths for (iii) follow by enclosing them in an interval at a fixed larger length already controlled. For \(K\), intervals starting at a positive index reduce exactly to \(W\) by \(S_K^j(n+1)=1+S^j(n)\). Those starting at zero have one extra initial site at every height, changing the normalized error by at most one.

For comparison, a [prefix computation](iterate_scan.md) can monitor large excursions at many heights at once. Testing every translate uniformly with a growing length, as required in (1), is a different problem.
