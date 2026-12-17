# Testing balance at each length with two consecutive digits

17 December 2026 · Proposed proof for review

Choose a uniform smooth word \(w\) of length \(n\). Let
\[
  B(w)=\frac{\#_2(w)-\#_1(w)}{n},\qquad
  C(w)=\frac{\#\{i<n-1:w_i\ne w_{i+1}\}}{n-1}.
\]
Use zero-based indices and take \(n\ge2\). Write \(c(n)=E C(w)\). All statements in this note are about **the full smooth language**. The proofs do not select the particular infinite word \(122112122\ldots\).

**Theorem.** The following assertions are equivalent.

1. \(B(w)\to0\) in probability for the uniform word at length \(n\).
2. The same convergence holds for a uniform right-special word at length \(n\).
3. \(C(w)\to2/3\) in probability for the uniform word.
4. \(\limsup_{j\to\infty} c(3j)\le2/3\).
5. At every fixed length \(k\), the law of a \(k\)-digit window at a uniform admissible site of the uniform word converges in total variation to the canonical law.

In 4 it also suffices to test any sequence of lengths \(n_j\to\infty\) with \(n_{j+1}/n_j\to1\), replacing \(3j\) by \(n_j\). In 5 we may also require the first and last windows to converge. The [quantitative argument](bulk_individual_windows.md) allows \(k\) to grow with \(n\).

Each condition forces the complexity exponent to be \(1+\log_{3/2}2\) by the [weighted decision criterion](bulk_changes.md), since 3 implies \(c(n)\to2/3\). The reverse implication from the exponent is open here. The theorem does not assume independence between the digits of a word, or canonical ergodicity.

## 1. Why a one-sided test on a sparse set of lengths works

Use \(D(j)=3A(j)-2(j-1)P(j)\) and the residue correction \(C_*(j)\) from the [individual bound](bulk_pointwise.md). Here \(A(j)\) sums the linear changes over all \(P(j)\) smooth words, and
\[
    C_*(j)=2R(2\lfloor j/3\rfloor)\mathbf1_{\{j\equiv2\bmod3\}}
\]
uses the right-special count. The star distinguishes this integer from the frequency \(C(w)\). Put \(V_m=E B(v)^2\) for \(v\) uniform in \(\mathcal R_m\).

We claim that for all positive \(m\) and \(j\ge2\), setting \(z=2j-4-3m\),
\[
   \boxed{\quad V_m\le 16\frac{z^2}{m^2}
       +\frac{64(D(j)+C_*(j))}{3m^2 R(m)}.\quad}                    \tag{1}
\]
From each \(v\in\mathcal R_m\) take any infinite path of left extensions staying right special. The paths are disjoint since the suffix of length \(m\) identifies the start. If \(a=|\Delta(v)|>4|z|\), at distances \(0\le i\le\lfloor a/8\rfloor\) the discrepancy magnitude is at least \(a-i\). The contribution in the first sum of the stronger bound (4) of the individual proof, before its factor \(3/2\), is at least
\[
         (a-i-|z-3i|)_+\ \ge\ a-|z|-4i\ \ge\ a/4.
\]
There are at least \(a/8\) such sites. Thus \(a^2\) costs at most 32 times the assigned sum. For all other words \(a^2\le16z^2\). Adding proves (1).

Take \(j=3(\lfloor m/2\rfloor+1)\), so \(z=2\) or \(-1\), and \(C_*(j)=0\). Under condition 4 the residual is nonnegative and \(o(jP(j))\). The [doubling comparison](bulk_sides.md) gives \(jP(j)=O(m^2R(m))\), so \(V_m\to0\). In the more general version choose a tested \(j=(3/2+o(1))m\). Now \(z=o(m)\) and \(C_*(j)=O(P(j)/j)\). The one-sided bound again gives \(D(j)+C_*(j)=o(jP(j))\). This proves 2.

## 2. From a uniform word to a typical change rate

Conditions 1 and 2 are equivalent by [the overlap theorem](bulk_sides.md). Bounded variables tending to zero in probability have second moments tending to zero, and conversely.

For \(w\) of length \(l\ge2\), write \(v\) for the trimmed run derivative, \(g\in\{0,1,2\}\) for the number of trimmed singleton runs and \(T(w)\) for the number of changes. Then
\[
   l=S(v)+g,\qquad T(w)=|v|+g-1,\qquad
   3T(w)-2(l-1)=-\Delta(v)+g-1.
\]
Every \(v\) has at most eight such preimages, counting both colors and the choices at the two ends. Under condition 1, summing squares through any cutoff \(N\) gives
\[
 \sum_{l=2}^N\sum_{w\in\mathcal L_l}(3T(w)-2(l-1))^2
    \le 16\sum_{m=0}^N\sum_{v\in\mathcal L_m} \Delta(v)^2+O(NP(N))
    =o(N^3P(N)).
\]
The last estimate uses monotonicity of \(P\), splitting off a fixed initial range.

To go back to single lengths, suppose along a subsequence at least a fixed positive fraction at length \(n\) have \(|3T-2(n-1)|\ge\epsilon n\), with \(0<\epsilon<1\). Extend each word on the right through length \(N=n+\lfloor\epsilon n/4\rfloor\). Smooth extendability guarantees one such chain for every word. At each step the expression changes by \(1\) or \(-2\), and the original prefixes still distinguish all chains. We get a lower bound of order \(n^3P(n)\) for the preceding sum, contradicting \(P(N)=O(P(n))\). This proves 3. Taking expectations gives 4.

The [next proof](bulk_individual_windows.md) gives 2 implies 5, and 5 at \(k=2\) gives 4 since the canonical change probability is \(2/3\). This closes the equivalences.

## 3. Short empirical frequencies

Under the equivalent conditions, even the empirical frequencies of every word of length at most three converge in probability to their canonical values. To see this, the two oriented changes differ in count by at most one. Thus their frequencies tend to \(1/3\) each. Subtracting from the single-digit frequencies gives \(1/6\) for \(11,22\). Since \(111,222\) are forbidden, each of \(112,211,122,221\) has limiting frequency \(1/6\) after accounting for endpoints. Subtraction leaves \(1/6\) each for \(121,212\).

The statement about longer windows in 5 concerns a sample with a uniform site. It need not by itself give concentration of their empirical frequencies in a sampled word. Nor does any of these conclusions prove the balance of a prescribed sequence of words of probability tending to zero.
