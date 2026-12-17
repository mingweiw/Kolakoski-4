# Cycles detected by a single returning history

17 December 2026 · Proposed characterization for review

A run derivative cycle is a list \(e_0,\ldots,e_{s-1}\) of distinct horizontally stationary ergodic laws on bilateral smooth rows, with \(D e_{i+1}=e_i\), indices modulo \(s\). Here \(D\) reads successive run lengths, conditioning first on a run start. The direction \(i\to i+1\) is expansion. Let
\[
 r_i=\int x_0\,de_i,\qquad r=(r_0\cdots r_{s-1})^{1/s}.
\]
The means may differ. On each row mark the letters by their infinite keys, using this cycle for all further expansions. Section 1 defines the corresponding probabilities \(\pi_i\). For a key \(k\) its \(n\)-th expansion has length \(L_n(k)\).

Call an atom \(k\) of \(\pi_i\) **live** if \(\limsup_{m\to\infty} L_{ms}(k)/r^{ms}>0\). Thus this one exact infinite list accounts for a positive fraction of physical sites along a subsequence. An atom with much shorter expansions may not do so.

## The test

For a key \(a i\psi\) use the [substitution on infinite keys](finite_keys.md#1-the-finite-state-question-is-exact)
\[
   \theta(a i\psi)=
     \begin{cases}
          (i\psi) & a=1,\\
          (i\psi)\,(i(\psi\cdot g_i)) & a=2 ,
     \end{cases}                                                  \tag{1}
\]
where \(g_i\) transports colors over digit \(i\). Parentheses delimit keys. A path takes one child at each step, distinguishing positions even when labels coincide.

Start from any key \(k\) with at least one nonempty return path. From (1) alone form the following counts.

* \(a_n\) counts all paths of length \(n\) from \(k\) to \(k\), with \(a_0=1\).
* \(f_n\) counts paths making their first positive return at \(n\), with \(f_0=0\).
* \(b_n\) counts paths making **no** return in steps 1 through \(n\), with \(b_0=1\). They may or may not have a continuation that returns.

Put \(d=\gcd\{n:f_n>0\}\). Consider the following two series tests for a real \(R>1\).
\[
 \boxed{\begin{aligned}
   &\sum_{n\ge1}f_n R^{-n}=1,\qquad
             M=\sum_{n\ge1}n f_n R^{-n}<\infty ,\\
   &\sum_{n\ge0}b_n R^{-n}<\infty .
 \end{aligned}}                                                   \tag{2}
\]
The first equality determines at most one \(R\). Write
\[
                   \beta_i=\sum_{n\equiv i\pmod d} b_n R^{-n}
                                \qquad(0\le i<d).                  \tag{3}
\]
All \(\beta_i>0\), by following a shortest return up to its last step.

**Theorem.** The key \(k\) is a live atom in some cycle if and only if (2) holds. In that event the cycle, ordered with the atom in phase zero, is unique. It has
\[
 \begin{aligned}
 s&=d,\quad r=R,\qquad r_i=R\,\beta_{i+1}/\beta_i,\\
 \pi_0\{k\}&=1/\beta_0,\qquad
 \lim_{m\to\infty}\frac{L_{md+i}(k)}{R^{md+i}}
                 =\frac{d\beta_i}{M},\\
 \lim_{m\to\infty}\frac{a_{md}}{R^{md}}&=\frac dM .
 \end{aligned}                                                    \tag{4}
\]
In particular the means are all the same precisely when the \(d\) sums in (3) are equal. The empirical row laws of the successive expanded words at times \(md+i\) converge to \(e_i\).

The set of keys admitting a return is countable. Indeed trits \(0,1,2\) select, respectively, the only child of a 1, the first child of a 2 and the second child of a 2. A return repeats its trit list indefinitely. The resulting one-sided infinite trit list determines a unique key by the [trit decoding](trit_pressure.md). Directly, from the next key and the current trit one prepends the seed and, in the second-child case, first undoes \(g_i\) on the tail after its first digit. Each inverse step gains one known bit. Thus **all** cycles with a live atom, including central ones, belong to a countable library indexed by finite nonempty trit words. They can be specified without a search over invariant probabilities.

In this description \(a_n\) is exactly the number of trit words of length \(n\) whose infinite periodic repeats decode to \(k\). Distinct words give different paths. Equality is equality of infinite keys. The theorem does not supply a finite decision procedure for (2). For example \(k=2^\infty\) has the first-child loop, and the existence of another first return there is a [separate problem](split_maps.md). Neither an example of a biased cycle nor its impossibility follows from this test alone.

The necessity proof follows below. The [renewal calculation](key_renewal.md) and [realization proof](key_realization.md) give the converse.

## 1. The row law above a cycle

Fix a cycle. To obtain a horizontal row of keys at phase \(i\), mark the row of law \(e_{i+n}\) at a typical \(n\)-cut, then read up through the \(n\) layers. A digit \(a\) in the top row is marked with the colors beginning at its successive image cuts. Forgetting the final layer gives the previous experiment since \(D e_{i+n}=e_{i+n-1}\). Denote the law on full rows of infinite keys by \(\zeta_i\), its single-key marginal by \(\pi_i\). It is stationary and ergodic horizontally. At each finite horizon this follows by inducing on \(n\)-cuts in an ergodic row, and the inverse limit is ergodic by conditioning invariant functions on the increasing finite-horizon systems.

Let \(T\) translate marked rows horizontally and \(\Theta\) expand each key by (1), leaving the mark at the first child of the origin. Put \(R_{i,n}=r_i r_{i+1}\cdots r_{i+n-1}\), with \(R_{i,0}=1\). For any nonnegative measurable function \(G\) on rows of infinite keys,
\[
 \int\sum_{p=0}^{L_n(k_0)-1}G(T^p\Theta^n z)\,d\zeta_i(z)
                      =R_{i,n}\int G\,d\zeta_{i+n}.                \tag{5}
\]
Here \(k_0\) is the key at the origin in \(z\). For one step the image law is \(\zeta_{i+1}\) conditioned on a run start. This follows at each finite horizon by taking that extra derivative. The run-start intensity is \(1/r_i\) since its mean length is \(r_i\). Count every site of every run and iterate, as in [the length decomposition](key_mass.md#1-keep-an-entire-row-of-infinite-keys). In particular the expected length is \(R_{i,n}\).

One atom of \(\pi_i\) already makes \(\pi_i\) purely atomic. With probability one the atom occurs somewhere, by horizontal ergodicity. Knowing the seed digits and the phase at that occurrence gives every other phase by transporting it forward or backward through finite words. There are only countably many possibilities. All the other marginals are also countably atomic by (5). This argument does not yet require positive limiting length.

## 2. A live atom fills its cycles

On the marked law \(\zeta_i\), apply the length decomposition to one **block of \(s\) steps**. To make this use precise, the operator sends \(G\) to \(r^{-s}\sum_{p<L_s}G(T^p\Theta^s z)\). By (5) it is a positive integral-preserving contraction in \(L^1\). Its powers use \(ms\) steps. The telescoping estimate for a bounded difference \(g-g\circ T\) is \(2\|g\|_\infty r^{-ms}\). The horizontal invariant field is trivial, so for integrable \(G\),
\[
 \left\|r^{-ms}\sum_{p<L_{ms}}G(T^p\Theta^{ms}z)
                  -r^{-ms}L_{ms}\int G\,d\zeta_i\right\|_1\to0 .
\]
In particular consecutive normalized block lengths have \(L^1\) difference tending to zero, by using \(G=L_s/r^s\). Thus [the truncation proof](key_mass.md#3-every-persistent-portion-gives-a-fixed-weight) applies verbatim, with the bound on the operator at 1 replaced by \(2^s/r^s\) and a larger fixed ratio between cutoffs if necessary. It gives the two alternatives of that proof at multiples of \(s\).

Suppose \(k\) is live in phase zero. Since it is an atom, convergence to zero in probability is impossible. Thus \(L_{ms}/r^{ms}\) converges in \(L^1(\pi_0)\) to a mean-one weight. Its value at \(k\) is a number \(c>0\). The \(L^1\) limit above, applied to single-key indicators, gives
\[
       r^{-ms}\#\{p\in\theta^{ms}(k):\text{label at }p=l\}
                               \longrightarrow c\,\pi_0\{l\}       \tag{6}
\]
for every \(l\) in the countable alphabet. We may restrict to the atom since the sum depends only on the key at zero. The convergence is also in total variation by equality of the limiting total masses. Applying \(i\) additional steps, which multiply total variation by at most \(2^i\), yields
\[
  R_{0,ms+i}^{-1}\#\{p\in\theta^{ms+i}(k):\text{label at }p=l\}
                              \longrightarrow c\,\pi_i\{l\} .     \tag{7}
\]
Here we used (5) for the marginal. In particular \(L_{ms+i}(k)/R_{0,ms+i}\to c\).

In the same way the empirical law of the digit word of \(\theta^{ms+i}(k)\) tends to \(e_i\). For a cylinder test \(G\) on the digits, first apply the displayed block estimate to the sum of \(G\) over the next \(i\)-step descendants. Its mean is \(R_{0,i}\int G\,de_i\). At the two endpoints at most twice the radius of the cylinder in the whole expanded word is in question. Replacing those sites by the periodic closure costs \(o(1)\) after normalization. The resulting test is constant on the atom.

A live atom in phase zero cannot occur in any other phase. If it did, the same lengths at multiples of \(s\) would make it live there, and their empirical laws would have two different limits. Also, a path to \(k\) at step \(n\) gives it positive mass under \(\pi_n\) by (5). Consequently all returns have \(s\mid n\). By (6) their counts satisfy \(a_{ms}/r^{ms}\to c\pi_0\{k\}>0\), so there are returns at **every sufficiently large multiple** of \(s\). In particular \(s=d\).

## 3. Necessity of the two tests

For real \(0\le z<1\) put
\[
          U(z)=\sum_{m\ge0}a_{ms}r^{-ms}z^m,\qquad
          F(z)=\sum_{m\ge1}f_{ms}r^{-ms}z^m .
\]
By splitting at the first return, \(U=1+FU\). The coefficients of \(U\) are bounded and converge to \(c\pi_0\{k\}\). Splitting off a finite initial segment gives
\[
                 (1-z)U(z)\to c\pi_0\{k\}\quad(z\uparrow1).
\]
Thus \(F(1)=1\). By monotone convergence applied to \((1-F(z))/(1-z)\), \(M=s/(c\pi_0\{k\})\). This proves the first line of (2).

Splitting at the **last** return, allowing time zero, gives
\[
                      L_n(k)=\sum_{0\le t\le n} a_t b_{n-t}.       \tag{8}
\]
Take \(n=ms+i\) and divide by \(r^n\). The left side tends to \(cR_{0,i}/r^i\). Retaining just finitely many \(b\)-terms bounds every partial sum of \(\beta_i\) by \(R_{0,i}/(r^i\pi_0\{k\})\). Now use dominated convergence in (8) since the normalized \(a_t\) are bounded and the normalized \(b\)-terms summable. We get equality,
\[
                      \beta_i=\frac{R_{0,i}}{r^i\pi_0\{k\}} .
\]
All identities in (4) follow. The empirical limits prove uniqueness if the cycle exists. The converse requires showing that the two tests make these limits ergodic laws on genuine smooth rows. This is proved in [the realization theorem](key_realization.md).
