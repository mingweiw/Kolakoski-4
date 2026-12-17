# A uniform bound on all pairs of observations at a site

17 December 2026 · Proposed proof for review

In the [two-height test](adaptive_pairs.md) the upper height must be sufficiently large compared with the lower one. Here the second observation can even be **below** the first. The price is that a site must pass at many different scales. We obtain a bound independent of the size of the interval, the number of heights tested and the location of the tests.

Use the global ratios \(g_d\) and local counts \(m_h\) of [(1) there](adaptive_pairs.md), including the option to choose between addresses and either of the two forward words. Let
\[
 \Lambda=\log3/\log(3/2),\qquad
 0\le\beta<r_0=\log(4\cdot1.13675/3),\qquad \sigma>0.
\]
Allow local caps \(R_h\ge1\) satisfying \(\limsup h^{-1}\log R_h\le\beta\). For the global observation take any nonincreasing function \(v:(0,\infty)\to[0,1]\) with
\[
             \sum_{j\ge2}v(\exp(\delta j\log j))<\infty
                    \quad\text{for every }\delta>0.                 \tag{1}
\]
Examples are a fixed cutoff \(1_{\{g\le M\}}\), \(\min(1,g^{-\alpha})\) with any \(\alpha>0\), or even
\[
 v(g)=\frac1{\log(e+g)\,[\log\log(e^e+g)]^\epsilon},
                     \qquad \epsilon>0.
\]
The last example follows by comparison with \(1/(j(\log j)^{1+\epsilon})\).

At a uniform site of \(I\) put
\[
 w_h=\min(1,R_h/m_h),\qquad V_h=\sup_{d\ge\sigma h}v(g_d),\qquad
 T=\sum_{h\ge1}\frac{w_h V_h}{h}.
\]
The sum is finite for each finite \(I\) since \(m_h\ge D_h/|I|\). An arbitrary selection of the pairs can only reduce \(T\).

**Theorem.** If the canonical law is nonergodic, then
\[
 \boxed{\quad
     \sup_I E_I\exp\{cT\log(1+T)\}<\infty
    \quad\text{whenever}\quad
    0<c<\frac1{\log(\Lambda/(1-\beta/r_0))}.
 \quad}                                                          \tag{2}
\]
The supremum includes all smooth hierarchies. In particular for subexponential caps the coefficient can approach \(1/\log\Lambda\), independently of \(\sigma\) and of \(v\) in (1). The bound itself may depend on these choices. The assertion can also use the actual component entropy \(r\) in place of \(r_0\) in the nonergodic case.

## Tests on the prescribed word

* A sequence of observations with unbounded **mean** \(T\) would imply canonical ergodicity. This suffices even for the slowly decreasing global weights in (1).
* Suppose for every \(\eta>0\) some fixed \(M\) works as follows. At a uniform site of the prefix of length \(D_N\), with \(v=1_{\{g\le M\}}\), the limiting upper probability of \(T<L\) is at most \(\eta\) for every fixed \(L\). Then every ordinary canonical word frequency follows. Indeed the means are unbounded. For any fixed \(H\), if there is no global pass above \(H\), the sum is bounded by \(1+\log(1+H/\sigma)\). Hence the [transfer condition (8)](adaptive_pairs.md#transfer-to-the-prescribed-word) holds.
* Arbitrarily sparse tests are possible. Fix any \(b>1\). In each band \([b^i,b^{i+1})\) give **one point** for any \(h\) with \(m_h\le R_h\) and some global pass \(g_d\le M,\ d\ge\sigma h\). In the nonergodic case the number of points has a uniform tail at most \(\exp(-c_b t\log t)\) at large \(t\), for some \(c_b>0\). Thus unbounded expected points suffice for canonical ergodicity, and the preceding in-probability test with points in place of \(T\) gives all frequencies. Equivalently one can count a chain of successful heights with successive ratios at least \(b\), up to a factor two by taking alternate occupied bands.

No lower bound of the required kind is known here for unbounded prefixes. These are implications of a restriction on arbitrary smooth hierarchies.

## Proof

Assume nonergodicity, so \(r>r_0\). Fix \(0<a<1-\beta/r\), choose \(\beta<\theta<(1-a)r\), take \(\lambda>1,\ S>\lambda\Lambda\), and write \(b_i=\lambda^i,\ s_i=\lceil S b_i\rceil\). Use the [localization lemma](many_bands.md#localization-lemma) as in [the harmonic estimate](harmonic_caps.md#proof). It gives flags \(F_i\) readable from \(z_{s_i}\), necessary for any local **address** count \(m_h^z\le e^{\theta h}\) in the band. Under \(\rho\) their total \(Z\) satisfies, for any integer \(p\) with \(a\lambda^p>S\),
\[
             \rho\{Z\ge t\}\le e^{-c_1 t\log t}
                  \quad (c_1<1/p,\ t\text{ large}).                \tag{3}
\]
Indeed the main flags depend on disjoint pieces of independent trits within each residue class modulo \(p\) and have summable probabilities. The additional errors have exponentially small probabilities in \(b_i\). The factorial moment argument in (5) of the harmonic estimate proves (3).

For the forward options choose small \(\xi>0\) with \(\beta+3\xi<\theta\). At each site call a band exceptional if any height in it has \(m_h^z>e^{\xi h}m_h\). By [(7) of the two-height test](adaptive_pairs.md#the-lower-height-and-its-interval),
\[
        \mu_I\{\text{at least }t\text{ exceptional bands}\}
           \le \sum_{h\ge b_{t-1}}24e^{-\xi h}.
\]
This is uniform and decreases faster than \(e^{-C t\log t}\) for every \(C\). Off the exceptional bands and off the flags, \(w_h\le e^{-\xi h}\) for all large \(h\). Write \(J\) for the number of exceptional bands. A band costs at most \(\log\lambda+O(1/b_i)\) even with all credits equal to one. Thus
\[
  T\le C_0+(\log\lambda)
        \left(J+\sum_{j\ge1}Y_j\right),
 \quad Y_j=\sup_{d\ge\sigma b_{i_j}}v(g_d),                         \tag{4}
\]
where \(i_j\) is the index of the \(j\)-th flag at the site, in increasing order. Put \(Y_j=0\) if that flag does not occur. This ordering uses the flags, not the actual successes.

### A fixed loss of rank

Choose a fixed integer \(l\ge1\) with \(\sigma\lambda^l>S+1\). If the \(j\)-th flag occurs and \(j>l\), the \((j-l)\)-th is already readable by depth \(\sigma b_{i_j}\), since \(i_{j-l}\le i_j-l\). For each possible index \(i\), the event \(i_{j-l}=i\) is readable from \(z_{s_i}\). Apply [(6) of the two-height test](adaptive_pairs.md#why-searching-the-upper-heights-is-free) at this fixed depth and sum over \(i\). Those events are disjoint under \(\rho\), which gives
\[
        \mu_I\{Y_j>v(M)\}\le 6M\,\rho\{Z\ge j-l\},\qquad M\ge1.       \tag{5}
\]
Only a fixed number of ranks is lost, however small the constant \(\sigma\). Crucially, \(l\) does not replace the independence spacing \(p\) in (3).

Choose \(0<\delta<c_1\), \(M_j=\exp(\delta j\log j)\). By (1) the sum of \(v(M_j)\) over \(j\ge2\) is a fixed finite constant. For \(\sum_j Y_j\) to exceed \(t\) plus this constant, some \(j>t\) must have \(Y_j>v(M_j)\). Equations (3) and (5) give a probability at most \(e^{-c_2 t\log t}\) for all large \(t\) and every \(c_2<c_1-\delta\). For instance use \(j\log j\ge t\log t+(j-t)\log t\) to sum with an arbitrarily small further slack. The same conclusion holds with \(J\) added, after allowing an arbitrarily small fraction of \(t\) for \(J\) and reducing \(c_2\) slightly. By (4) and summing the resulting tail, every \(c<1/(p\log\lambda)\) is admissible.

Take \(a\) approaching \(1-\beta/r\) from below, \(\lambda\) decreasing to one, \(S\) approaching \(\Lambda\) from above, and \(p\) least with \(a\lambda^p>S\). This proves (2). For the band-count test simply take \(\lambda=b\). Each successful band either is exceptional, has a flag with \(Y_j=1\), or belongs to a fixed finite initial segment. The same proof without the harmonic factors gives the asserted tail.
