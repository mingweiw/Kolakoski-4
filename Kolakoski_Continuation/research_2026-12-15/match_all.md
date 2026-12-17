# Controlling all match lengths at once

17 December 2026 · Proposed proof for review

Take any list of \(D_N=2\cdot3^N\) marked sites in smooth hierarchies, with repetitions allowed, and choose one index uniformly. Write \(\mu\) for this sampling rule. There is no stationarity assumption. At the chosen site take \(a\ge1\) digits backwards and \(b\ge1\) forwards, including the site in both arms. In this interval of \(a+b-1\) digits observe the digit and first \(k\) trits at **every** site, with \(k\ge0\). Let \(m(a,b,k)\) count the indices giving the very same record for these parameters. Include the chosen index. Write \(H_-,H_+\) for the two trimmed derivative heights of the ordinary arms. Put
\[
      L=\max\{H_-,H_+,k\},\qquad R(a,b,k)=\frac{m(a,b,k)}{3^{(N-L)_+}}.
\]
Let \(U_N\) be the ordinary depth-\(N\) address at the chosen site and \(M_N=m(1,1,N)\) its multiplicity in the list.

**Theorem.** For all \(N\ge1,\ B,t>0\),
\[
 \boxed{\begin{aligned}
 \mu\{\inf_{a,b,k} R(a,b,k)<1/t\}&\le 81/t,\\
 \mu\{\sup_{a,b,k} R(a,b,k)>t\}
                 &\le \mu\{M_N>B\}+25B/t .
 \end{aligned}}                                                    \tag{1}
\]
Thus tightness of the initial address counts is **equivalent** to tightness of the largest absolute log error, simultaneously for every choice of interval through that site, every length and every marking depth. The parameters can be selected after looking at all the counts. Comparisons use the same selected parameters at every trial index. Taking \(a=1,k=0\) gives a result for ordinary forward matches alone.

## 1. Lower counts, with no hypothesis

For each \(i\ge0\) extend each arm to the shortest length of height \(i+1\), and read the two resulting arms with marks at depth \(i\). Denote this observation, including the lengths, by \(A_i\). The observations are nested. Each \(A_i\) determines all the requested records at that index with \(L\le i\), since a shorter arm of height at most \(i\) stops before the indicated length. The lengths defining \(A_i\) are recognized from the two digit strings alone.

Each of these two extended arms meets at most eight \(i\)-tiles. Indeed deletion of the last site in reading order gives height at most \(i\) and hence at most seven touching tiles by the [window bound](word_entropy.md#the-window-estimate). Restoring the site adds at most one. The common tile at the origin is counted in both arms. Thus at most fifteen driver digits are involved. Every smooth word of length through fifteen has height at most four, as is seen by the [short enumeration](verify_capped_words.py). By the [marked mass formula](marked_law.md#1-an-exact-probability) and stationarity,
\[
                         \rho[A_i]\ge 1/(81D_i).
\]
The prescribed arm lengths require no extra conditioning because the observation itself verifies both stopping rules.

For a failure of the lower bound at some parameters, necessarily \(L<N\), provided \(t\ge1\). The count of its \(A_L\) is then below \(D_N/(tD_L)\). Stop at the first \(i\le N\) with such a small count for \(A_i\). The selected cells are disjoint and each has empirical mass less than \(81/t\) times its canonical mass. Sum to get the first bound in (1). For \(t<1\) it is automatic.

## 2. Upper counts from three nested observations

Discard the sampled indices with \(M_N>B\) for the purpose of bounding probability. Use the **original** counts to locate the exceptional cells. The three nested families are

1. the address \(U_i\) at the mark, for \(0\le i\le N\),
2. the shortest ordinary forward word of height \(i\), denoted by \(V_i^+\), for \(1\le i\le N\),
3. the corresponding backward word \(V_i^-\).

A failure at \((a,b,k)\) implies a cell count greater than \(tD_N/D_i\) in at least one of these families at \(i=\min(L,N)\). Choose a maximizing arm or use the mark when \(k=L\). Reversal preserves height and permutes the set of tile addresses by reversing each tile and its offset.

In each family select the first excessive count along a path. Each selected cell has empirical mass greater than \(t/D_i\), so the sum of \(1/D_i\) over selected cells of one family is at most \(1/t\). An address cell at depth \(i\) admits \(3^{N-i}\) full addresses by the trit representation. Either arm cell admits at most \(4\cdot3^{N-i+1}\), since the [four-address bound](height_address.md) gives at most four choices at depth \(i-1\). Each possible \(U_N\) supplies at most \(B\) remaining sites. Summing their empirical masses gives the second bound because \(1+12+12=25\).

## 3. The probability of a match as a reference scale

Let \(p\) denote the canonical mass of the observed record at its chosen parameters. Since \(A_L\) determines that record and each maximizing arm has ordinary mass at most \(3^{-L}\) when the arm attains \(L\), we have
\[
             \frac{1}{81D_L}\le p\le \frac{2}{D_L}.
\]
Consequently the normalization in (1) can also be replaced, up to absolute factors, by \(\max(1,D_Np)\). This formulation includes very rare patterns for which a single occurrence already exceeds the reference count.

For **forward digits alone** there is an especially simple version. Let \(w_l\) be the length-\(l\) word at the sampled site and \(m_l\) its count. For any \(u>0\)
\[
        \mu\{\exists l\ge1:\ m_l<uD_N\rho[w_l]\}\le u .              \tag{2}
\]
Indeed stop at the first such ordinary prefix and sum the empirical masses of disjoint cells. A corresponding upper estimate follows by stopping at the first excessive prefix only up to the shortest word \(C_N\) of height \(N\) with a singleton terminal. Later counts are no larger than that of \(C_N\). Each \(C_N\) admits at most five \(U_N\) by the [forward stopping theorem](stopping_test.md). In detail, each early stopped prefix is a union of \(D_N\rho[w]\) cells of type \(C_N\), since all such cells have mass \(1/D_N\). On a surviving site with \(M_N\le B\), each contributes at most \(5B\) choices of site to this union. Consequently
\[
 \mu\{\exists l\ge1:\ m_l>t\max(1,D_N\rho[w_l])\}
                       \le\mu\{M_N>B\}+5B/t.                        \tag{3}
\]
The first digit, every subsequent binary decision and the end of a ternary choice are distinguishable directly from the forward digits. In particular \(C_N\) is a stopping prefix.

Conversely, apply the forward estimate at the observed length \(|C_N|\). Tightness of its count suffices for tightness of \(M_N\) by the five-choice comparison in the opposite direction. Indeed the sites with \(C_N\) counts at most \(B\) in any address class supply at most \(5B\) sites, and at most \(D_N/t\) classes can have address counts greater than \(t\). Thus **the uniform forward version alone** is equivalent to the full hypothesis in (1).

For a one-sided word such as \(W\), only the forward version needs to be used. It holds from the very first site, by extending the driver to the left in the smooth shift at any fixed height and preserving the right half under integration. In the two-sided statements near a left endpoint, the compared strings must be taken in genuine smooth continuations. The [empirical power law](match_speed.md) explains what (2)–(3) imply for ordinary digit counts at specified physical lengths.
