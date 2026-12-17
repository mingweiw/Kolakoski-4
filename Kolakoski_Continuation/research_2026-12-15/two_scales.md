# Two geometric sequences of prefix lengths

16 December 2026 · Proposed proof for review

Knowing the digit mean at \(D_N=2\cdot3^N\) leaves large gaps between the tested lengths. We give an exact condition on a second sequence of lengths that closes those gaps. It uses neither a distribution over addresses nor a prescribed value at the second sequence. A related result tests existence of **all** word frequencies without identifying the limits in advance.

Use \(W=221121\ldots\), \(S(n)=\sum_{i<n}W_i\), \(q=3/2\). Superscripts denote iteration, including \(S^0(n)=n\). Define
\[
             v_j(n)=\frac{S^{j+1}(n)}{S^j(n)},\qquad j\ge0 .
\]
Each entry is just a digit mean. Call a sequence of lengths \(a_N\) stable at \(j\) if
\[
                      v_j(a_{N+1})-v_j(a_N)\longrightarrow0.       \tag{1}
\]
Stability does not require that the means converge.

**Theorem 1.** Ordinary half-density in \(W\) is equivalent to these two conditions together.

* \(S(D_N)/D_N\to q\).
* The powers of two are stable at every fixed \(j\ge0\).

One can also interchange \(D_N\) and \(2^N\) in the test. Changing \(W\) to \(K=1W\) in the conclusion makes no difference. All the observations are defined on \(W\). The tests are open. In particular (1) at \(j=0\) alone is not the whole second condition.

**Theorem 2.** Without prescribing a limit at either sequence, stability of **both** at every fixed \(j\) is equivalent to
\[
    \sup_{n/C\le m\le Cn}
       \left|\frac{S(m)}m-\frac{S(n)}n\right|\longrightarrow0
                  \qquad\text{for every fixed }C>1.               \tag{2}
\]
In standard terms \(S\) is then regularly varying with index one. If in addition the digit means converge on just one sequence, the ordinary digit mean exists. The theorem by itself supplies no value for it.

**Theorem 3.** Let \(P_n(w)\) be the number of occurrences of a fixed finite word \(w\) wholly inside \(W[0:n]\), divided by \(n\). Then the following two statements are equivalent.

* For every \(w\), \(P_{a_{N+1}}(w)-P_{a_N}(w)\to0\) for \(a_N=2^N\) and also for \(a_N=D_N\).
* For every \(w\), (2) holds with \(P_m(w),P_n(w)\) in place of the two digit means.

Under these conditions, every subsequential limit of the empirical word laws is an [eigenmeasure of the run derivative](eigenlaws.md), with its own digit mean. In particular **if all word frequencies have limits on one sequence and their successive changes vanish on the other, all ordinary word frequencies exist**. No advance agreement between the two sequences, uniformity of a phase distribution or recognition of a canonical limit is assumed.

## 1. A continuous description of a subsequence

Extend \(S\) to \([0,\infty)\) by linear interpolation. It is an increasing homeomorphism with slopes 1 and 2. Given any sequence of integers \(n_i\to\infty\), pass to a subsequence on which
\[
               \frac{S(n_i x)}{n_i}\longrightarrow F(x)
\]
uniformly on compact sets. This uses only equicontinuity and boundedness on compact sets. The limit preserves both slope bounds in the sense of secants. By the absence of triples, \(4x/3\le F(x)\le5x/3\). All **fixed** iterates of \(S\) and its inverse have the corresponding convergence after rescaling. Indeed composition is continuous here on compact sets with uniformly bounded arguments. The lower slope bound gives convergence of the inverses.

Choose indices \(p_i,k_i\) with the last power of two and the last \(D\)-length up to \(n_i\), and pass further so that
\[
                 2^{p_i}/n_i\to u,\qquad D_{k_i}/n_i\to v .
\]
Here \(1/2\le u\le1,\ 1/3\le v\le1\). Fixed positive and negative shifts of the indices are all available. Put \(R(x)=F(x)/x\) for \(x>0\). We use two elementary facts.

1. \(R\) varies uniformly little between points of ratio close to one, on the whole positive axis. For \(y\ge x>0\), \(|R(y)-R(x)|\le 1-x/y\), by the secant bounds. The same estimate holds for the interpolated digit mean.
2. If such a function is constant on \(a2^{\mathbb Z}\) and on \(b3^{\mathbb Z}\), for any \(a,b>0\), the constants agree. There are points on those two grids with ratios arbitrarily close to one because \(\log2/\log3\) is irrational. No uniform approximation rate is needed.

Suppose (1) holds on powers of two for every fixed \(j\). Telescoping a fixed number of shifts of the index shows that \(R(F^j(u2^m))\) is independent of \(m\in\mathbb Z\). Multiplying the preceding ratios gives
\[
                     F^j(u2^m)=2^m F^j(u).                        \tag{3}
\]
Thus \(R\) is constant on **each** grid \(F^j(u)2^{\mathbb Z}\). The same argument at the other sequence gives grids \(F^j(v)3^{\mathbb Z}\) when that stability assumption is made.

## 2. From the grids to the whole axis

For Theorem 1 we already have \(R(v3^m)=q\) at every integer \(m\). Fact 2 therefore gives the value \(q\) on **every** grid (3), so \(F^j(u)=u q^j\). The union
\[
                        \{u q^j 2^m : j\ge0,\ m\in\mathbb Z\}
\]
is dense in the positive reals, since \(\log q/\log2\) is irrational. Hence \(R\equiv q\). In particular every subsequence has a further subsequence with \(S(n_i)/n_i\to q\). The converse follows by applying ordinary convergence at the expanded lengths. Interchange the two sequences using the irrationality of \(\log q/\log3\).

For Theorem 2, compare **every** grid of the first family with the unshifted grid \(v3^{\mathbb Z}\), and every grid of the second family with \(u2^{\mathbb Z}\). They all have a common value \(r\). Since \(r\ge4/3\), at least one of \(\log r/\log2\) and \(\log r/\log3\) is irrational. The corresponding family is dense. This proves \(F(x)=rx\) on the whole axis. The value \(r\) may at this point depend on the subsequence.

If (2) fails, choose \(n_i,m_i\) witnessing this and pass to a limit of \(m_i/n_i\in[1/C,C]\). Compact convergence to a linear function contradicts a fixed nonzero separation. Conversely \(a_N\) and any \(S^j(a_{N+1})\) have bounded ratio at fixed \(j\), giving (1) under (2). Ordinary convergence follows from (2) and convergence on a sequence of bounded successive ratios.

## 3. Lifting the argument to word frequencies

In the compactness argument also take the limits \(\nu_x[w]\) of \(P_{\lfloor n_i x\rfloor}(w)\), simultaneously for all \(w\) and locally uniformly for \(x>0\). One may interpolate the numerators first. They have increments zero or one, so the same compactness and ratio continuity apply, using a diagonal subsequence. For each fixed \(x\) the values specify a stationary probability on bilateral smooth words. Left and right consistency hold up to vanishing endpoint errors.

Let \(D\) act on a horizontal law by conditioning on a run start and reading the run lengths there. Let \(\lambda(\nu)=1+\nu[2]\). The self-run property gives
\[
           D\nu_{F(x)}=\nu_x,\qquad \lambda(\nu_x)=F(x)/x .         \tag{4}
\]
Indeed a prefix ending at \(S(t)\) comprises exactly the first \(t\) runs started at the origin. Counts of starts with any fixed run pattern need only a bounded collar. The discrepancy at either end is bounded and conditioning is valid since at least half the sites start runs, up to an endpoint error. This proves (4) at all \(x>0\) by the convergences above.

The first condition in Theorem 3 makes \(\nu_x\) constant on each of \(u2^{\mathbb Z}\) and \(v3^{\mathbb Z}\). By the comparison in fact 2, applied to each cylinder, the common law is the same, say \(\eta\). Write
\[
              d=\frac1{\lambda(D\eta)}.
\]
Whenever \(\nu_y=\eta\), (4) gives \(\nu_{F^{-1}(y)}=D\eta\) and \(F^{-1}(y)=dy\). In particular \(D\eta\) is the common law on \(du2^{\mathbb Z}\). Comparing to \(v3^{\mathbb Z}\) proves \(D\eta=\eta\). Thus with \(r=\lambda(\eta)\), the law stays \(\eta\) on all grids \(r^{-j}u2^{\mathbb Z}\) and \(r^{-j}v3^{\mathbb Z}\). At least one union is dense as before. Every profile is constant. The same compactness contradiction proves the asserted uniform conclusion, and its converse is immediate. The normalized equality \(D\eta=\eta\) is precisely the linear run-start equation \(A\eta=\eta/r\).

## 4. A finite inequality for the first test

The following estimate quantifies what is lost in using just the two sets of lengths. Use log coordinates, \(f(y)=\log(S(e^y)/e^y)\) and \(\ell=\log q\). The function \(f\) is 1-Lipschitz because its derivative wherever defined is \(e^y S'(e^y)/S(e^y)-1\in[-1/2,1]\). Define the covering radii
\[
 \begin{aligned}
 B_H&=\sup_x\min_{0\le j\le H,\ m\in\mathbb Z}
                     |x-j\ell-m\log2|,\\
 C_P&=\sup_x\min_{0\le a\le P,\ k\in\mathbb Z}
                     |x+a\log2-k\log3| .
 \end{aligned}
\]
Each is half the largest cyclic gap on the corresponding circle and tends to zero. For \(N\ge H+3\) consider
\[
 \begin{aligned}
 d&=\max_{\substack{N-H\le i\le N+P\\0\le j\le H}}
       |\log v_j(2^{i+1})-\log v_j(2^i)|,\\
 t&=\max_{D_k\in[2^{N-H-1},\,2^{N+P+H+3}]}
       |\log(S(D_k)/D_k)-\ell|,\\
 E&=t+C_P+(H+1)P d .
 \end{aligned}
\]
Then
\[
           \boxed{\displaystyle
         \max_{2^N\le n\le2^{N+1}}
           |\log(S(n)/n)-\ell|\ \le\ B_H+(H+1)E .}                \tag{5}
\]

To prove it, fix \(N-H\le i\le N+1\) and \(j\le H\), and put \(x=\log S^j(2^i)\). For \(0\le a\le P\), the difference between \(\log S^j(2^{i+a})\) and \(x+a\log2\) is at most \(jP d\), by summing the first \(j\) log ratios. Find \(a\) so that \(x+a\log2\) is within \(C_P\) of a \(\log D_k\). The nearest \(k\) lies in the displayed range since \(C_P\le(\log3)/2\) and \(2^i\le S^j(2^i)\le2^{i+j}\). Lipschitz continuity costs \(C_P+jP d\) there, and returning to index \(i\) costs at most \(P d\). Thus every \(\log v_j(2^i)\) under consideration is within \(E\) of \(\ell\).

For a target \(\log n\) choose \(0\le j\le H\) and \(N-H\le i\le N+1\) with \(|\log n-i\log2-j\ell|\le B_H\), by nearest translation. The actual \(\log S^j(2^i)\) differs from \(i\log2+j\ell\) by at most \(jE\). One last Lipschitz comparison proves (5). The estimate is intended for the order of limits \(N\to\infty\), then \(P\to\infty\), then \(H\to\infty\). A short computation at modest values of these parameters need not give a competitive numerical discrepancy bound.

## 5. Finite readings at the two sequences

Start at every \(2^N\) and every \(2\cdot3^N\) up to \(2^{53}\). Iterate \(S\) while its input is at most \(2^{53}\), retaining the output even if it passes this limit. Combining duplicate inputs leaves [3,556 exact queries](data/scale_orbits.csv). The final one gives
\[
 S(2^{53})=13{,}510{,}798{,}885{,}273{,}016,\qquad
 2S(2^{53})-3\cdot2^{53}=6{,}323{,}056 .
\]
For each adjacent pair of starting lengths \(n,bn\) on the same sequence, let \(J\) count the available comparisons and let \(M=\max_{0\le j<J}|v_j(bn)-v_j(n)|\). These are ordinary differences, without logarithms. The table shows selected pairs with \(b=2,\ n=2^N\). The maximum is rounded **up** in units of \(10^{-15}\).

| \(N\) | \(2S(n)-3n\) | \(J\) | First maximizing \(j\) | \(\lceil 10^{15}M\rceil\) |
|---:|---:|---:|---:|---:|
|12|−6|69|0|1,098,632,812,500|
|18|−20|59|2|45,778,126,421|
|24|−250|48|1|6,705,566,263|
|30|−2,532|38|2|1,750,164,597|
|36|8,898|28|0|175,699,825|
|42|−231,382|18|0|21,554,570|
|45|267,888|12|1|11,464,214|
|48|−1,092,214|7|2|2,194,537|
|50|−2,286,342|4|1|1,185,349|
|52|−1,390,882|1|0|505,420|

In the [complete list](data/scale_changes.csv) the first maximizer occurs by \(j=6\) for all 53 dyadic pairs and by \(j=5\) for all 32 ternary pairs. A test at just the initial lengths can underestimate \(M\). At the far end of the experiment the number of available comparisons drops, until even this underestimate is impossible. There is no uniform conclusion about later iterates.

The [query engine](sum_queries.cpp) advances the two sequences of seeds together with a queue of their images. Between sorted inputs it reuses exact complete-tile lengths and sums, starting from the recorded cuts at heights 30 and 31. The [checks](verify_scales.py) reconstruct the entire set of inputs by iteration, verify ratios by integer comparison, use direct digits at small lengths, and compare every available \(D_N\) with the independent band scan. The deeper replay uses a different height to process the gaps between cuts. The two runs share the cut files.


## 6. Using a single list at the upper end

The [additional table](data/scale_extension.csv) continues the calculation through inputs \(2^{54}\). There are 142 new inputs, **3,698** distinct inputs in total. They supply 2,471 dyadic and 1,486 ternary comparisons. The latest first maximizing indices are still 6 and 5. The last dyadic pair from §5 now has two comparisons instead of one. Its larger difference occurs at the newly tested \(j=1\), raising the rounded bound at \(N=52\) from 505,420 to 710,042. For the new pair \(N=53\) there is one comparison and the corresponding integer is 93,326.

For a new input \(n\) take a preceding cut \(x=S^{31}(t)\). The two original lists of cuts still suffice to calculate \(r=S(t)\), since \(t\) is much smaller. Locate \(r\) by ordinal in the single height-31 list and integrate to get \(S^{31}(r)=S(x)\). As a cross-check the key at \(r\) must be the phase at \(t\) shifted down by one bit with the new high bit supplied by the parity of \(x\). From \(x\) to \(n\) use exact tile sums as before. The [checker](scale_extension.py) reconstructs all three sets of queries. It verifies both the closure under iteration of all the seeds and the absence of extraneous queries.

The new range includes \(D_{33}\) and reproduces the [independently scanned](data/prefix.csv) signed excess 15,085,592. At the dyadic endpoint the result is
\[
 S(2^{54})=27{,}021{,}597{,}772{,}227{,}242,\qquad
                 2S(2^{54})-3\cdot2^{54}=16{,}008{,}532.
\]
The [portable index](word_index.md) gives the same values with coarser starting cuts and a separate reconstruction of the driver.
