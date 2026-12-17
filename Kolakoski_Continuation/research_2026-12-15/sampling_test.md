# Complete coverage when independent draws would miss hundreds of words

16 December 2026 · Finite calculation and proposed estimates

Use the first \(D=2\cdot3^{33}=11\,118\,121\,133\,111\,046\) digits of \(W=221121\ldots\) or \(K=1W\). For each length \(n\) take all \(M=D+1-n\) windows inside that prefix. Compare their count histogram with a reference experiment drawing **\(M\) independent words** from the canonical law \(\rho_n\) on length-\(n\) words. Let \(U\) be the number of missing smooth words and \(T\) the total variation distance of the histogram normalized by \(M\) from \(\rho_n\).

The observed total variation at length one million differs from the reference **mean** by less than \(5.6\cdot10^{-7}\). Yet the chance that the reference experiment misses at least as many words as actually missing is less than \(10^{-47156}\). In the other direction, at length 668,428 everything is present, an event with reference probability less than \(10^{-198}\).

| Length | Observed missing | Mean missing, independent | Observed TV | Mean TV, independent |
|---:|---:|---:|---:|---:|
| 500,000 | 0 | 11.334 | .04332448 | .04332690 |
| 600,000 | 0 | 197.971 | .05614400 | .05614570 |
| 668,428 | 0 | 456.483 | .06488520 | .06488666 |
| 668,429 | 1 | 456.959 | .06488532 | .06488678 |
| 700,000 | 180,661,409 | 179,108,071.228 | .06873321 | .06873462 |
| 800,000 | 9,967,027,781 | 9,931,765,608.846 | .08175834 | .08175972 |
| 1,000,000 | 76,586,305,405 | 76,457,330,227.140 | .11146635 | .11146691 |

The two starting conventions agree at the displayed precision. The independent laws at distinct lengths need not be coupled in any way for these comparisons. These are deterministic comparisons with a specified probability model. They neither test nor presume ergodicity of a canonical row.

## 1. Means and tails

Write \(p_v=\rho[v]\), \(m_v=\lfloor Mp_v\rfloor\). The reference means are exactly
\[
 \begin{aligned}
  \mu=EU &= \sum_v(1-p_v)^M,\\
  ET &=\sum_v p_v(1-p_v)
         \Pr\{\operatorname{Bin}(M-1,p_v)=m_v\}.
 \end{aligned}                                                     \tag{1}
\]
For the second identity write \(T\) as the sum of positive deficits \((p_v-C_v/M)_+\). In each truncated binomial sum, use \(j\Pr(C_v=j)/M=p_v\Pr(\operatorname{Bin}(M-1,p_v)=j-1)\) and condition the unweighted term on the last trial. This leaves just the displayed boundary term.

For a specified subset of cells the probability they are all absent is at most the product of their absence probabilities, since \(1-\sum p_v\le\prod(1-p_v)\). The analogous assertion holds for being all present. Indeed conditioning on one cell being absent is distributed as replacing each of its hits by an independent draw conditioned to avoid that cell. This can only help the event that all the other designated cells are hit. Conditioning instead on a hit can only hurt that event. Apply induction.

By expanding products with nonnegative coefficients one obtains, for every \(z\ge0\),
\[
                       E z^U\le e^{(z-1)\mu}.
\]
For \(z\ge1\) use factors \(1+(z-1){\bf1}_{\rm absent}\). For \(0\le z\le1\) use \(z+(1-z){\bf1}_{\rm present}\), with \(0^0=1\). Therefore
\[
  \Pr(U=0)\le e^{-\mu},\quad
  \Pr(U\le1)\le512\,e^{-(511/512)\mu},\quad
  \Pr(U\ge u)\le e^{-(u-\mu)^2/(2u)}\quad (u>\mu).
\]
For the last bound set \(z=u/\mu\) and integrate \(1-\mu/t\) or use \(-\log x-1+x\ge(1-x)^2/2\) at \(x=\mu/u\). At the actual first omission \(n=668429\), the reference probability of missing at most one word is less than \(10^{-195}\). These bounds are for the stated individual lengths.

## 2. Distance to *any* attainable histogram

Here is a separate obstruction that uses no computed prefix at all. Fix \(n,M\), and let \(P\) be smooth complexity at \(n\), \(G\) the [number of forced chains](forced_chains.md). Set \(L=\lfloor(P-G)/2\rfloor\). Suppose \(M\min_v p_v\ge8\). For the independent experiment,
\[
 \begin{aligned}
  \Pr(\text{histogram attainable on any smooth row})&\le 8\sqrt M\,2^{-L},\\
  \Pr\left(\inf_Q \|\widehat\rho-Q\|_{\rm TV}<\frac{L}{8M}\right)
       &\le 8\sqrt M\, e^{-L/8},                                  \tag{2}
 \end{aligned}
\]
where \(\widehat\rho\) is its empirical law and \(Q\) ranges over all distributions from \(M\) consecutive starts on smooth rows. Here \(M\ge1\).

Indeed pair off words inside each chain to get at least \(L\) disjoint pairs. The two word counts in any attainable pair differ by at most one. First take independent Poisson counts of means \(Mp_v\). At mean \(\lambda\ge8\) every atom has probability at most \(e^{-8}8^8/8!<1/6\). The maximal atom is continuous and nonincreasing on each successive interval of unit length by differentiation. Thus each pair has probability at most \(1/2\) of satisfying the count restriction, by conditioning on the first count. All pair tests are independent. With probability at least \(1-e^{-L/8}\), at least \(L/4\) of the \(L\) pairs violate it, by Hoeffding's inequality. Each violation requires at least one unit of absolute count change, yielding the second distance bound.

Condition the sum of the Poisson counts to be \(M\). This gives the exact independent-draw law and costs a factor at most \(8\sqrt M\). Indeed a Poisson variable of mean \(M\) has mode \(M\), and at least \(3/4\) of its mass lies within \(2\sqrt M\) of that mode. This proves (2).

At one million, \(L=456\,068\,427\,723\,367\), the minimum weight is \(9/D\), and \(8\sqrt M<2^{30}\). The probability of attaining **any** smooth-row histogram is at most \(2^{-456068427723337}\). With an exception of probability at most \(2^{-57008553465390}\), even the nearest such distribution is at TV distance **at least .0051275** from the reference draw. Similar distances to a common center need not mean similar histograms.

## 3. Audit

The [script](verify_sampling.py) obtains the full mass spectrum by the [two-tree identity](renyi.md), so only a few distinct probabilities enter (1). It encloses \((1-p)^j\) by binary powering rounded down and up at every multiplication on the grid \(10^{-300}\). All other factors are rational, including the binomial coefficients. Agreement of the two endpoint truncations is required at the displayed table scales. The script checks \(1,056\) small binomial cases directly and verifies the elementary constant bounds. In the [results](data/window_sampling.csv), the logarithmic bounds are positive magnitudes in the negative exponents. The last three columns concern (2). The [observed counts](data/window_samples.csv) use the separate [prefix calculation](prefix_law.md).
