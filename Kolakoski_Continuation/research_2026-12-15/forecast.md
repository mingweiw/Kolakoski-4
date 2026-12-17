# What can a histogram tell us about prediction?

17 December 2026 · Identities and finite measurements

At each of \(t=2^N\) sites in \(W=221121\ldots\), take the parities of \(i,S(i),\ldots,S^{h-1}(i)\) for the prefix sum \(S\). There are \(M=2^h\) possible lists. Count the twos and ones on each list, giving vectors \(x\) and \(y\). We compare two experiments.

* Predict the digit on a list, starting with the fair guess.
* After expanding to \(T=S(t)\) positions, predict whether the next digit agrees with this one, starting with probability \(1/3\). This time group by the digit and the first \(h-1\) parities.

The savings are reductions in **total** log loss, in nats, fitting on the sample used to measure them. No unseen digits are predicted. We can compute the savings from marginal count distributions. This also suggests a numerical benchmark that does not model the dependence between sites.

## 1. A third experiment

As in [the square identity](skew_balance.md#1-what-one-expansion-does), write \(B\) for the permutation keeping the first color and advancing the remaining list by reading that color. Use pushforward on count vectors. Set
\[
               z=x+y,\qquad c=x+y+Bx,\qquad b=c-x=y+Bx .
\]
Then \(c\) gives the output counts in the second experiment, \(x\) counts the agreements and \(b\) the disagreements. An output occurrence comes from one of three positions, the first or second site of a double run or a singleton run. Their counts are \(x,Bx,y\). The third experiment fits these three alternatives in each output class, starting from \(1/3\) for each.

Let \(f(j)=j\log j\) with \(f(0)=0\) and \(F(v)=\sum_k f(v_k)\). By fitting the empirical proportions within each nonempty class, the three gains are
\[
 \begin{aligned}
   I &= F(x)+F(y)-F(z)+t\log2,\\
   K &= F(x)+F(b)-F(c)+T\log3-t\log2,\\
   Q &= 2F(x)+F(y)-F(c)+T\log3 .
 \end{aligned}                                                     \tag{1}
\]
Here \(F(Bx)=F(x)\) and \(\sum b_k=t\). If \(u,w\) are the lists at positions \(0,t\), the incoming count vector is a permutation of \(b\) and differs from \(z\) only by subtracting one at \(u\) and adding one at \(w\). Hence
\[
 I+K-Q =
 \begin{cases}
 f(z_u-1)-f(z_u)+f(z_w+1)-f(z_w),&u\ne w,\\
 0,&u=w .
 \end{cases}                                                       \tag{2}
\]
In particular \(|I+K-Q|\le 1+\log t\), since the increments of \(f\) up to \(t\) lie between zero and this bound. Dividing by \(M\), the correction vanishes at each fixed \(N-h\) as \(N\) increases.

The [prediction criterion](moving_prediction.md) can use either binary gain. By (2) it can also use \(Q\) as an \(o(t)\) test along a growing list length, provided the second experiment is performed at the corresponding output length. Indeed the [single-cut estimates](skew_local.md) compare \(1+K\) with \(1+I\) at these two lengths. Alternatively one always has \(K\le Q\) by merging the two types of disagreement.

## 2. Seven statistics

The [score file](data/forecast.csv) covers \(5\le N\le33,\ 1\le h\le N-4\). An integer \(d\) in any of the last seven columns means that the **total** lies in \([d,d+1]10^{-9}\). Before the three gains come the two scores
\[
              \sum_{z_k>0}\frac{(x_k-y_k)^2}{z_k},\qquad
              \sum_{c_k>0}\frac{(3x_k-c_k)^2}{c_k}.
\]
After the gains are two square-root errors. Let \(n_a\) run over all \(2M\) digit and list counts, including zeros. Let \(L_a\) be the length of the corresponding tile at height \(h\), and let \(\mu=t/(2M)\), \(q=3/2\). The totals are
\[
 H=\sum_a(\sqrt{n_a}-\sqrt\mu)^2,\qquad
 H_L=\sum_a\frac{L_a}{q^h}(\sqrt{n_a}-\sqrt\mu)^2 .
\]
The second total gives the [physical graph error](physical_gap.md) upon division by \(t\). The table below divides each total by **the number \(M\) of lists**, so \(\mu=8\) stays fixed.

| \(N\) | \(h\) | \(I/M\) | \(K/M\) | \(Q/M\) | \(H/M\) | \(H_L/M\) |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 8 | .436499 | .386838 | .823337 | .392522 | .382919 |
| 16 | 12 | .502828 | .496347 | .999051 | .502467 | .503638 |
| 20 | 16 | .513822 | .507755 | 1.021578 | .527509 | .527697 |
| 24 | 20 | .518735 | .514395 | 1.033131 | .535323 | .535403 |
| 28 | 24 | .519395 | .514533 | 1.033928 | .535684 | .535709 |
| 29 | 25 | .518871 | .514075 | 1.032947 | .535117 | .535165 |
| 30 | 26 | .518735 | .513921 | 1.032656 | .535023 | .535078 |
| 31 | 27 | .518829 | .514064 | 1.032893 | .535088 | .535104 |
| 32 | 28 | .518873 | .514128 | 1.033001 | .535221 | .535237 |
| 33 | 29 | .518964 | .514198 | 1.033163 | .535306 | .535314 |
| Poisson | | .519036 | .514261 | 1.033296 | .535389 | .535389 |

The largest observed repeat gain per list over the **whole** table is about \(0.938470\) at \(N=25,h=5\). The largest digit gain per list is about \(0.720036\) at \(N=22,h=4\). No uniform upper bound over uncomputed prefixes follows.

## 3. The Poisson row

Write \(Z_m\) for a Poisson variable of mean \(m\) and \(A_m=E f(Z_m)-f(m)\). Substitute the Poisson marginal laws of means \(\mu,\mu,2\mu,3\mu,2\mu\) respectively for \(x,y,z,c,b\) into (1), and replace \(T/M\) by \(3\mu\). The terms involving \(f\) at the means cancel. This gives
\[
     2A_\mu-A_{2\mu},\qquad A_\mu+A_{2\mu}-A_{3\mu},\qquad
     3A_\mu-A_{3\mu}.
\]
For either square-root column use \(2E(\sqrt{Z_\mu}-\sqrt\mu)^2\), with the same marginal for counts sampled either uniformly or with length weights. Thus the comparison needs no joint Poisson assumption. Convergence in distribution to those marginals, together with uniform integrability of the corresponding \(f\)'s, would imply the first three limits at fixed \(\mu\). For the square-root columns, uniform integrability of the counts suffices. No such convergence is proved here.

The [distance file](data/phase_poisson.csv) uses \(N-h=4,\ldots,8\) and gives eight total variation distances to the specified Poisson laws. The columns are for \(y,x\), both digits pooled, \(z,c,b\), the pooled counts weighted by \(L_a\), and the output counts weighted by child lengths. For instance at \(N=29,h=25\), the distances for the pooled counts, list counts and length-weighted pooled counts are \(0.000148590,\ 0.000379843,\ 0.000161322\), respectively. At \(N=32,h=28\) the corresponding distances are \(0.000087663,\ 0.000085129,\ 0.000087031\). At \(N=33,h=29\) they are \(0.000051437,\ 0.000080206,\ 0.000046242\). The first and last use mean eight, the middle one mean sixteen. See [one-sided tests](count_tails.md) for the distinction between the behavior of an unlabeled histogram and a conclusion about actual word frequencies.

## 4. Checks and precision

The [compressed integer histograms](data/phase_histogram.csv.gz) group the five counts above by their value \(j\). Two columns accumulate the total lengths at each count. The final columns sum \((x-y)^2\) by the value of \(z\) and \((3x-c)^2\) by the value of \(c\). The [traversal](dyadic.hpp) computes them while reducing to shorter lists. The [score check](verify_forecast.py) tests every zeroth, first and second moment, (2), the two square scores and the weighted absolute error against the earlier tables. It rebuilds the small cases from literal digits, including the adjacent digit for the repeat scores. Integer square roots and the [integer bounds for logarithms](verify_split_information.py) give the stated enclosures.

For both the distances and the [reference table](data/forecast_reference.csv) the unit is \(10^{-12}\), with the same one-unit enclosure. The [Poisson check](verify_phase_poisson.py) sums exact relative weights \(L!m^k/k!\) through \(L=4m+192\). Each omitted term is less than half its predecessor. After normalization, the error in total variation is bounded by the last retained term divided by the retained sum. For the reference functions the bound \((k+m)^2\) and the same comparison of successive weighted terms control the omitted tail. The code checks the slack for each mean.
