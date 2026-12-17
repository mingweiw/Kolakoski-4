# The global address census with a fair independent driver

16 December 2026 · Proposed proof for review

In the [classical census](censuses.md), the input to the integrations is \(W\) itself. Here the driver is **one sequence of independent fair 1s and 2s**. After \(h\) integrations take the first \(D_h=2\cdot3^h\) physical sites. This experiment has an exact limit theorem. It illustrates which features of the Poisson comparison require proof even in a random model. No independence assumption on \(W\) is made or needed for the comparison.

## 1. Statement

Put \(q=3/2\), \(N=2^{h+1}\), so \(N q^h=D_h\). An oriented tile type \(x\) consists of a digit and \(h\) entering colors, and has length \(L_h(x)\). A full address adds an offset in that tile. Each of the \(D_h\) possible full addresses is counted once as a cell, and \(g_h(z)\) denotes its multiplicity in the physical prefix, including zero if absent.

The answer involves a walk on one digit and an **infinite** list of colors. Starting at \(x=(a,\phi)\), move to \((b,g_a\phi)\) with \(b\) a fresh fair digit. Define
\[
  G(x)=\sum_{j\ge0}\Pr_x\{X_j=x\},\qquad
  \eta(x)=\Pr_x\{X_j\ne x\ \text{for all }j\ge1\}=1/G(x).
\]
The identity follows by restarting at each visit. The [positive walk estimate](phase_walks.md) gives \(1\le G(x)\le C\) uniformly. For the mixing distribution we need two laws of \(x\).

* \(P\) chooses the digit and all colors independently and fairly.
* \(Q\) is the [forward length tilt](regularity.md). Its density on the first \(h\) bits, starting with the digit, is \(L_h/q^h\). The terminal orientation is still hidden.

For \(0<\eta\le1\) take a Poisson number of mean \(\eta\) of independent positive geometric random variables with parameter \(\eta\). Thus each takes value \(r\ge1\) with probability \(\eta(1-\eta)^{r-1}\). Denote the law of the **sum** by \(H_\eta\), counting an empty sum as zero.

**Theorem.** With probability one in the same independent driver, simultaneously for all choices of the starting phases at each height,
\[
 \boxed{\qquad
      \frac1{D_h}\sum_{z}\delta_{g_h(z)}
             \longrightarrow \int H_{\eta(x)}\,dQ(x).
                   \qquad}                                           \tag{1}
\]
Convergence is in total variation and in every fixed positive moment. For the histogram of **unmarked** types among the first \(N\) driver letters, with one cell per type, the answer uses \(P\) instead of \(Q\). The same unmarked conclusion holds if one takes all complete tiles in the physical prefix.

In particular the limiting fraction of present full addresses and the limiting mean multiplicity at a uniform physical site are
\[
         1-E_Q e^{-\eta}\le 1-e^{-1},\qquad
         \lim_h \frac1{D_h}\sum_z g_h(z)^2=2E_QG\ge2 .             \tag{2}
\]
Each law \(H_\eta\) has mean one, mass \(e^{-\eta}\) at zero and second moment \(2/\eta\). The site histogram is the size bias of (1). Equality at **either** Poisson benchmark in (2) is equivalent to the Poisson(1) limit, and to
\[
  Q\{(a,\phi):\text{some nonempty positive word starting with }a
                        \text{ fixes }\phi\}=0 .                   \tag{3}
\]
Indeed a specified returning input word and the required next digit have positive probability. The event ranges over countably many words. We leave (3) open. Neither a finite absence of early returns nor an approximately Poisson histogram proves it.

In the other direction the [lower-level theorem](random_windows.md) gives convergence to **uniform** marked addresses whenever the number of levels dropped goes to infinity, even arbitrarily slowly. It gives all canonical window frequencies through lengths \(o(q^h)\) in this experiment.

## 2. Visits to one state

On the \(N\) states at height \(h\) first start the chain uniformly. Its stationary law is uniform, since each of the two phase moves is a permutation. Let \(C_x\) count visits to \(x\) at times \(0,\ldots,N-1\), and \(r_j(x)\) be the probability of a return after \(j\) steps from \(x\). Write
\[
  r_j(x)=\frac2N\mathbf1_{\{j\ {\rm even}\}}+e_j(x),\qquad
  B_h(x)=\sum_{j\ge1}e_j(x).
\]
By [the two time ranges in the walk estimate](phase_walks.md#1-statement),
\[
                |e_j(x)|\le C (1+j)^{-d},\qquad
                 d=\log 2/\log(7/5)>2 .                           \tag{4}
\]
Indeed for \(j\ge N^{1/d}\) the centered exponential bound is \(O(j^{-d})\). Thus \(\sum j|e_j|\) is uniformly bounded. For a fixed infinite \(x\), follow its successive truncations \(x_h\). At a fixed time \(j\), equality of the finite states decreases to equality of the infinite states, giving
\[
                     B_h(x_h)\longrightarrow G(x)-1 .             \tag{5}
\]
All the finite return probabilities from a state ignore the terminal color. Changing that bit changes it throughout the trajectory and affects none of the equality tests. Thus (5) may be averaged with weights \(L_h(x)/D_h\) using \(Q\) on the hidden-orientation fields. The unmarked uniform average uses \(P\).

For any fixed integer \(k\ge1\), order the selected times in increasing order. The Markov property gives
\[
 E\binom{C_x}{k}
    =\frac1N\sum_{j_1,\ldots,j_{k-1}\ge1}
           (N-\textstyle\sum j_i)_+\prod_i r_{j_i}(x) .
\]
Use the two terms in (4)'s decomposition. With \(l\) parity terms and the other gaps summing to \(s\), the summed contribution of the parity terms is
\[
  \frac1N\left(\frac2N\right)^l
       \sum_{u_1,\ldots,u_l\ge1}(N-s-2\textstyle\sum u_i)_+
                =\frac1{(l+1)!}+O_k((1+s)/N).
\]
At \(s=0\) this is \(\binom{N/2}{l+1}/(N/2)^{l+1}\) by counting increasing tuples. Varying \(s\) costs at most \(s/N\). Absolute summability with the first moment now gives, uniformly in \(x\),
\[
         E\binom{C_x}{k}
          =\sum_{l=0}^{k-1}\binom{k-1}{l}
               \frac{ B_h(x)^{k-1-l}}{(l+1)!}+O_k(N^{-1}).         \tag{6}
\]
At \(B=G-1\) the polynomial on the right is the coefficient of \(t^k\) in \(\exp(t/(1-Bt))\). This is exactly \(E_{H_{1/G}}(1+t)^C\), by the generating function of the positive geometric distribution.

There is a useful finite interpretation. For \(m=\lfloor N^{1/d}\rfloor\) let \(\eta_h(x)\) denote the probability of no return by \(m\) from \(x\) in the finite chain. Uniformly for large \(h\),
\[
             1+B_h(x)=1/\eta_h(x)+O(N^{1/d-1}).                   \tag{7}
\]
In fact the left side differs from \(\sum_{j=0}^m r_j\) by \(O(m/N+m^{1-d})\). If \(s_j\) is survival through \(j\), split by the last visit to get \(1=\sum_{j=0}^m r_j s_{m-j}\). Replacing every \(s_{m-j}\) by \(s_m\) costs \(O(m/N+m^{1-d})\). For \(j>m/2\) sum the return probabilities there, and for \(j\le m/2\) bound the survival difference by the same sum and use \(\sum_{j\le m}r_j=O(1)\). This also bounds \(s_m\) below. Thus a short return test gives a finite approximation to **expected** factorial moments at the full horizon in the independent model. The [smooth-driver table](returns.md) uses a different input law and cutoff.

## 3. From expectations to one driver, uniformly over phases

We give details because changing one input letter may change the phase at every later site. Let \(H_h=\max_x L_h(x)/q^h\). The absence of triples after the first step implies \(L_{j+1}\le(5/3)L_j+1\) for \(j\ge1\), so \(H_h\le C(10/9)^h\). Write \(b=10/9\).

For an observation on at most \(2N\) successive states, suppose replacing one state changes the observation by at most \(L\). Keep the starting first color fixed. In blocks of \(B=\lceil C_0 N^{1/d}\rceil\) steps, from any two states with that same parity the endpoint distributions have total variation distance at most \(1/2\), by (1) of the walk estimate with a large enough \(C_0\). Couple the endpoints, sampling intermediate states conditionally, and move together after a match. The expected number of differing entries is at most \(2B\) apart from an initial state. Thus expectations from any two starts of the same parity differ by \(O(BL)\).

For observations depending just on visit counts, expectations from the two uniform parity classes differ by at most \(2L\). Indeed shift a stationary trajectory by one step, dropping one entry and adding another. Consequently the expected observation from **any** initial state differs from its stationary value by \(O(BL)\).

Expose consecutive blocks of \(B\) states. Two possible values of the next block change the conditional expected observation by at most \(BL+O(BL)\), by coupling the continuations just described. The martingale bounded-difference inequality yields
\[
                  \Pr\{|F-EF|>t\}\le2\exp(-ct^2/(NBL^2)).          \tag{8}
\]
The estimate also holds with a random first seed and deterministic initial colors. Include that seed in the first block.

Apply this to weighted averages of fixed powers or binomial moments of the counts, with weights \(1/N\) or \(L_h(x)/D_h\). First cap the counts at \(C_1 h\). The single-state tail is uniformly exponential even from arbitrary starts and at horizon \(2N\). Indeed \(\sum_{j\le 2N}r_j\le C_2\). After the first hit, ordering the times of any \(k\) later visits bounds their expected binomial count by \(C_2^k\). Summing at a small positive argument gives the tail. Taking \(C_1\) sufficiently large, a union bound over all states and all initial phases is summable in \(h\). The cap affects the expected moments by \(o(1)\) as well.

The capped \(k\)-th moments have \(L\le C_k(1+h)^k b^h/N\). Since
\[
                  b^2 R/2=70/81<1 ,
\]
both \(BL\) and \(NBL^2\) decrease exponentially up to polynomial factors. In (8) one may take \(t=0.97^h\) for large \(h\), and still sum over all \(2^h\) choices of initial phases and all heights. Borel–Cantelli and (5)–(6) now prove almost sure moment convergence of both histograms for the first \(N\) tiles. All limiting laws have a common finite exponential moment since \(\eta\) is bounded below. The method of moments gives weak convergence, hence convergence in total variation on the nonnegative integers. Bounds on higher moments handle noninteger orders. No independence across different heights is used.

## 4. The prescribed physical length

The same proof with \(L\le C b^h/N\) applies to accumulated length divided by \(D_h\) at any deterministic horizon \(n_h\le2N\). Its stationary expectation is \(n_h/N\). Taking \(n_h=N\) gives relative error \(O(0.97^h)\) almost surely, uniformly in the initial colors. At \(\lfloor N(1-0.98^h)\rfloor\) and \(\lceil N(1+0.98^h)\rceil\) the lengths eventually bracket \(D_h\).

In the first \(N\) whole tiles each offset of type \(x\) has count \(C_x\). Changing to the first \(D_h\) sites alters the sum of absolute count changes by exactly the difference of the two prefix lengths in absolute value. The complete-tile count changes by \(O(N\,0.98^h)\). Up through \(2N\) tiles every count is \(O(h)\) almost surely by §3. Thus the change of every fixed empirical moment tends to zero, proving (1) and its unmarked counterpart.

The [finite checks](verify_random.py) use exact enumeration for the visit, return and averaging identities.
