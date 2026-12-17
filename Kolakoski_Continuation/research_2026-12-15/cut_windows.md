# How many prefix scales can have atypical word counts?

15 December 2026

Use \(W=221121\ldots,\ S(n)=\sum_{u<n}W_u,\ q=3/2,\ D_N=2\cdot3^N\). Write \(\rho\) for the canonical horizontal law. For a fixed word \(v\) of length \(l\ge1\) use the error
\[
    E_v(n)=\#\{0\le u<n: W[u:u+l]=v\}-n\rho[v] .
\]
The following bounds control every fixed word. They allow atypical individual scales. For the digit there is an additional square-summability theorem giving ordinary density.

## 1. Two tests and what they would imply

Take the first \(t\) letters of \(W\) and expand them \(N\) times in their actual phases. Put
\[
   m_i=S^i(t),\qquad L_i(u)=S^i(u+1)-S^i(u),\quad u<t,\quad0\le i\le N .
\]
Use the **same** top indices throughout, so \(\sum_{u<t} L_i(u)=m_i\). Record each top digit and its next \(N-1\) entering colors. This gives an \(N\)-bit key, pairing the two orientations that differ only in the very last color. Write \(c(\theta)\) for its count and \(p(\theta)=c(\theta)/t\) for its probability. Let \(P\) denote the uniform distribution on the \(2^N\) keys.

Use natural logarithms and define
\[
   D=\sum_\theta p(\theta)\log(2^N p(\theta)),\qquad
   B=\max_{0\le i\le N}\frac{t\sum_{u<t}L_i(u)^2}{m_i^2}.
\]
Here \(0\log0=0\) and \(D\le\log(2^N\sum c^2/t^2)\) by Jensen. The lengths in \(B\) start at a fixed **top** and end at different rows. The [other length-moment test](length_moments.md) starts at different heights and always ends at the same bottom.

**Theorem 1.** For all \(t,N\ge1\),
\[
 \begin{aligned}
    \sum_{j=0}^{N-1}\left(\frac{|E_v(m_j)|}{m_j}\right)^2
       &\le 288\,l^2 B(1+D),\\
    \sum_{j=0}^{N-1}\left(\max_{0\le n\le m_j}\frac{|E_v(n)|}{m_j}\right)^4
       &\le 73728\,l^2 B^2(1+D)+8N B^2/t^2.                       \tag{1}
 \end{aligned}
\]
No assumption about the ergodicity of \(\rho\) is used.

For applications take \(t=t_N=\max\{u:S^N(u)\le D_N\}\). Write \(B_N,D_N^{\rm cut}\) for the preceding numbers at this choice. A sufficient pair of hypotheses for **all canonical word frequencies in logarithmic average** is
\[
                       B_N^2(1+D_N^{\rm cut})=o(N).                 \tag{2}
\]
In fact if the left hand side stays bounded, for every fixed \(0<\alpha<1\),
\[
       \sum_{X^\alpha\le n\le X}\frac1n
             \left|\frac{E_v(n)}n\right|^4=O_{v,\alpha}(1).
                                                                    \tag{3}
\]
Thus at each fixed tolerance, the total logarithmic length of the exceptional prefixes is bounded independently of how far out one starts a window of this shape. A second, stronger conclusion under two different second-moment conditions is in [the square-sum theorem](cut_squares.md). All these asymptotic hypotheses remain open.

## 2. How quickly the fair conditional averages forget the starting word

On the fair bit space let \(\mathcal F_i\) reveal the first \(i\) bits, the seed first. Let \(V_j\) be the finite word after \(j\) integrations and \(L_j\) its length. At \(i\) the length \(L_i\) is known and the orientation of \(V_i\) is still fair. For \(i=0\) this means the seed is still hidden. The word \(V_j\) is known at \(j+1\). Write
\[
      Z_j=\#\{v\text{ entirely inside }V_j\}-\rho[v]L_j,
\]
counting occurrences with overlaps. For \(0\le i\le j<N\),
\[
                  |E_P[Z_j\mid\mathcal F_i]|\le(l-1)L_i.            \tag{4}
\]
To see this, expand each of the \(L_i\) letters through the remaining \(j-i\) colors. Under the conditional law each individual letter is fair. For each orientation the preceding letters act by a permutation on the remaining colors, so each resulting tile has the ordinary fair-seed, fair-color law at that depth. The different tiles need not be independent.

In a single such tile of depth \(k\), the expected internal count differs from \(q^k\rho[v]\) by a deficit between 0 and \(l-1\). Indeed under \(\rho\) the tile containing a physical mark has the length-biased distribution, and the mark is uniform inside it. Equivalently every oriented tile with specified offset has probability \(1/(2\cdot3^k)\). Counting starts at all offsets therefore has expectation \(q^k\rho[v]\) before discarding the last at most \(l-1\) boundary-crossing starts. The expected tile length is \(q^k\). On joining the tiles within \(V_j\), at most \(l-1\) new starts per join are added. This proves (4).

Put \(g_{i,j}=E_P[Z_j\mid\mathcal F_i]\). The increment \(g_{i+1,j}-g_{i,j}\) has the two opposite values \(\pm h_{i,j}\) given \(\mathcal F_i\). For \(i<j\) each new conditional value has magnitude at most \(2(l-1)L_i\), by (4) and \(L_{i+1}\le2 L_i\). For \(i=j\) use \(|Z_j|\le L_j\). In all cases
\[
                      |h_{i,j}|\le2l L_i.                          \tag{5}
\]
This is a finite conditional expectation calculation under **fair** bits. The next step evaluates those same functions on the keys actually present.

## 3. Paying for unequal conditional choices at actual cuts

Sample \(u<t\) uniformly. For a fixed \(0<s\le t\), condition on the flag \(u<s\). Given the first \(i\) bits, let \(d_{i,s}\) be the difference of the probabilities of the next two choices in this conditional sample. Values at empty cells are irrelevant. Put
\[
             e_{i,s}^2=E_{u<t}\,[\mathbf1_{\{u<s\}}d_{i,s}^2].
\]
Then
\[
                \sum_{i=0}^{N-1} e_{i,s}^2\le2(D+\log2).            \tag{6}
\]
The entropy deficit of a binary choice with bias \(d\) relative to fair is at least \(d^2/2\), by differentiating twice. The entropy chain rule applies separately on both flag values. Averaging their deficits adds to \(D\) the mutual information of the flag and key, at most \(\log2\). Keep just the first flag value for (6).

Sum \(Z_j=g_{0,j}+\sum_{i=0}^j(g_{i+1,j}-g_{i,j})\) on the first \(s\) top indices. On these indices the conditional mean of each increment is \(d_{i,s}h_{i,j}\), with a consistent choice of sign. Completing the counts at joins, including the right end of the whole prefix, adds at most \((l-1)s\) starts. Hence by (4)–(6) and Cauchy–Schwarz,
\[
 \frac{|E_v(S^j(s))|}{m_j}
    \le 2l\left(\frac t{m_j}
           +\sqrt{B}\sum_{i=0}^j\frac{m_i}{m_j} e_{i,s}\right).       \tag{7}
\]
The case \(s=0\) has zero left side. Each prefix of \(W\) has sum at least four thirds its length, by removing zero, one or two initial twos and grouping the rest into triples. Thus \(m_i/m_j\le(3/4)^{j-i}\). The geometric kernel has sum 4 and Euclidean norm \(4/\sqrt7<2\). The triangle inequality applied to its translated copies in the convolution gives
\[
   \sum_{j=0}^{N-1}
     \left(\frac{|E_v(S^j(s))|}{m_j}\right)^2
      \le4l^2\left(2+4\sqrt{2B(D+\log2)}\right)^2
      \le288\,l^2 B(1+D).                                         \tag{8}
\]
For the convolution norm use the sum of the kernel times the Euclidean norm of \((e_{i,s})\). The bound is uniform in the fixed cut \(s\). Taking \(s=t\) proves the first part of (1).

## 4. From fixed cuts to every prefix

Let \(a_j=\max_{0\le s\le t}|E_v(S^j(s))|/m_j\). The difference of two values of this absolute normalized error is bounded by
\[
      |S^j(s)-S^j(s')|/m_j\le\sqrt{B |s-s'|/t}.
\]
The first inequality uses increments of \(E_v\) of magnitude at most one. Therefore at least a fraction \(a_j^2/(8B)\) of the \(t+1\) cuts have value at least \(a_j/2\), by taking cuts within distance \(t a_j^2/(4B)\) of a maximizing cut. Averaging (8) over \(s\) gives
\[
                    \sum_j a_j^4\le32B\cdot288\,l^2 B(1+D).
\]
For an arbitrary prefix ending between cuts the additional normalized error is at most \(\max_u L_j(u)/m_j\le\sqrt{B/t}\). Use \((x+y)^4\le8(x^4+y^4)\) to finish (1).

For \(t=t_N\), \(m_N>D_N-2^N\), and \(m_{N-1}\ge m_N/2\). Also
\[
             \frac{D_N-2^N}{2^N}<t_N\le D_N(3/4)^N.
\]
On the integers \(m_{j-1}\le n\le m_j\) the denominator \(m_j\) costs at most a factor two compared with \(n\), and their total harmonic weight is at most two. Use \(N=\lceil\log_3 X\rceil+1\) in (1). The interval \([t_N,m_{N-1}]\) contains \([X^\alpha,X]\) for every fixed \(\alpha>\log_3(9/4)\) with \(\alpha<1\) once \(X\) is large. Finitely many successive windows give any fixed \(\alpha>0\). This proves (3) in the bounded case and the version \(o(\log X)\) on these windows under (2).

In the bounded case summing over successive square roots of \(X\) gives \(O_v(1+\log\log X)\) for the fourth-power sum from 1 to \(X\). Under (2) it gives \(o(\log X)\), by summing a geometric sequence of log lengths with a uniformly small coefficient above a fixed cutoff. Hölder's inequality yields
\[
        \frac1{\log X}\sum_{n\le X}\frac1n
                    \left|\frac{E_v(n)}n\right|\longrightarrow0 .
\]
Partial summation of the original indicators now gives logarithmic word frequencies \(\rho[v]\). The estimates transfer to \(1W\) by shifting one site. They leave room for sparse exceptional scales in ordinary word frequencies.

## 5. Testing the same top list through depth 31

The [marginal counts](data/cut_profile.csv) start with the complete driver counts of [the global scan](global.cpp). For each \(N=2,\ldots,31\), [cut_profile.cpp](cut_profile.cpp) combines orientations differing in the last color, then successively adds the two counts with the same earlier bits. Thus at stage \(i\) the range of counts and number of missed keys refer to the first \(i\) bits of the original top list. There is a single cell at \(i=0\). In particular at \(N=31\), of \(2^{31}\) keys there are 290,589,260 missing and the maximum count is 16. At \(i=28\) only 30 of the \(2^{28}\) initial keys are missing.

For \(i\le22\) we also sum the squares of the lengths in this list. For \(i=N\) we have an independent [length scan](data/lengths.csv). The blanks in the intermediate rows above 22 are left unmeasured. Here is how the [verifier](verify_cut.py) obtains upper bounds for these rows anyway. Use \(p\) for the empirical top law, \(c_{\max}\) for its largest count and \(V_i=E_P M_i^2\) with \(M_i=L_i/q^i\). Then
\[
 \begin{aligned}
  \|M_i\|_{L^2(p)}
   &\le \|M_N\|_{L^2(p)}+
         \sqrt{(2^N c_{\max}/t)(V_N-V_i)},\\
  B_N&=\max_{0\le i\le N}(tq^i/m_i)^2\|M_i\|_{L^2(p)}^2.
 \end{aligned}
\]
Use domination by \(2^Nc_{\max}/t\) under \(P\) and orthogonality of the fair length increments. The \(m_i\) come independently from the [nested counts](data/paired.csv). The lower bound takes just the largest directly measured second moment after normalization.

The following entries are rounded out from the [checked summary](data/cut_summary.csv). Here \(A_N\) is the repeat count \(\sum c^2/(4\cdot2^N)\), \(D\) uses its Jensen upper bound and \(B_N\) is the maximum over **all** stages.

| \(N\) | Complete top letters | \(A_N\) at most | \(V_N\) at most | \(D\) at most | \(B_N\) at least | \(B_N\) at most |
|---:|---:|---:|---:|---:|---:|---:|
| 10 | 2,046 | 1.444825 | 1.283157 | 0.369942 | 1.280449 | 1.280450 |
| 20 | 2,097,273 | 1.502816 | 1.283393 | 0.407226 | 1.283399 | 1.283400 |
| 25 | 67,110,554 | 1.500067 | 1.283394 | 0.405459 | 1.283371 | 1.286063 |
| 28 | 536,874,680 | 1.499836 | 1.283395 | 0.405342 | 1.283392 | 1.286862 |
| 30 | 2,147,486,451 | 1.499836 | 1.283395 | 0.405353 | 1.283393 | 1.287002 |
| 31 | 4,294,967,992 | 1.499966 | 1.283395 | 0.405442 | 1.283392 | 1.287158 |

The extended check reconstructs each top key and group of physical endpoints directly in \(W\) through \(N=12\). Separately it enumerates 20,415 combinations of row depth, initial history and word length through depth 10 and lengths 1 to 5, checking (4) for all sets of words by summing positive and negative errors separately. The data describe finite lists. The boundedness needed for (3) is a further conjecture.
