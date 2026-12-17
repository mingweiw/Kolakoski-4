# A consequence of convergence of the ordinary digit frequency

16 December 2026 · Proposed proof for review

Let \(X=W=221121\ldots\) or \(K=1W\). Both are their own run-length word. For each length \(n\ge1\) take its prefix, let \(A\) be the sum of its digits, and use
\[
            h=2\lfloor\log_2 A\rfloor+2,\qquad
            \mu(n)=\Pr\{\text{at least one of the }h
                              \text{ entering colors changes}\}
\]
when reading that **fixed** prefix through the run decoders. Each of the \(2^h\) initial lists is tried with equal weight. Returning at the last step requires all the colors to return simultaneously. There is no test of the next driver digit.

**Theorem.** If either digit has an ordinary frequency, of any value, then
\[
                              \boxed{\ n\mu(n)\to\infty.\ }          \tag{1}
\]
Thus a uniform bound on \(n\mu(n)\) along any unbounded sequence of lengths would prove failure of even the existence of an ordinary digit frequency. The reverse implication is not claimed. The test only requires logarithmically many levels, and increasing \(h\) preserves the necessary conclusion.

The probability in (1) is over lists. The [count method](censuses.md) averages over positions in the classical word. We have no transfer between these two experiments. At the end we give a [finite check](motion_scan.md) using a much smaller height.

## 1. An integral grid for successive prefix ratios

Let \(S\) denote the prefix sum of the particular word \(X\). Thus for \(K\) this paragraph uses \(S_K\). Write \(n_j=S^j(n)\), \(A_j=n_{j+1}\), \(A=A_0\) and
\[
                     \lambda_j=A_{j+1}/A_j\quad(j\ge0).
\]
The actual successive entering colors are all 2 for \(W\) and all 1 for \(K\). The section along the first \(j\) actual colors is the permutation for the prefix of length \(n_j\), since including the full runs produces the prefix of length \(n_{j+1}\).

By the [motion bound](phase_motion.md), \(\mu=\mu(n)\ge2^{-\nu_2(A)}\). Put
\[
       R=\lfloor\log_2(1/\mu)\rfloor,\qquad M=A\mu .
\]
Then \(R\le\nu_2(A)\), \(M\ge1\), and \(2^{-R-1}<\mu\le2^{-R}\). At any depth \(j\le R\) the movement of **each section** on the remaining bits is at most \(2^j\mu\), since its cylinder has mass \(2^{-j}\). This is true even for a cylinder itself moved at an earlier stage. If \(A_j\) had valuation \(<R-j\), the lower bound at that section would be at least \(2^{j+1-R}\). The available height \(h-j\) suffices since \(h\ge2R+2\). Thus
\[
      a_j=2^{j-R}A_j\quad\text{is an integer},\qquad
      1\le a_j\le4^j a_0< 2\cdot 4^j M,\qquad
      2\lambda_j=a_{j+1}/a_j .                                     \tag{2}
\]
The ratio identity here will only be used for \(j<R\).

## 2. The cost of an exact stretch at \(3/2\)

If \(\lambda_j=3/2\) for \(0\le j<J\), with \(1\le J\le R\), then
\[
                    M\ \ge\ 2J\, A\,2^{-\nu_2(A)}\ \ge\ 2J .        \tag{3}
\]
To see this, write \(r=\nu_2(A)\). The alternating sum of each of the first \(J\) driver words along the actual path is zero by the child sum formula \(A_{j+1}=(3A_j\pm B_j)/2\). Both child sums are then \(A_{j+1}\), of valuation \(r-j-1\). At the \(i\)-th step to the next actual color (\(1\le i\le J\)), consider also the **other** child cylinder. It has mass \(2^{-i}\) and its section digit sum has valuation \(r-i\). The movement estimate gives a contribution at least \(2^{-r}\).

For \(i<J\) we get twice as much. Indeed the two child alternating sums are opposite by (2) of the motion proof because their parent sum is even. The actual child has alternating sum zero, hence so does its sibling. Now use (3) of the motion proof with \(r-i\ge1\). The \(J\) sibling cylinders are disjoint. The residual actual cylinder at depth \(J\) also contributes at least \(2^{-r}\). All estimates fit in \(h\ge2r+2\). The sum is \(2J\,2^{-r}\), as claimed.

## 3. A finite obstruction to convergence

Fix \(C\ge1\) and let \(J=\lceil 2C\rceil+1\). Suppose \(M\le C\), \(R\ge J\), and \(A\ge4\). We claim
\[
     \max_{0\le i,j<J}|\lambda_i-\lambda_j|
                               >\frac1{8\cdot 16^J C^2}.             \tag{4}
\]
If any two differ this follows by cross multiplication in (2). Otherwise write the common value of \(2\lambda_i\) in lowest terms \(u/v\). Since \(a_J=a_0 u^J/v^J\), we have \(v^J\mid a_0<2C\), forcing \(v=1\). Both digits occur in each of the prefixes under consideration, by absence of triples, so \(2<2\lambda_i<4\). The only integer is 3. But then (3) contradicts \(M\le C\).

If \(n\mu(n)\) is bounded along an unbounded sequence, so is \(M\), because \(n\le A\le2n\), and \(R\to\infty\). Inequality (4) would separate two means among a fixed number of prefixes whose lengths all tend to infinity. This proves (1). In fact some pair of successive ratios would have to differ by more than the right side of (4) divided by \(J-1\). 

If convergence to \(3/2\) is specifically under consideration, the simpler test (3) already suffices. Under a bound on \(M\), for each fixed \(J\) the possible ratios in (2) form a finite set. Convergence would therefore imply exact equality over that whole stretch.

## 4. Where the obstruction could occur

Even without any frequency result, the exceptional lengths \(n\) with \(M\le C\) are sparse. Since \(A\mu\ge A\,2^{-\nu_2(A)}\), the odd part of \(A\) is at most \(C\). There are at most \(\lceil C/2\rceil\) such values of \(A\) in each interval \([2^j,2^{j+1})\), and \(S\) is strictly increasing. For \(W\) and \(K\) together this gives a search using only \(O(C\log N)\) candidate sums through length \(N\).

This last restriction illustrates a drawback of relying on an average over ordinary lengths. An infinite sequence contradicting convergence by this criterion could have just one witness in very widely separated dyadic ranges.

The [direct permutation scan](motion_scan.md) uses only the first seven and eight levels to bound \(\mu\) over a finite range. It gives no evidence for the specific obstruction (4) there. It does not imply a lower bound for all future prefixes.
